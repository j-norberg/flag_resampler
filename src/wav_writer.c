#include "wav_writer.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* the samples are written as they are in memory */
#if defined(__BYTE_ORDER__) && defined(__ORDER_BIG_ENDIAN__)
#if __BYTE_ORDER__ == __ORDER_BIG_ENDIAN__
#error "wav_writer needs a little-endian host"
#endif
#endif

#define WAVE_FORMAT_PCM        0x0001u
#define WAVE_FORMAT_IEEE_FLOAT 0x0003u
#define WAVE_FORMAT_EXTENSIBLE 0xFFFEu

struct WavWriter
{
	FILE* file;
	uint64_t data_bytes;    /* written so far */
	uint64_t frame_count;
	uint32_t block_align;   /* bytes per frame */
	uint32_t data_offset;   /* where the samples start, = header size */
	uint32_t fact_offset;   /* where the frame count of the fact chunk is, 0 if none */
	int failed;
};

static void put16(uint8_t* p, uint32_t v)
{
	p[0] = (uint8_t)(v & 255u);
	p[1] = (uint8_t)((v >> 8) & 255u);
}

static void put32(uint8_t* p, uint32_t v)
{
	put16(p, v & 0xffffu);
	put16(p + 2, v >> 16);
}

static uint8_t* put_tag(uint8_t* p, const char* tag)
{
	memcpy(p, tag, 4);
	return p + 4;
}

WavWriter* wav_writer_open(const char* path, uint32_t channels, uint32_t sample_rate,
                           uint32_t bits_per_sample, int is_float, const char* software)
{
	uint8_t hdr[256]; /* worst case: RIFF 12 + fmt 8+40 + fact 12 + LIST 12+8+128 + data 8 */
	size_t sw_len = 0;
	uint8_t* p = hdr;
	WavWriter* w;
	uint32_t bytes_per_sample, block_align, fmt_size, tag;
	int extensible;

	if (path == NULL || channels < 1 || channels > 0xffffu || sample_rate < 1)
		return NULL;

	if (is_float)
	{
		if (bits_per_sample != 32 && bits_per_sample != 64)
			return NULL;
	}
	else if (bits_per_sample != 8 && bits_per_sample != 16 && bits_per_sample != 24 && bits_per_sample != 32)
	{
		return NULL;
	}

	bytes_per_sample = bits_per_sample / 8;
	block_align = bytes_per_sample * channels;
	if (block_align > 0xffffu || (uint64_t)block_align * sample_rate > 0xffffffffu)
		return NULL;

	extensible = channels > 2;
	tag = is_float ? WAVE_FORMAT_IEEE_FLOAT : WAVE_FORMAT_PCM;
	fmt_size = extensible ? 40u : (is_float ? 18u : 16u);

	w = (WavWriter*)calloc(1, sizeof(*w));
	if (w == NULL)
		return NULL;
	w->block_align = block_align;

	/* RIFF header, the size is patched on close */
	p = put_tag(p, "RIFF");
	put32(p, 0); p += 4;
	p = put_tag(p, "WAVE");

	p = put_tag(p, "fmt ");
	put32(p, fmt_size); p += 4;
	put16(p, extensible ? WAVE_FORMAT_EXTENSIBLE : tag); p += 2;
	put16(p, channels); p += 2;
	put32(p, sample_rate); p += 4;
	put32(p, sample_rate * block_align); p += 4;
	put16(p, block_align); p += 2;
	put16(p, bits_per_sample); p += 2;
	if (extensible)
	{
		static const uint8_t guid_tail[14] = { 0x00, 0x00, 0x00, 0x00, 0x10, 0x00, 0x80, 0x00, 0x00, 0xAA, 0x00, 0x38, 0x9B, 0x71 };
		put16(p, 22); p += 2;                 /* cbSize */
		put16(p, bits_per_sample); p += 2;    /* valid bits per sample */
		put32(p, 0); p += 4;                  /* channel mask: unspecified */
		put16(p, tag); p += 2;                /* sub format GUID: {tag}-0000-0010-8000-00AA00389B71 */
		memcpy(p, guid_tail, sizeof(guid_tail)); p += sizeof(guid_tail);
	}
	else if (is_float)
	{
		put16(p, 0); p += 2;                  /* cbSize */
	}

	if (is_float)
	{
		p = put_tag(p, "fact");
		put32(p, 4); p += 4;
		w->fact_offset = (uint32_t)(p - hdr);
		put32(p, 0); p += 4;                  /* frames, patched on close */
	}

	if (software != NULL)
	{
		while (sw_len < 127 && software[sw_len] != 0)
			++sw_len;
	}
	if (sw_len > 0)
	{
		/* LIST "INFO" with one "ISFT" text chunk (zero terminated, padded to an even size) */
		uint32_t text_size = (uint32_t)sw_len + 1u;
		uint32_t padded = (text_size + 1u) & ~1u;

		p = put_tag(p, "LIST");
		put32(p, 4u + 8u + padded); p += 4;
		p = put_tag(p, "INFO");
		p = put_tag(p, "ISFT");
		put32(p, text_size); p += 4;
		memset(p, 0, padded);
		memcpy(p, software, sw_len);
		p += padded;
	}

	p = put_tag(p, "data");
	put32(p, 0); p += 4;                      /* size, patched on close */
	w->data_offset = (uint32_t)(p - hdr);

	w->file = fopen(path, "wb");
	if (w->file == NULL || fwrite(hdr, 1, w->data_offset, w->file) != w->data_offset)
	{
		if (w->file != NULL)
			fclose(w->file);
		free(w);
		return NULL;
	}

	return w;
}

int wav_writer_write(WavWriter* w, const void* interleaved, uint64_t frame_count)
{
	uint64_t bytes;

	if (w == NULL || w->failed)
		return 0;
	if (frame_count == 0)
		return 1;

	/* keep room for the header and a pad byte: all sizes must fit in 32 bits */
	if (frame_count > (0xffffffffull - 64u) / w->block_align)
	{
		w->failed = 1;
		return 0;
	}
	bytes = frame_count * w->block_align;
	if (w->data_bytes + bytes > 0xffffffffull - 64u)
	{
		w->failed = 1;
		return 0;
	}

	if (fwrite(interleaved, 1, (size_t)bytes, w->file) != (size_t)bytes)
	{
		w->failed = 1;
		return 0;
	}

	w->data_bytes += bytes;
	w->frame_count += frame_count;
	return 1;
}

int wav_writer_close(WavWriter* w)
{
	uint8_t b[4];
	int ok;

	if (w == NULL)
		return 0;

	ok = !w->failed;

	/* chunks have an even size, the pad byte is not counted in the chunk size */
	if (ok && (w->data_bytes & 1u))
	{
		b[0] = 0;
		ok = fwrite(b, 1, 1, w->file) == 1;
	}

	if (ok)
	{
		uint32_t riff_size = (uint32_t)(w->data_offset - 8u + w->data_bytes + (w->data_bytes & 1u));

		put32(b, riff_size);
		ok = fseek(w->file, 4, SEEK_SET) == 0 && fwrite(b, 1, 4, w->file) == 4;

		if (ok && w->fact_offset != 0)
		{
			put32(b, (uint32_t)w->frame_count);
			ok = fseek(w->file, (long)w->fact_offset, SEEK_SET) == 0 && fwrite(b, 1, 4, w->file) == 4;
		}

		if (ok)
		{
			put32(b, (uint32_t)w->data_bytes);
			ok = fseek(w->file, (long)(w->data_offset - 4u), SEEK_SET) == 0 && fwrite(b, 1, 4, w->file) == 4;
		}
	}

	if (fclose(w->file) != 0)
		ok = 0;

	free(w);
	return ok;
}
