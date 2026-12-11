#ifndef WAV_WRITER_H
#define WAV_WRITER_H

/*
	Minimal write-only RIFF/WAVE writer: interleaved little-endian PCM (8..32 bit integer) or IEEE float (32/64).
	Plain C so it can be used from C and C++.

	The header is written as the spec asks for:
	  - integer PCM, 1 or 2 channels: a 16-byte "fmt " chunk (format 1)
	  - float:                        an 18-byte "fmt " chunk (format 3, cbSize 0) and a "fact" chunk
	  - more than 2 channels:         WAVE_FORMAT_EXTENSIBLE (40-byte "fmt ", channel mask 0 = unspecified),
	                                  plus a "fact" chunk for float
	An optional "LIST"/"INFO"/"ISFT" (software) chunk names the program that made the file.
	The sizes in the header are patched when the file is closed.

	Limits: classic RIFF, so at most 4 GiB - 1 of file (wav_writer_write fails when it would be exceeded).
	The samples are copied as they are, so the host has to be little-endian (checked at compile time where
	possible).

	Usage:
		WavWriter* w = wav_writer_open("out.wav", channels, sample_rate, 32, 1, "my_program 1.0");
		if (w) {
			ok = wav_writer_write(w, interleaved, frame_count);
			ok = wav_writer_close(w) && ok;   // always call, it frees w
		}
*/

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct WavWriter WavWriter;

/* Creates (or truncates) the file and writes the header.
   bits_per_sample: 8, 16, 24, 32 for integer; 32 or 64 for float. 8-bit is unsigned as in the WAV format,
   everything else signed. software: name of the creating program for the ISFT chunk, NULL or "" for none
   (at most 127 characters are used). Returns NULL if the arguments are not supported or the file can not be
   created. */
WavWriter* wav_writer_open(const char* path, uint32_t channels, uint32_t sample_rate,
                           uint32_t bits_per_sample, int is_float, const char* software);

/* Appends frame_count frames of interleaved samples (frame_count * channels samples of the format given to
   open). Returns 1 on success, 0 on failure (short write or 4 GiB limit); after a failure it keeps failing. */
int wav_writer_write(WavWriter* w, const void* interleaved, uint64_t frame_count);

/* Pads the data chunk to an even size, patches the sizes in the header, closes and frees the writer.
   Returns 1 if the whole file was written correctly. Accepts NULL (returns 0). */
int wav_writer_close(WavWriter* w);

#ifdef __cplusplus
}
#endif

#endif
