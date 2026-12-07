
#pragma warning( disable : 4514 ) // unref. inline
#pragma warning( disable : 4711 ) // inline expansion
#pragma warning( disable : 4820 ) // padding
#pragma warning( disable : 5045 ) // spectre

#include <cstdlib>
#include <cassert>
#include "sample_producer.h"
#include "writer.h"

// Write to a large-ish buffer before calling fwrite
// also this is how much dither noise is created and looped
enum { k_writer_buf_frames = 128 * 1024 };





// Simple but good sounding white noise
// pre-calculate a bunch of this...
struct WhiteNoise
{
	static const int WN_RM = 0x7fff;
	uint32_t next = 1; // unsigned: well defined wrap-around and the same on all platforms

	int next_int()
	{
		next = next * 1103515245u + 12345u;
		uint32_t v = (next >> 16) & (uint32_t)WN_RM;
		return (int)v;
	}

	inline int next_triangle()
	{
		int a = next_int();
		int b = next_int();
		int sum = b - a;
		return sum;
	}
};



inline int ftoi(double v)
{
	v += (v >= 0) ? 0.5f : -0.5f;
	return (int)v;
}

// fixme sse
inline short clamp_short(double v)
{
	const double lim_f = 32767.0;
	const int lim_i = 32767;

	int vi = ftoi(v * lim_f);
	if (vi < lim_i)
	{
		if (vi > -lim_i)
		{
			return (short)vi;
		}
		return -lim_i;
	}

	return lim_i;
}

inline int32_t clamp_24(double v)
{
	const double lim_f = 8388607.0f;
	const int lim_i = 8388607;

	int32_t vi = ftoi(v * lim_f);
	if (vi < lim_i)
	{
		if (vi > -lim_i)
		{
			return vi;
		}
		return -lim_i;
	}

	return lim_i;
}

inline void write_24(uint8_t* dest, int32_t q)
{
	uint32_t qi = (uint32_t)q;
	dest[0] = (qi >>  0) & 255;
	dest[1] = (qi >>  8) & 255;
	dest[2] = (qi >> 16) & 255;
}

uint32_t FormatToBitsPerSample(Writer::OutFormat fmt)
{
	switch (fmt)
	{
	case Writer::eFmtInt16Dithered:
		return 16;

	case Writer::eFmtInt24Dithered:
		return 24;

	case Writer::eFmtFloat:
		return 32;

	case Writer::eFmtDouble:
		return 64;

	default:
		break;
	}

	// error
	assert(false);
	return 0;
}

uint32_t FormatToWavFormat(Writer::OutFormat fmt)
{
	switch (fmt)
	{
	case Writer::eFmtInt16Dithered:
	case Writer::eFmtInt24Dithered:
		return DR_WAVE_FORMAT_PCM;

	case Writer::eFmtFloat:
	case Writer::eFmtDouble:
		return DR_WAVE_FORMAT_IEEE_FLOAT;

	default:
		break;
	}

	// error
	assert(false);
	return 0;
}

// sample_count = frames * channels, every sample (also across channels) gets its own noise value
double* allocate_dither_noise(Writer::OutFormat fmt, int64_t sample_count)
{
	double* dest = nullptr;
	WhiteNoise wn;

	float recip = 1;

	switch (fmt)
	{
	case Writer::eFmtDouble:
	case Writer::eFmtFloat:
		return nullptr;

	case Writer::eFmtInt24Dithered:
		recip = 0.8f / (WhiteNoise::WN_RM * 8388607.0f);
	break;

	case Writer::eFmtInt16Dithered:
		recip = 0.8f / (WhiteNoise::WN_RM * 32767.0f);
		break;

	default:
		break;
	}

	// fixme, little optional notch around 4k? and a shelf at 10k?

	dest = new double[(size_t)sample_count];
	for (int64_t i = 0; i < sample_count; ++i)
	{
		dest[i] = (double)wn.next_triangle() * recip;
	}

	return dest;
}

Writer::Writer(const char* file_name, int64_t total_frame_count, ISampleProducer* input, OutFormat fmt)
{
	_fmt = fmt;

	_frame_index = 0;
	_total_frame_count = total_frame_count;

	_sample_producer = input;

	// throw away all remaining padding
	input->skip_next(input->get_padding_frame_count());

	// open the file here
	drwav_data_format format;
	format.container = drwav_container_riff;

	format.bitsPerSample = FormatToBitsPerSample(fmt);
	format.format = FormatToWavFormat(fmt);

	int channel_count = input->get_channel_count();

	format.channels = (uint32_t)channel_count;
	format.sampleRate = (uint32_t)input->get_sample_rate();

	_wav = drwav_open_file_write(file_name, &format);
	if (_wav == nullptr)
	{
		// can not create output file, caller checks get_error_code()
		_state = eNoFile;
		return;
	}

	_state = eActive;

	_buf_planar_f64 = new double[(size_t)(k_writer_buf_frames * channel_count)];
	_planes.resize((size_t)channel_count);
	for (int c = 0; c < channel_count; ++c)
		_planes[(size_t)c] = _buf_planar_f64 + (size_t)c * k_writer_buf_frames;

	_buf_interleaved_quantized = nullptr;

	// allocate quantizer-buffer
	switch (fmt)
	{
	case Writer::eFmtDouble:
		_buf_interleaved_quantized = new uint8_t[(size_t)(k_writer_buf_frames * channel_count * sizeof(double))];
		break;

	case Writer::eFmtFloat:
		_buf_interleaved_quantized = new uint8_t[(size_t)(k_writer_buf_frames * channel_count * sizeof(float))];
		break;

	case Writer::eFmtInt16Dithered:
		_buf_interleaved_quantized = new uint8_t[(size_t)(k_writer_buf_frames * channel_count * sizeof(short))];
		break;

	case Writer::eFmtInt24Dithered:
		_buf_interleaved_quantized = new uint8_t[(size_t)(k_writer_buf_frames * channel_count * 3)];
		break;

	default:
		break;
	}

	// independent noise for each channel (correlated dither between channels is not wanted)
	_dither_noise_count = (int64_t)k_writer_buf_frames * channel_count;
	_buf_dither_noise = allocate_dither_noise(fmt, _dither_noise_count);
}

Writer::~Writer()
{
	// close
	if (_wav != nullptr)
		drwav_close(_wav);

	delete[] _buf_planar_f64;

	if (_buf_interleaved_quantized != nullptr)
		delete[] _buf_interleaved_quantized;

	if (_buf_dither_noise != nullptr)
		delete[] _buf_dither_noise;
}

bool Writer::update()
{
	// nothing to do if the file could not be opened, a write failed, or we are done
	if (_state != eActive)
		return false;

	// are we done yet?
	if (_frame_index >= _total_frame_count)
	{
		_state = eDone;
		return false;
	}

	bool keep_going = true;
	int64_t prev_index = _frame_index;
	_frame_index += k_writer_buf_frames;
	if (_frame_index >= _total_frame_count)
	{
		keep_going = false;
		_frame_index = _total_frame_count;
	}

	int64_t frame_count = _frame_index - prev_index;

	// read/resample
	_sample_producer->get_next(_planes.data(), frame_count);

	//
	int channel_count = _sample_producer->get_channel_count();

	// by default always use the converted buffer
	void* buffer_to_use = (void*)_buf_interleaved_quantized;

	// the producer delivers planar data, this is where it is interleaved (and quantized)
	const double* planar = _buf_planar_f64;
	const int64_t stride = k_writer_buf_frames;

	switch (_fmt)
	{
	case Writer::eFmtDouble:
		{
			double* dest = (double*)_buf_interleaved_quantized;
			for (int c = 0; c < channel_count; ++c)
			{
				const double* src = planar + (int64_t)c * stride;
				for (int64_t fi = 0; fi < frame_count; ++fi)
					dest[fi * channel_count + c] = src[fi];
			}
		}
		break;

	case Writer::eFmtFloat:
		{
			// double -> float
			float* dest = (float*)_buf_interleaved_quantized;
			for (int c = 0; c < channel_count; ++c)
			{
				const double* src = planar + (int64_t)c * stride;
				for (int64_t fi = 0; fi < frame_count; ++fi)
					dest[fi * channel_count + c] = (float)src[fi];
			}
		}
		break;

	case Writer::eFmtInt24Dithered:
		{
			uint8_t* dest_char = _buf_interleaved_quantized;
			for (int64_t fi = 0; fi < frame_count; ++fi)
			{
				for (int c = 0; c < channel_count; ++c)
				{
					int64_t sample_index = fi * channel_count + c; // the noise is indexed like interleaved data
					double dn = next_dither(sample_index);
					int32_t q = clamp_24(planar[(int64_t)c * stride + fi] + dn);
					write_24(dest_char, q);
					dest_char += 3;
				}
			}
		}
		break;

	case Writer::eFmtInt16Dithered:
		{
			short* dest = (short*)_buf_interleaved_quantized;
			for (int64_t fi = 0; fi < frame_count; ++fi)
			{
				for (int c = 0; c < channel_count; ++c)
				{
					int64_t sample_index = fi * channel_count + c;
					double dn = next_dither(sample_index);
					dest[sample_index] = clamp_short(planar[(int64_t)c * stride + fi] + dn);
				}
			}
		}
		break;

	default:
		// bug here
		return false;
		break;
	}

	// move the start of the noise-buffer so the noise does not repeat every block
	if (_buf_dither_noise != nullptr)
		_dither_pos = (_dither_pos + (int64_t)frame_count * channel_count + 7919) % _dither_noise_count;

	// write buffer
	drwav_uint64 expected = (drwav_uint64)(frame_count * channel_count);
	drwav_uint64 written = drwav_write(_wav, expected, buffer_to_use);
	if (written != expected)
	{
		// short write (disk full, etc.)
		_state = eWriteError;
		return false;
	}

	if (!keep_going)
		_state = eDone;

	// return
	return keep_going;
}

void Writer::update_all()
{
	for (;;)
	{
		if (!update())
			break;
	}
}

bool simple_wav_write_mono_f32(const char* file_name, float* buf, int64_t total_frame_count)
{
	drwav_data_format format;
	format.container = drwav_container_riff;
	format.format = DR_WAVE_FORMAT_IEEE_FLOAT;
	format.channels = 1;
	format.sampleRate = 44100;
	format.bitsPerSample = 32;

	drwav* wav = drwav_open_file_write(file_name, &format);
	if (wav == nullptr)
		return false;

	drwav_uint64 dummy_for_now = drwav_write(wav, (uint64_t)total_frame_count, buf);
	(void)dummy_for_now; // avoid warning
	drwav_close(wav);

	return true;
}

bool simple_wav_write_mono_f64(const char* file_name, double* buf, int64_t total_frame_count)
{
	drwav_data_format format;
	format.container = drwav_container_riff;
	format.format = DR_WAVE_FORMAT_IEEE_FLOAT;
	format.channels = 1;
	format.sampleRate = 44100;
	format.bitsPerSample = 64;

	drwav* wav = drwav_open_file_write(file_name, &format);
	if (wav == nullptr)
		return false;

	drwav_uint64 dummy_for_now = drwav_write(wav, (uint64_t)total_frame_count, buf);
	(void)dummy_for_now; // avoid warning
	drwav_close(wav);

	return true;
}
