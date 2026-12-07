#ifndef WRITER_H
#define WRITER_H

#include <cstdint>
#include <vector> // types

// implementation is in main
#include "dep/dr_wav.h"

class ISampleProducer;

// This is not a sample-producer
class Writer
{
public:

	enum OutFormat
	{
		eFmtDouble,
		eFmtFloat,
		eFmtInt24Dithered,
		eFmtInt16Dithered
	};

	enum State
	{
		eInit,
		eNoFile,
		eActive,
		eDone,
		eWriteError
	};

private:
	double* _buf_planar_f64 = nullptr;	// channel c starts at c * k_writer_buf_frames
	std::vector<double*> _planes;
	
	// for quantization (used for 16 and 24 bit)
	double* _buf_dither_noise = nullptr;
	int64_t _dither_noise_count = 0;	// samples (frames * channels) in the noise-buffer
	int64_t _dither_pos = 0;			// where in the noise-buffer this block starts

	// noise for the sample at block-relative index (interleaved)
	double next_dither(int64_t sample_index) const
	{
		int64_t i = _dither_pos + sample_index;
		if (i >= _dither_noise_count)
			i -= _dither_noise_count;
		return _buf_dither_noise[i];
	}

	// need to quantize from double to float too, but apply no dither noise
	uint8_t* _buf_interleaved_quantized = nullptr;

	int64_t _total_frame_count = 0;
	int64_t _frame_index = 0;

	State _state = eInit;
	drwav* _wav = nullptr;
	ISampleProducer* _sample_producer;

	OutFormat _fmt;

	Writer(const Writer&); // non construction-copyable
	Writer& operator=(const Writer&); // non copyable

public:

	Writer(const char* file_name, int64_t total_frame_count, ISampleProducer* input, OutFormat fmt);

	State get_error_code()
	{
		return _state;
	};

	~Writer();

	int get_progress_percent()
	{
		if (_total_frame_count <= 0)
			return 100;
		return (int)((_frame_index * 100) / _total_frame_count);
	};

	// converts one block of data
	bool update();

	// does all blocks of data
	void update_all();
};

extern bool simple_wav_write_mono_f32(const char* file_name, float* buf, int64_t total_frame_count);
extern bool simple_wav_write_mono_f64(const char* file_name, double* buf, int64_t total_frame_count);


#endif
