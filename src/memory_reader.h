#ifndef MEMORY_READER_H
#define MEMORY_READER_H

#include <cstdint> // types
#include <vector>

#include "sample_producer.h"

// Represents an audio - stream
class MemoryReader : public ISampleProducer
{
private:
	const double* _buf_interleaved = nullptr;

	int _sample_rate = 44100;
	int _channel_count = 1;

	int64_t _frame_index = 0;
	int64_t _frame_count = 0;

	MemoryReader(const MemoryReader&); // non construction-copyable
	MemoryReader& operator=(const MemoryReader&); // non copyable

public:

	MemoryReader(const std::vector<double>& buf, int sample_rate, int channel_count)
	{
		_buf_interleaved = buf.data();
		_channel_count = channel_count;
		_sample_rate = sample_rate;
		_frame_count = (int64_t)buf.size() / channel_count;
	}

	MemoryReader(const double* buf, int64_t frame_count, int sample_rate, int channel_count)
	{
		_buf_interleaved = buf;
		_channel_count = channel_count;
		_sample_rate = sample_rate;
		_frame_count = frame_count;
	}

	int64_t get_frame_count() { return _frame_count; }

	int get_padding_frame_count() override { return 0; }
	int get_sample_rate() override { return _sample_rate; }
	int get_channel_count() override { return _channel_count; }
	
	inline void get_next(double* const* planes, int64_t frame_count) override
	{
		int64_t avail = _frame_count - _frame_index;
		if (avail < 0)
			avail = 0;
		int64_t n = frame_count < avail ? frame_count : avail;

		const double* src = _buf_interleaved + _frame_index * _channel_count;
		for (int c = 0; c < _channel_count; ++c)
		{
			double* dst = planes[c];
			for (int64_t i = 0; i < n; ++i)
				dst[i] = src[i * _channel_count + c];
			for (int64_t i = n; i < frame_count; ++i)
				dst[i] = 0; // write 0 beyound end of buffer
		}
		_frame_index += n;
	}

	inline void skip_next(int64_t frame_count) override 
	{
		_frame_index += frame_count;
	}

};

#endif
