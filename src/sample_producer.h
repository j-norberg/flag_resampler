#ifndef SAMPLE_PRODUCER_H
#define SAMPLE_PRODUCER_H

#include <cstdint> // types

class ISampleProducer
{
public:
	virtual ~ISampleProducer() {};

	virtual int get_sample_rate() = 0;
	virtual int get_channel_count() = 0;

	virtual int get_padding_frame_count() = 0; // how many frames of prediction are produced? (used to sample align final output)
	// planar: planes[c] points to frame_count samples of channel c (get_channel_count() pointers)
	virtual void get_next(double* const* planes, int64_t frame_count) = 0;
	virtual void skip_next(int64_t frame_count) = 0;
};

#endif
