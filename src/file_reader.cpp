// implementation is in main

#pragma warning( disable : 4514 )
#pragma warning( disable : 4820 ) // padding
#pragma warning( disable : 5045 ) // whole file

#pragma warning( push )

#pragma warning( disable : 4365 )
#pragma warning( disable : 4711 ) // inline expansion
#pragma warning( disable : 4820 )
#pragma warning( disable : 5039 )
#pragma warning( disable : 5219 )
#pragma warning( disable : 6262 )

#define DR_WAV_IMPLEMENTATION
#include "dep/dr_wav.h"

#define DR_FLAC_IMPLEMENTATION
#include "dep/dr_flac.h"

#pragma warning( pop )

#include <math.h>

#include "file_reader.h"
#include "lpc.h"

// this struct holds the dr_wav and dr_flac structs
struct FileReaderImpl
{
	drwav* _wav = nullptr;
	drflac* _flac = nullptr;

	~FileReaderImpl()
	{
		if (_wav != nullptr)
			drwav_close(_wav);

		if (_flac != nullptr)
			drflac_close(_flac);
	}
};

FileReader::FileReader(const char* file_name)
{
	// assume no file
	_channel_count = 1;
	_total_frame_size = 1;
	_sample_rate = 44100;
	_error_code = eNoFile;

	_impl = new FileReaderImpl();
	_buf_interleaved_f64 = nullptr;

	// 1. try wav
	_impl->_wav = drwav_open_file(file_name);
	if (_impl->_wav != nullptr)
	{
		// get stats from wav
		_channel_count = _impl->_wav->channels;
		_total_frame_size = (int64_t)_impl->_wav->totalSampleCount / _channel_count;
		_sample_rate = (int)_impl->_wav->sampleRate;
		_error_code = eOk;
	}
	else
	{
		// 2. try flac
		_impl->_flac = drflac_open_file(file_name, nullptr);
		if (_impl->_flac != nullptr)
		{
			// get stats from flac
			// Note: Flac uses frames not samples
			_channel_count = _impl->_flac->channels;
			_total_frame_size = (int64_t)_impl->_flac->totalPCMFrameCount;
			_sample_rate = (int)_impl->_flac->sampleRate;
			_error_code = eOk;
		}
	}

	// no file, nothing to read (caller checks get_error_code)
	if (_error_code != eOk)
		return;

	// allocate buffers
	_buf_interleaved_f64 = new double[(size_t)(k_buf_frames * _channel_count)];
	_temp_buf_interleaved = new float[(size_t)(k_buf_frames * _channel_count)];

	// set to zero to ensure no bad values start out in here (needed for very short files)
	memset(_buf_interleaved_f64, 0, k_buf_frames * _channel_count * sizeof(double));
	memset(_temp_buf_interleaved, 0, k_buf_frames * _channel_count * sizeof(float));
	
	// fill half of buffer and 
	read_data_from_file(k_half, k_half);

	// only the frames the file really has are history; for a file shorter than the prediction window the rest of
	// the buffer is zeros, and a sine that is preceded by a step of silence is not a sine to the model
	const int history_frames = (int)(_total_frame_size < (int64_t)k_half ? _total_frame_size : (int64_t)k_half);

	// predict each channel
	// buf is half-way through the whole buffer
	double* buf = _buf_interleaved_f64 + k_half * _channel_count;
	for (int i = 0; i < _channel_count; ++i)
	{
		// predict backwards in time: write away from the start, read forward into the file
		lpc_predict(buf - _channel_count + i, -_channel_count, k_half, buf + i, _channel_count, history_frames);
	}
}


// from float to double
void UpConvert(double* dest, const float* source, size_t count)
{
	for (size_t i = 0; i < count; ++i)
		dest[i] = (double)source[i];
}

void UpConvertInt(double* dest, const int* source, size_t count)
{
	double recip = 1.0 / 2147483647.0;
	for (size_t i = 0; i < count; ++i)
	{
		double v = (double)source[i];
		v *= recip;
		dest[i] = v;
	}
}

// guaranteed to not read more than buf_count at a time
void FileReader::read_data_from_file(size_t frame_offset, size_t frame_count)
{
	size_t frame_size = sizeof(double) * _channel_count;

	if (_buf_predicted_tail != nullptr)
	{
		// handle tail, copy tail or zero
		double* dst = _buf_interleaved_f64 + frame_offset * _channel_count;
		for (size_t i = 0 ; i < frame_count; ++i)
		{
			if (_tail_frame_index < k_buf_frames)
				memcpy(dst, _buf_predicted_tail + _tail_frame_index * _channel_count, frame_size);
			else
				memset(dst, 0, frame_size); // zero
			dst += _channel_count;
			++_tail_frame_index;
		}

		return;
	}

	size_t samples_offset = frame_offset * _channel_count;
	size_t samples_to_read = frame_count * _channel_count;
	size_t samples_read = 0;

	// write 32bit data to temp-buffer and explode later 
	double* buf_f64 = _buf_interleaved_f64 + samples_offset;

	// read N samples from the file
	if (_impl->_wav)
	{
		drwav* pWav = _impl->_wav;
		if (pWav->translatedFormatTag == DR_WAVE_FORMAT_IEEE_FLOAT && pWav->bytesPerSample == 8)
		{
			// 64bit proper
			samples_read = drwav_read(pWav, samples_to_read, buf_f64);
		}
		else if (pWav->translatedFormatTag == DR_WAVE_FORMAT_PCM && pWav->bytesPerSample == 4)
		{
			int* bufi = (int*)_temp_buf_interleaved;
			samples_read = drwav_read(_impl->_wav, samples_to_read, bufi);
			UpConvertInt(buf_f64, bufi, samples_read);
		}
		else
		{
			samples_read = drwav_read_f32(_impl->_wav, samples_to_read, _temp_buf_interleaved);
			UpConvert(buf_f64, _temp_buf_interleaved, samples_read);
		}
	}
	else if (_impl->_flac)
	{
		// Note: Flac uses frames not samples
		int* bufi = (int*)_temp_buf_interleaved;
		size_t frames_read = drflac_read_pcm_frames_s32(_impl->_flac, frame_count, bufi);
		samples_read = (size_t)(frames_read * _channel_count);
		UpConvertInt(buf_f64, bufi, samples_read);
	}
	else
	{
		fputs("did not expect to get here\n", stderr);
	}

	// filled buffer, good, nothing more to do
	if (samples_read == samples_to_read)
		return;

	// create prediction here
	_buf_predicted_tail = new double[(size_t)(k_buf_frames * _channel_count)];

	// copy last samples (half buffer) to tail (first half)
	// read half the buffer to end up at the last read sample
	// the history ends at (samples_offset + samples_read) and may wrap around the start
	// of the (interleaved) buffer, so wrap by the buffer's size in samples (not a power of 2 in general)
	int samples_to_copy = k_half * _channel_count;
	int64_t buf_samples = (int64_t)k_buf_frames * _channel_count;
	for (int i = 0; i < samples_to_copy; ++i)
	{
		int64_t idx = ((int64_t)(samples_offset + samples_read) + i - samples_to_copy) % buf_samples;
		if (idx < 0)
			idx += buf_samples;
		_buf_predicted_tail[i] = _buf_interleaved_f64[idx];
	}

	// only the frames the file really has are history; for a file shorter than the prediction window the rest of
	// the buffer is zeros, and a sine that is preceded by a step of silence is not a sine to the model
	const int history_frames = (int)(_total_frame_size < (int64_t)k_half ? _total_frame_size : (int64_t)k_half);

	// predict each channel
	// buf is half-way through the whole buffer
	double* buf = _buf_predicted_tail + samples_to_copy;
	for (int i = 0; i < _channel_count; ++i)
	{
		lpc_predict(buf + i, _channel_count, k_half, buf - _channel_count + i, -_channel_count, history_frames);
	}
	_tail_frame_index = k_half;

	// create prediction in other half
	// copy rest of buffer from predicted tail
	{
		size_t frames_read = samples_read / _channel_count;
		size_t frames_to_read = samples_to_read / _channel_count;
		double* dst = _buf_interleaved_f64 + (frame_offset + frames_read) * _channel_count; // write after what was read (not from the start of the buffer, the offset is k_half for the first read)
		for (; frames_read < frames_to_read; ++frames_read)
		{
			if (_tail_frame_index < k_buf_frames)
				memcpy(dst, _buf_predicted_tail + _tail_frame_index * _channel_count, frame_size);
			else
				memset(dst, 0, sizeof(double) * _channel_count); // zero
			++_tail_frame_index;
			dst += _channel_count;
		}
	}

}


FileReader::~FileReader()
{
	delete _impl;
	delete [] _buf_interleaved_f64;
	delete [] _temp_buf_interleaved;
	delete [] _buf_predicted_tail;
}
