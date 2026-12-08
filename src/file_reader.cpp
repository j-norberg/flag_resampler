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
#include <vector>

#include "file_reader.h"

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

class BufReader
{
	const double* _buf = nullptr;
	int _stride = 1;
public:
	BufReader(const double* buf, int stride) : _buf(buf), _stride(stride) { }
	double read(int i) { return _buf[i * _stride]; }
};

class BufWriter
{
	double* _buf = nullptr;
	int _stride = 1;
public:
	BufWriter(double* buf, int stride) : _buf(buf) , _stride(stride) { }
	void write(int i, double v) { _buf[i * _stride] = v; }
};

// tuning constants for predict()
namespace predict_tuning
{
	const int k_order = 64;					// LPC order (number of past samples each prediction looks at)
	const int k_analysis_frames = 2048;		// how much history is analyzed (most recent samples)
}

// Linear predictive coding: fit an all-pole model to the history with Burg's method, then run it
// forward to extrapolate. Burg needs no window (so tonal material is not smeared the way it is by the
// autocorrelation method) and still always gives a stable filter, so the prediction can't blow up.
// The result is faded out so it ends in silence rather than a stale tone.
//
// fill_count = how many samples need to be filled (starting at 0), counting into future
// history_count = how many samples of history we have (starting at 0) counting to the past
void predict(BufWriter& predicted, BufReader& history, int fill_count, int history_count)
{
	using namespace predict_tuning;

	int n = history_count < k_analysis_frames ? history_count : k_analysis_frames;
	int order = k_order;
	if (order > n / 4)
		order = n / 4;

	// nothing to learn from, predict silence
	if (order < 1)
	{
		for (int i = 0; i < fill_count; ++i)
			predicted.write(i, 0.0);
		return;
	}

	// forward and backward prediction errors, in time order (oldest first)
	std::vector<double> f((size_t)n), b((size_t)n);
	for (int k = 0; k < n; ++k)
		f[(size_t)(n - 1 - k)] = b[(size_t)(n - 1 - k)] = history.read(k);

	// Burg: c[j-1] is the weight of x[t-j] in the prediction of x[t]
	std::vector<double> c((size_t)order), tmp((size_t)order);
	for (int m = 1; m <= order; ++m)
	{
		double num = 0, den = 0;
		for (int i = m; i < n; ++i)
		{
			num += f[(size_t)i] * b[(size_t)(i - 1)];
			den += f[(size_t)i] * f[(size_t)i] + b[(size_t)(i - 1)] * b[(size_t)(i - 1)];
		}
		if (!(den > 0))
			break; // silence (or exhausted), the coefficients so far are still good
		double k = 2.0 * num / den; // reflection coefficient, |k| <= 1

		for (int i = n - 1; i >= m; --i)
		{
			double fi = f[(size_t)i];
			f[(size_t)i] = fi - k * b[(size_t)(i - 1)];
			b[(size_t)i] = b[(size_t)(i - 1)] - k * fi;
		}

		for (int j = 0; j < m - 1; ++j)
			tmp[(size_t)j] = c[(size_t)j] - k * c[(size_t)(m - 2 - j)];
		for (int j = 0; j < m - 1; ++j)
			c[(size_t)j] = tmp[(size_t)j];
		c[(size_t)(m - 1)] = k;
	}

	// run the filter forward, seeded with the most recent samples (oldest first)
	std::vector<double> x((size_t)(order + fill_count));
	for (int k = 0; k < order; ++k)
		x[(size_t)(order - 1 - k)] = history.read(k);

	for (int i = 0; i < fill_count; ++i)
	{
		double v = 0;
		for (int j = 1; j <= order; ++j)
			v += c[(size_t)(j - 1)] * x[(size_t)(order + i - j)];
		x[(size_t)(order + i)] = v;

		// fade out (smoothstep) over the whole prediction
		double t = (i + 0.5) / (double)fill_count;
		double scale = 1.0 - t * t * (3.0 - 2.0 * t);
		predicted.write(i, v * scale);
	}
}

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

	// predict each channel
	// buf is half-way through the whole buffer
	double* buf = _buf_interleaved_f64 + k_half * _channel_count;
	for (int i = 0; i < _channel_count; ++i)
	{
		BufWriter w(buf - _channel_count + i, -_channel_count);
		BufReader r(buf + i, _channel_count);
		predict(w, r, k_half, k_half);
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

	// predict each channel
	// buf is half-way through the whole buffer
	double* buf = _buf_predicted_tail + samples_to_copy;
	for (int i = 0; i < _channel_count; ++i)
	{
		BufReader r(buf - _channel_count + i, -_channel_count);
		BufWriter w(buf + i, _channel_count);
		predict(w, r, k_half, k_half);
	}
	_tail_frame_index = k_half;

	// create prediction in other half
	// copy rest of buffer from predicted tail
	{
		size_t frames_read = samples_read / _channel_count;
		size_t frames_to_read = samples_to_read / _channel_count;
		double* dst = _buf_interleaved_f64 + frames_read * _channel_count; // write after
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
