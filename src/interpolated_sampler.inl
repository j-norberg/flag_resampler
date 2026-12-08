// Lagrange interpolation through 96 samples (95th order polynomial), for a signal that is band limited to
// 0.25 cycles per sample or less: oversampled 2x (see FLAG_OVERSAMPLE in streamer.cpp), or, when
// downsampling by about 2 or more (96k -> 44.1k), just band limited to below the output Nyquist frequency.
// There the passband is flat (no gain droop to compensate)
// and the error is far below the double precision noise of everything else, also for content right
// up to the Nyquist frequency of the input (0.4996 of its sample rate is the top of the filter
// passband, which is 0.25 cycles per sample of the 2x signal): about -310 dB, the noise floor of double precision.
// How the error depends on the number of points at 0.25 cycles per sample: 48 points -161 dB,
// 56 points -186 dB, 64 points -210 dB, 72 points -235 dB, 80 points -260 dB, 88 points -285 dB,
// 96 points -310 dB (about 3 dB per point). With 72 points this showed up as narrow spikes (-244 dB, falling
// to -271 dB by 240 kHz) at 66, 110, 154, 198 and 242 kHz) in the frequency response of 44.1k -> 48k:
// the images of the top of the passband around multiples of 88.2 kHz. Content that is further below the
// Nyquist frequency needs far fewer (a signal at 0.1 cycles per sample would do with 24 points), but one number keeps it simple.
// A longer interpolator costs much less than the oversampling filters it replaces: 4x oversampling
// with 24 points was about 70 % slower, 32x with 8 points about 3 times slower, for the same result.
//
// The weights only depend on the position, so they are computed once per output frame for all channels.
//
// buf[index + 0 .. 95] are the samples at positions -47 .. 48, frac (0 to 1) is the position between
// the 48th (0) and the 49th (1) of them.
#ifndef FLAG_INTERP_POINTS
#define FLAG_INTERP_POINTS 96
#endif
enum { k_interp_points = FLAG_INTERP_POINTS, k_interp_lead = k_interp_points / 2 - 1 }; // samples in front of position 0

// weights of the k_interp_points samples for the position frac (the same for every channel)
inline void lagrange_weights(double* c, double frac)
{
	double x[k_interp_points], pre[k_interp_points + 1], suf[k_interp_points + 1];
	for (int i = 0; i < k_interp_points; ++i)
		x[i] = frac - (double)(i - k_interp_lead);

	pre[0] = 1.0;
	for (int i = 0; i < k_interp_points; ++i)
		pre[i + 1] = pre[i] * x[i];

	suf[k_interp_points] = 1.0;
	for (int i = k_interp_points - 1; i >= 0; --i)
		suf[i] = suf[i + 1] * x[i];

	// barycentric weights 1/prod(xi - xj) = (-1)^(n-1-i) / (i! (n-1-i)!)
	static double w[k_interp_points];
	static bool w_init = false;
	if (!w_init)
	{
		for (int i = 0; i < k_interp_points; ++i)
		{
			double f = 1.0;
			for (int k = 2; k <= i; ++k) f *= k;
			for (int k = 2; k <= k_interp_points - 1 - i; ++k) f *= k;
			w[i] = (((k_interp_points - 1 - i) & 1) ? -1.0 : 1.0) / f;
		}
		w_init = true;
	}

	for (int i = 0; i < k_interp_points; ++i)
		c[i] = w[i] * pre[i] * suf[i + 1];
}

// sum of c[i] * p[i] over the k_interp_points samples, p[0 .. k_interp_points - 1] must be readable
// (no wrap-around, the buffers have a mirrored tail for that)
#if defined(__AVX2__) && defined(__FMA__)
#include <immintrin.h>
static_assert((k_interp_points % 4) == 0, "the SIMD dot product needs a multiple of 4 points");
inline double interpolate_dot(const double* c, const double* p)
{
	// 3 independent sums to hide the latency of the FMAs
	__m256d a0 = _mm256_setzero_pd(), a1 = _mm256_setzero_pd(), a2 = _mm256_setzero_pd();
	int i = 0;
	for (; i + 12 <= k_interp_points; i += 12)
	{
		a0 = _mm256_fmadd_pd(_mm256_loadu_pd(c + i), _mm256_loadu_pd(p + i), a0);
		a1 = _mm256_fmadd_pd(_mm256_loadu_pd(c + i + 4), _mm256_loadu_pd(p + i + 4), a1);
		a2 = _mm256_fmadd_pd(_mm256_loadu_pd(c + i + 8), _mm256_loadu_pd(p + i + 8), a2);
	}
	for (; i < k_interp_points; i += 4)
		a0 = _mm256_fmadd_pd(_mm256_loadu_pd(c + i), _mm256_loadu_pd(p + i), a0);

	__m256d a = _mm256_add_pd(_mm256_add_pd(a0, a1), a2);
	__m128d h = _mm_add_pd(_mm256_castpd256_pd128(a), _mm256_extractf128_pd(a, 1));
	return _mm_cvtsd_f64(_mm_add_sd(h, _mm_unpackhi_pd(h, h)));
}
#else
inline double interpolate_dot(const double* c, const double* p)
{
	// 4 independent sums (the compiler can make SIMD of this without fast-math)
	double r[4] = { 0.0, 0.0, 0.0, 0.0 };
	int i = 0;
	for (; i + 4 <= k_interp_points; i += 4)
		for (int j = 0; j < 4; ++j)
			r[j] += c[i + j] * p[i + j];
	for (; i < k_interp_points; ++i)
		r[0] += c[i] * p[i];
	return (r[0] + r[1]) + (r[2] + r[3]);
}
#endif

struct InterpolatedSampler : ISampleProducer
{
	ISampleProducer* _input;
	int _channel_count;
	int _out_sr;

	enum {
		k_bufs = 256, // interpolation only uses k_interp_points samples (at most k_bufs / 2 + 1)
		k_half = k_bufs >> 1
	};

	static_assert(k_interp_points <= k_bufs / 2 + 1, "the ring buffer is too short for this many points");

	struct Buf {
		// the first k_interp_points - 1 samples are repeated after the end, so that a window that
		// crosses the end of the ring is contiguous
		double _b[k_bufs + k_interp_points] = { -0.99 }; // fixme should never be visited
	};

	std::vector<double*> _fill_planes;

	Buf* _bufs;

	int _read_index;
	int _read_index_frac;
	int _read_index_frac_add;
	int _read_index_frac_limit;
	double _read_index_frac_limit_recip;

	// The fractional position only takes _read_index_frac_limit different values (the output rate over
	// the greatest common divisor of the rates, 160 for 44.1k -> 48k), so the weights are made once.
	// With a more unusual rate pair than that the weights are made for every frame.
	enum { k_max_weight_sets = 2048 };
	std::vector<double> _weights;

	InterpolatedSampler(int sr, ISampleProducer* input)
	{
		_input = input;
		_channel_count = input->get_channel_count();
		_out_sr = sr;

		_read_index = 0;

		_read_index_frac = 0;
		{
			// the position is counted in steps of the greatest common divisor of the rates
			int a = input->get_sample_rate(), b = sr;
			while (b)
			{
				int t = a % b;
				a = b;
				b = t;
			}
			_read_index_frac_add = input->get_sample_rate() / a;
			_read_index_frac_limit = sr / a;
			_read_index_frac_limit_recip = 1.0 / (double)_read_index_frac_limit;
		}

		if (_read_index_frac_limit <= k_max_weight_sets)
		{
			_weights.resize((size_t)_read_index_frac_limit * k_interp_points);
			for (int i = 0; i < _read_index_frac_limit; ++i)
				lagrange_weights(&_weights[(size_t)i * k_interp_points], (double)i * _read_index_frac_limit_recip);
		}

		_fill_planes.resize((size_t)_channel_count);

		_bufs = new Buf[(size_t)_channel_count];

		// note: induced k_interp_lead samples of latency
		// but skip all up to that point
		int padding = input->get_padding_frame_count();
		padding -= k_interp_lead;
		input->skip_next(padding);

		// fill first half of buffer with actual data
		internal_fill_buffers(0);
		internal_fill_buffers(k_half);
	}

	~InterpolatedSampler()
	{
		delete[] _bufs;
		delete _input;
	}

	int get_sample_rate() override { return _out_sr; };
	int get_channel_count() override { return _channel_count; }

	void internal_fill_buffers(size_t ofs)
	{
		// the input writes straight into the ring buffers
		for (int c = 0; c < _channel_count; ++c)
			_fill_planes[(size_t)c] = _bufs[c]._b + ofs;
		_input->get_next(_fill_planes.data(), k_half);

		for (int c = 0; c < _channel_count; ++c)
			mirror_head(c, ofs);
	}

	// keep the copy of the start of the ring after its end up to date
	void mirror_head(int c, size_t ofs)
	{
		if (ofs == 0)
			memcpy(_bufs[c]._b + k_bufs, _bufs[c]._b, (k_interp_points - 1) * sizeof(double));
	}

	int get_padding_frame_count() override
	{
		// the padding is eaten in constructor and return 0 here
		return 0;
	}

	void get_next(double* const* planes, int64_t frame_count) override
	{
		for (int64_t frame_index = 0; frame_index < frame_count; ++frame_index)
		{
			// weights (common for all channels)
			double coef_buf[k_interp_points];
			const double* coef;
			if (!_weights.empty())
				coef = &_weights[(size_t)_read_index_frac * k_interp_points];
			else
			{
				lagrange_weights(coef_buf, (double)_read_index_frac * _read_index_frac_limit_recip);
				coef = coef_buf;
			}

			for (int c = 0; c < _channel_count; ++c)
				planes[c][frame_index] = interpolate_dot(coef, _bufs[c]._b + _read_index);

			// move index
			_read_index_frac += _read_index_frac_add;

			// handle wrapping (maybe trust modulo here)
			while (_read_index_frac >= _read_index_frac_limit)
			{
				++_read_index;
				_read_index_frac -= _read_index_frac_limit;

				switch (_read_index)
				{
				case k_half:
					internal_fill_buffers(0);
					break;
				case k_bufs:
					internal_fill_buffers(k_half);
					_read_index = 0;
					break;
				}
			}

		}
	}

	void skip_next(int64_t frame_count) override
	{
		for (int64_t frame_index = 0; frame_index < frame_count; ++frame_index)
		{
			// move index
			_read_index_frac += _read_index_frac_add;

			// handle wrapping (maybe trust modulo here)
			while (_read_index_frac >= _read_index_frac_limit)
			{
				++_read_index;
				_read_index_frac -= _read_index_frac_limit;

				switch (_read_index)
				{
				case k_half:
					internal_fill_buffers(0);
					break;
				case k_bufs:
					internal_fill_buffers(k_half);
					_read_index = 0;
					break;
				}
			}

		}
	}
};
