#pragma warning( disable : 4514 ) // unused inl. removed
#pragma warning( disable : 4710 ) // not inlined
#pragma warning( disable : 4711 ) // inline expansion
#pragma warning( disable : 4820 ) // padding
#pragma warning( disable : 5045 ) // spectre

#include "dep/pffft-double.h"

#include <vector>
#include <cassert>
#include <cstring> // for memset
#include <cstdio>

#define _USE_MATH_DEFINES
#include <math.h> // for M_PI
#include <cmath> // for std::fma

#include <limits> // for epsilon

#include "streamer.h"
#include "sample_producer.h"



// hamming is bad
// Blackman–Harris window
// Dolph–Chebyshev window
// Generalized adaptive polynomial (GAP) window

//_blackman_nuttall
inline double win_function(double p)
{
	double v =
		+ 0.3635819
		- 0.4891775 * cos(p * M_PI * 2.0)
		+ 0.1365995 * cos(p * M_PI * 4.0)
		- 0.0106411 * cos(p * M_PI * 6.0);

	return v;
}

// Kaiser window, 1 in the middle and 1/I0(beta) at the ends (p is 0..1)
static double bessel_i0(double x)
{
	double sum = 1.0, term = 1.0;
	const double q = x * x * 0.25;
	for (int k = 1; k < 500; ++k)
	{
		term *= q / ((double)k * (double)k);
		sum += term;
		if (term < sum * 1e-17)
			break;
	}
	return sum;
}

inline double kaiser_function(double p, double beta, double recip_i0_beta)
{
	double x = 2.0 * p - 1.0;
	double a = 1.0 - x * x;
	if (a < 0.0)
		a = 0.0;
	return bessel_i0(beta * sqrt(a)) * recip_i0_beta;
}

// The window decides both the ripple in the passband and the width of the transition band of the
// filter. kaiser_beta == 0 uses the Blackman-Nuttall window above, otherwise a Kaiser window: the
// higher beta the flatter the passband (beta 14: 4e-9, beta 20: 2e-10 relative ripple, where
// Blackman-Nuttall has 2e-6) and the wider the transition band.
void create_windowed_sinc(double* dest, int count, double window_time_scale, double window_amp_scale, double kaiser_beta)
{
	constexpr double epsilon = std::numeric_limits<double>::epsilon();
	double recip = 1.0 / count;
	double recip_i0 = kaiser_beta > 0.0 ? 1.0 / bessel_i0(kaiser_beta) : 1.0;
	double mul = M_PI * count * 0.5 * window_time_scale;
	for (int i = 0; i < count; ++i)
	{
		double p01 = (i + 0.5) * recip; // 0..1
		double x = (p01 * 2.0) - 1.0;   // -1 .. 1
		double win = (kaiser_beta > 0.0 ? kaiser_function(p01, kaiser_beta, recip_i0) : win_function(p01)) * window_amp_scale;
		double pN = x * mul; // normalized -> sin
		if (abs(pN) > epsilon)
		{
			double sinc = sin(pN) / pN;
			double v = sinc * win;
			dest[i] = v;
		}
		else
		{
			dest[i] = win;
		}
	}
}





// Polyphase overlap-save upsampler.
//
// Zero-stuffing by U and filtering with an L tap kernel h is the same as U shorter filters running
// at the input rate: y[U*k + p] = sum_m h[U*m + p] * x[k - m]. So the input block is transformed once
// per channel, and each of the U phases multiplies with its own kernel spectrum and does one inverse
// transform. The transforms are U times shorter than on the zero-stuffed signal, and the zeros are
// never convolved. Same kernel, so the output equals the zero-stuffed version up to rounding.
struct StreamerPoly : ISampleProducer
{
	int _up;
	int _filter_len;	// kernel taps (odd, so the delay is a whole number of output frames)
	int _lp;			// taps per phase
	int _n;				// transform size per phase
	int _block;			// new input frames per transform (_n - _lp)

	ISampleProducer* _input;
	int _channel_count;
	int _sr;

	PFFFTD_Setup* _fft;
	double* _work;
	double* _kernels;	// _up spectra of _n doubles
	double* _tmp_freq;
	double* _tmp_time;

	struct Chan
	{
		double* in_time;	// last _lp input frames followed by the new block
		double* in_freq;
		double* out_inter;	// _block * _up output frames, in output order
	};
	std::vector<Chan> _ch;
	std::vector<double*> _in_planes;

	int64_t _out_index;		// into _block * _up

	// Overlap-save wastes _lp of every transform, so a transform of 4x _lp (rounded up to a power of
	// two) is used. Very large transforms stop paying off (cache), those keep 3x.
	static int choose_transform_size(int lp)
	{
		const int k_max_for_4x = 1 << 17;
		int n = 64;
		while (n < lp * 4)
			n <<= 1;
		if (n > k_max_for_4x)
		{
			n = 64;
			while (n < lp * 3)
				n <<= 1;
		}
		return n;
	}

	StreamerPoly(const double* kernel, int filter_len, int up, ISampleProducer* input)
	{
		assert((filter_len & 1) == 1);

		_up = up;
		_filter_len = filter_len;
		_lp = (filter_len + up - 1) / up;
		_n = choose_transform_size(_lp);
		_block = _n - _lp;

		_input = input;
		_channel_count = input->get_channel_count();
		_sr = input->get_sample_rate() * up;

		_fft = pffftd_new_setup(_n, PFFFTD_REAL);
		_work = (double*)pffftd_aligned_malloc((size_t)_n * sizeof(double));
		_tmp_freq = (double*)pffftd_aligned_malloc((size_t)_n * sizeof(double));
		_tmp_time = (double*)pffftd_aligned_malloc((size_t)_n * sizeof(double));
		_kernels = (double*)pffftd_aligned_malloc((size_t)_n * (size_t)up * sizeof(double));

		// spectrum of every phase of the kernel
		double* tmp = (double*)pffftd_aligned_malloc((size_t)_n * sizeof(double));
		for (int p = 0; p < up; ++p)
		{
			memset(tmp, 0, (size_t)_n * sizeof(double));
			for (int m = 0; m < _lp; ++m)
			{
				int idx = up * m + p;
				tmp[m] = (idx < filter_len) ? kernel[idx] : 0.0;
			}
			pffftd_transform(_fft, tmp, _kernels + (size_t)p * (size_t)_n, _work, PFFFTD_FORWARD);
		}
		pffftd_aligned_free(tmp);

		_ch.resize((size_t)_channel_count);
		for (Chan& c : _ch)
		{
			c.in_time = (double*)pffftd_aligned_malloc((size_t)_n * sizeof(double));
			c.in_freq = (double*)pffftd_aligned_malloc((size_t)_n * sizeof(double));
			memset(c.in_time, 0, (size_t)_n * sizeof(double));
			c.out_inter = new double[(size_t)_block * (size_t)_up];
		}
		_in_planes.resize((size_t)_channel_count);

		_out_index = (int64_t)_block * _up; // force the first fill

		fprintf(stderr, "Polyphase: up=%d, taps/phase=%d, transform=%d, block=%d\n", _up, _lp, _n, _block);
		fflush(stderr);
	}

	~StreamerPoly()
	{
		for (Chan& c : _ch)
		{
			pffftd_aligned_free(c.in_time);
			pffftd_aligned_free(c.in_freq);
			delete[] c.out_inter;
		}
		pffftd_aligned_free(_kernels);
		pffftd_aligned_free(_tmp_freq);
		pffftd_aligned_free(_tmp_time);
		pffftd_aligned_free(_work);
		pffftd_destroy_setup(_fft);
		delete _input;
	}

	int get_sample_rate() override { return _sr; }
	int get_channel_count() override { return _channel_count; }

	int get_padding_frame_count() override
	{
		int external_upsampled_padding = _input->get_padding_frame_count() * _up;
		int internal_padding = (_filter_len - 1) / 2;
		return external_upsampled_padding + internal_padding;
	}

	void fill()
	{
		const int C = _channel_count;
		// the input writes the new block straight after the history of each channel
		for (int c = 0; c < C; ++c)
			_in_planes[(size_t)c] = _ch[(size_t)c].in_time + _lp;
		_input->get_next(_in_planes.data(), _block);

		const double scale = 1.0 / (double)_n; // needs to be double here
		for (int c = 0; c < C; ++c)
		{
			Chan& ch = _ch[(size_t)c];

			pffftd_transform(_fft, ch.in_time, ch.in_freq, _work, PFFFTD_FORWARD);

			// keep the tail as the history of the next block
			memmove(ch.in_time, ch.in_time + _block, (size_t)_lp * sizeof(double));

			for (int p = 0; p < _up; ++p)
			{
				pffftd_zconvolve_no_accumulate(_fft, ch.in_freq, _kernels + (size_t)p * (size_t)_n, _tmp_freq, scale);
				pffftd_transform(_fft, _tmp_freq, _tmp_time, _work, PFFFTD_BACKWARD);

				// the first _lp results are wrapped around, the rest is valid; interleave the phases
				const double* y = _tmp_time + _lp;
				double* o = ch.out_inter + p;
				for (int k = 0; k < _block; ++k)
					o[(size_t)k * (size_t)_up] = y[k];
			}
		}

		_out_index = 0;
	}

	void get_next(double* const* planes, int64_t frame_count) override
	{
		const int64_t total = (int64_t)_block * _up;
		const int C = _channel_count;
		int64_t done = 0;
		while (done < frame_count)
		{
			if (_out_index >= total)
				fill();

			int64_t run = total - _out_index;
			if (run > frame_count - done)
				run = frame_count - done;

			for (int c = 0; c < C; ++c)
				memcpy(planes[c] + done, _ch[(size_t)c].out_inter + _out_index, (size_t)run * sizeof(double));

			_out_index += run;
			done += run;
		}
	}

	void skip_next(int64_t frame_count) override
	{
		const int64_t total = (int64_t)_block * _up;
		for (int64_t i = 0; i < frame_count; ++i)
		{
			if (_out_index >= total)
				fill();
			++_out_index;
		}
	}
};

#ifndef FLAG_OVERSAMPLE
#define FLAG_OVERSAMPLE 2 // see interpolated_sampler.inl (needs a 2x first stage, so an even number)
#endif
#include "trivial_decimator.inl"
#include "interpolated_sampler.inl"



// Double-double arithmetic (a value is hi + lo, with |lo| <= half an ulp of hi, about 32 digits) for
// the normalization of the kernels. It only needs IEEE double and std::fma, so it gives the same result
// with every compiler, which long double does not (it is just a double with MSVC and on Apple Silicon).
// It must not be built with -ffast-math (or anything else that reassociates additions), and on 32 bit
// x86 it needs SSE2 math (no x87 excess precision).
struct DoubleDouble
{
	double hi;
	double lo;
};

// a + b exactly as hi + lo (Knuth's two-sum)
static inline DoubleDouble two_sum(double a, double b)
{
	const double s = a + b;
	const double bb = s - a;
	return { s, (a - (s - bb)) + (b - bb) };
}

// hi + lo renormalized, needs |a| >= |b| (or a == 0)
static inline DoubleDouble fast_two_sum(double a, double b)
{
	const double s = a + b;
	return { s, b - (s - a) };
}

static inline DoubleDouble dd_add(DoubleDouble a, double b)
{
	const DoubleDouble s = two_sum(a.hi, b);
	return fast_two_sum(s.hi, s.lo + a.lo);
}

// 1 / a, one Newton step from the double precision reciprocal (good to about 1e-32)
static inline DoubleDouble dd_reciprocal(DoubleDouble a)
{
	const double m0 = 1.0 / a.hi;
	const double p = a.hi * m0;
	// 1 - a * m0, where 1 - p is exact (p is within a few ulp of 1)
	const double r = ((1.0 - p) - std::fma(a.hi, m0, -p)) - a.lo * m0;
	return fast_two_sum(m0, m0 * r);
}

// x * m rounded to double once (instead of twice, x * m.hi and then adding the rest)
static inline double dd_scale(double x, DoubleDouble m)
{
	const double p = x * m.hi;
	const double e = std::fma(x, m.hi, -p); // the rounding error of p, exact
	return p + (e + x * m.lo);
}

// Gives every polyphase phase of the kernel the same gain (1). The windowed sinc is not exactly 1 by
// itself: the window leaves a passband ripple, and the phases differ by about the stopband level. This
// also makes the gain of the whole kernel exactly up, so the whole kernel needs no normalization.
//
// This is done in double-double (see above) and every tap is rounded to double once. With plain double
// the sum of ~18000 taps is only good to about 1e-14, and the gain difference between the phases shows
// up as an image of the passband mirrored around half the filter's sample rate (-285 dB, at 74-96 kHz
// for the 2x first stage of 96k -> 44.1k).
void normalize_filter(double* filter_kernel, int filter_len, int up)
{
	for (int phase = 0; phase < up; ++phase)
	{
		DoubleDouble sum = { 0.0, 0.0 };
		for (int i = phase; i < filter_len; i += up)
			sum = dd_add(sum, filter_kernel[i]);

		const DoubleDouble mul = dd_reciprocal(sum);
		for (int i = phase; i < filter_len; i += up)
			filter_kernel[i] = dd_scale(filter_kernel[i], mul);
	}
}

void create_filter_self_convolved(double* out_kernel_buffer, int len1, int transform_size, double bw, double up, double kaiser_beta)
{
	PFFFTD_Setup* fft = pffftd_new_setup(transform_size, PFFFTD_REAL);
	double* buf_work = (double*)pffftd_aligned_malloc(transform_size * sizeof(double));

	// create initial filters
	double* filter1 = (double*)pffftd_aligned_malloc(transform_size * sizeof(double));
	memset(filter1, 0, transform_size * sizeof(double));
	double scale_len = bw / up;
	double scale_amp = bw / sqrt(up);
	create_windowed_sinc(filter1, len1, scale_len, scale_amp, kaiser_beta);

	double* buf_freq1 = (double*)pffftd_aligned_malloc(transform_size * sizeof(double));
	pffftd_transform(fft, filter1, buf_freq1, buf_work, PFFFTD_FORWARD);

	double* buf_freq3 = (double*)pffftd_aligned_malloc(transform_size * sizeof(double));
	double transform_recip = 1.0 / transform_size;

	// self convolve
	pffftd_zconvolve_no_accumulate(fft, buf_freq1, buf_freq1, buf_freq3, transform_recip); // convolve
	pffftd_transform(fft, buf_freq3, out_kernel_buffer, buf_work, PFFFTD_BACKWARD);

	pffftd_aligned_free(buf_freq3);
	pffftd_aligned_free(buf_freq1);
	pffftd_aligned_free(filter1);
	pffftd_aligned_free(buf_work);
	pffftd_destroy_setup(fft);
}







// 11 -> 2048
// 12 -> 4096
// 13 -> 8192
// 14 -> 16k
// 15 -> 32k
// 16 -> 64k
// 17 -> 128k
// 18 -> 256k
// 19 -> 512k
// 20 -> 1M
// 21 -> 2M
// 22 -> 4M
// 23 -> 8M

ISampleProducer* make_integer_upsampler(int up, double bw, ISampleProducer* input, int quality_percentage, int limit, double kaiser_beta)
{
	// formula to deal with BW-limiting and upsampling
	int filter_1_half_len = 500 + up * 500;
	// filter_1_half_len = 1000 + up * 1000; // no amplification at nyqvist
	// filter_1_half_len = 2000 + up * 2000;

	if (quality_percentage > 95)
		filter_1_half_len = 3000 + up * 3000;

	// filter_1_half_len = 4000 + up * 4000;


	// clamp
	if (filter_1_half_len > limit)
	{
		fprintf(stderr, "limit half-len to %d\n", limit);
		filter_1_half_len = limit;
	}

	int filter_1_len = filter_1_half_len * 2 + 1;

	// IMPORTANT: the length of self-convolving?
	int filter_2_len = filter_1_len * 2 - 1;

	// The kernel is created in a temp-location, in a buffer the size of the transform the old
	// zero-stuffed overlap-save used (4x the filter length, 3x above 2^17): the kernel design takes
	// its size from that, so keeping it keeps the kernels identical to before.
	int transform_len = 64;
	while (transform_len < filter_2_len * 4)
		transform_len <<= 1;
	if (transform_len > (1 << 17))
	{
		transform_len = 64;
		while (transform_len < filter_2_len * 3)
			transform_len <<= 1;
	}

	fprintf(stderr, "filter-len=%d, BW=%f\n", filter_2_len, bw);
	fflush(stderr);

	double* filter_kernel = (double*)pffftd_aligned_malloc(transform_len * sizeof(double)); // filter_kernel is only used in init
	memset(filter_kernel, 0, transform_len * sizeof(double));
	create_filter_self_convolved(filter_kernel, filter_1_len, transform_len, bw, up, kaiser_beta);

	normalize_filter(filter_kernel, filter_2_len, up);

	ISampleProducer* upsampler = new StreamerPoly(filter_kernel, filter_2_len, up, input);

	pffftd_aligned_free(filter_kernel); // filter_kernel is only used in init

	return upsampler;
}








// Windows of the filters. From quality 90 up the filters are long enough for Kaiser windows, which
// have a much flatter passband than Blackman-Nuttall (gain error about 4e-8 dB instead of 5e-6 dB, see
// create_windowed_sinc). The first stage keeps a sharp transition, so a moderate beta (it sets how
// close to the Nyquist frequency the foldback is kept below -100 dB). The second stage of a pair has
// a wide transition (cutoff at 0.75 of its Nyquist frequency) and can use a very high beta.
// Below quality 90 the filters are very short and Blackman-Nuttall is the better choice.
static double first_stage_window_beta(int quality_percentage)
{
	return quality_percentage >= 90 ? 14.0 : 0.0;
}

static double second_stage_window_beta(int quality_percentage)
{
	return quality_percentage >= 90 ? 20.0 : 0.0;
}

ISampleProducer* make_upsampler_pair(int up1, int up2, double bw, ISampleProducer* input, int quality_percentage)
{
	fprintf(stderr, "Up-pair of %dx(HQ) and %dx\n", up1, up2);

	// Half-length limit of the second stage (with the Kaiser window the passband ripple is far below
	// the other errors at this length).
	int limit = 600;
	if (quality_percentage < 90)
		limit = 80;

	ISampleProducer* first = make_integer_upsampler(up1, bw, input, quality_percentage, 100000, first_stage_window_beta(quality_percentage));
	return make_integer_upsampler(up2, 0.75, first, quality_percentage, limit, second_stage_window_beta(quality_percentage));
}

ISampleProducer* make_upsampler_chain(int up, double bw, ISampleProducer* input, int quality_percentage)
{
	// try split in 2
	int factors[] = { 2,3,5 };
	int fcount = sizeof(factors) / sizeof(int);
	for (int i = 0 ; i < fcount; ++i)
	{
		// find the lowest factor and use HQ for that
		int f = factors[i];
		if (f >= up)
			break;

		if ((up % f) == 0)
			return make_upsampler_pair(f, up / f, bw, input, quality_percentage);
	}

	// need to use HQ for whole thing
	return make_integer_upsampler(up, bw, input, quality_percentage, 100000, first_stage_window_beta(quality_percentage));
}

// A ratio with both an upsampling and a decimation factor (2/3, 6/5, 15/16...) is better done by the
// interpolated path: the filters of the exact way run at up times the input rate, which is as slow or
// slower (6/5 and 4/5 about 30 % slower, 23/24 3 times) and gives worse foldback for factors without a
// 2x first stage (5, 7, 11, 23: -80 to -91 dB). Only the cases that need no interpolation at all stay
// exact: plain integer upsampling and plain decimation (up == 1), both clearly faster (30-45 %).
static bool exact_ratio_ok(int up, int decimate)
{
	return decimate == 1 || up == 1;
}

ISampleProducer* streamer_factory(ISampleProducer* input, int sr_out, int quality_percentage)
{
	int sr_in = input->get_sample_rate();

	// fixme bw can be input
	// but currently is kind of connected to the filter-size
	double bw = 0.9992;
	
	if (quality_percentage < 90)
		bw = 0.995;

	// Downsampling: the filter has to remove everything above the output Nyquist, or it folds back.
	// The transition band of the filters is as wide in Hz as the sample rate of their stage divided by
	// their length, and the length is fixed, so the cutoff has to be further below the output Nyquist
	// the higher the input rate is (a fixed margin gave -55 dB foldback at 96k -> 44.1k).
	if (sr_out < sr_in)
	{
		const double nyq_out = 0.5 * (double)sr_out;
		double margin = 3.6e-4 * (double)sr_in;
		const double min_margin = (1.0 - bw) * nyq_out;
		if (margin < min_margin)
			margin = min_margin;
		bw = (nyq_out - margin) / (0.5 * (double)sr_in); // relative to the input Nyquist

		// Band limit only (see the end of this function): a little more margin, see k_band_limit_beta
		if (bw <= 0.5)
		{
			margin = 4.0e-4 * (double)sr_in;
			bw = (nyq_out - margin) / (0.5 * (double)sr_in);
		}
	}

	// try and find integer ratio (too high becomes very expensive)
	for (int up = 1; up <= 32; ++up)
	{
		for (int decimate = 1; decimate < 513; ++decimate)
		{
			if ( (sr_out * decimate) == (sr_in * up))
			{
				if (!exact_ratio_ok(up, decimate))
					goto interpolated;

				// found an integer ratio, very cool, avoids interpolation
				ISampleProducer* upsampler = make_upsampler_chain(up, bw, input, quality_percentage);
				if (1 == decimate)
				{
					// if decimate with 1, just pass-through instead...
					fprintf(stderr, "Integer Upsampling: up = %d\n", up);
					return upsampler;
				}

				fprintf(stderr, "Rational: %d / %d\n", up, decimate);
				return new TrivialDecimator(decimate, upsampler);
			}
		}
	}

interpolated:
	// The interpolator needs its input to be band limited to at most 0.25 cycles per sample (see
	// interpolated_sampler.inl). The filter cutoff is bw * 0.5 cycles per sample of the input, so when
	// downsampling by about 2 or more (96k -> 44.1k) the band limit is all that is needed, and the 2x
	// upsampling (twice the filtering, twice the samples to interpolate) is left out.
	const int oversample = (bw <= 0.5) ? 1 : (int)FLAG_OVERSAMPLE;
	fprintf(stderr, "No integer ratio: %d / %d (interpolating sampler, through %dx)\n", sr_out, sr_in, oversample);
	if (oversample == 1)
	{
		// A higher beta than the 2x first stage uses (14): the stopband just above the output Nyquist
		// frequency is deeper, at the price of a wider transition. Seen in the sweep spectrogram of the
		// benchmark (1 to 44 kHz at 96 kHz to 44.1 kHz): the sweep keeps leaking out for a moment after it
		// passes Nyquist, and 26 leaks about as little as the 2x stage did (14: more, 30 and up: foldback
		// tone just above Nyquist gets worse than -100 dB).
		const double k_band_limit_beta = (quality_percentage >= 90) ? 26.0 : 0.0;
		return new InterpolatedSampler(sr_out, make_integer_upsampler(1, bw, input, quality_percentage, 100000, k_band_limit_beta));
	}
	return new InterpolatedSampler(sr_out, make_upsampler_chain(oversample, bw, input, quality_percentage));
}


