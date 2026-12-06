#pragma warning( disable : 4514 ) // unused inl. removed
#pragma warning( disable : 4710 ) // not inlined
#pragma warning( disable : 4711 ) // inline expansion
#pragma warning( disable : 4820 ) // padding
#pragma warning( disable : 5045 ) // spectre

#include "dep/pffft-double.h"

#include <vector>
#include <cassert>
#include <cstring> // for memset
#include <string> // for debugging

#define _USE_MATH_DEFINES
#include <math.h> // for M_PI

#include <limits> // for epsilon

#include "ok_interp.inl"
#include "streamer.h"
#include "sample_producer.h"

#include "writer.h" // for simple write mono


// hamming is bad
// Blackman–Harris window
// Dolph–Chebyshev window
// Generalized adaptive polynomial (GAP) window

#if 0
// blackman
inline double win_function(double p)
{
	double v =
		+ 0.42
		- 0.50 * cos(p * M_PI * 2.0) +
		+ 0.08 * cos(p * M_PI * 4.0);
	return v;
}
#endif


#if 1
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
#endif

// 
void create_windowed_sinc(double* dest, int count, double window_time_scale, double window_amp_scale)
{
	constexpr double epsilon = std::numeric_limits<double>::epsilon();
	double recip = 1.0 / count;
	double mul = M_PI * count * 0.5 * window_time_scale;
	for (int i = 0; i < count; ++i)
	{
		double p01 = (i + 0.5) * recip; // 0..1
		double x = (p01 * 2.0) - 1.0;   // -1 .. 1
		double win = win_function(p01) * window_amp_scale;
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
	std::vector<double> _in_block;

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
		_in_block.resize((size_t)_block * (size_t)_channel_count);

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
		_input->get_next(_in_block.data(), _block);

		const double scale = 1.0 / (double)_n; // needs to be double here
		for (int c = 0; c < C; ++c)
		{
			Chan& ch = _ch[(size_t)c];

			// de-interleave
			double* dst = ch.in_time + _lp;
			const double* src = _in_block.data() + c;
			for (int i = 0; i < _block; ++i)
				dst[i] = src[(size_t)i * (size_t)C];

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

	void get_next(double* buf_interleaved, int64_t frame_count) override
	{
		const int64_t total = (int64_t)_block * _up;
		const int C = _channel_count;
		for (int64_t i = 0; i < frame_count; ++i)
		{
			if (_out_index >= total)
				fill();
			for (int c = 0; c < C; ++c)
				*buf_interleaved++ = _ch[(size_t)c].out_inter[_out_index];
			++_out_index;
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

#include "trivial_decimator.inl"
#include "interpolated_sampler.inl"



// maybe normalize each phase?
// or just the whole kernel
void normalize_filter(double* filter_kernel, int filter_len, int up)
{
#if 0
	// ensure symmetry
	{
		int a = 0;
		int b = filter_len - 1;
		for (; a < b; ++a, --b)
		{
			double diff = (filter_kernel[a] - filter_kernel[b]);
			if (fabs(diff) > 0.000001)
				fputs("no symmetry, internal bug\n", stderr);
		}
	}
#endif

#if 1
	for (int phase = 0; phase < up; ++phase)
	{
		double sum = 0.0;
		for (int i = phase; i < filter_len; i += up)
			sum += filter_kernel[i];

		double mul = 1.0 / sum;

		//uint64_t* mul_p = (uint64_t*)&mul;
		//printf("phase=%i/%i, mul=%g %llx\n", phase, up, mul, *mul_p);

		for (int i = phase; i < filter_len; i += up)
			filter_kernel[i] *= mul;
	}
#endif

#if 1
	// finally full normalize
	{
		double sum = 0.0;
		for (int i = 0; i < filter_len; ++i)
			sum += filter_kernel[i];

		double mul = (double)up / sum;

		// uint64_t* mul_p = (uint64_t*)&mul;
		// printf("FINAL, mul=%g %llx\n", mul, *mul_p);

		for (int i = 0; i < filter_len; ++i)
			filter_kernel[i] *= mul;
	}
#endif

}

void create_filter_self_convolved(double* out_kernel_buffer, int len1, int transform_size, double bw, double up)
{
	PFFFTD_Setup* fft = pffftd_new_setup(transform_size, PFFFTD_REAL);
	double* buf_work = (double*)pffftd_aligned_malloc(transform_size * sizeof(double));

	// create initial filters
	double* filter1 = (double*)pffftd_aligned_malloc(transform_size * sizeof(double));
	memset(filter1, 0, transform_size * sizeof(double));
	double scale_len = bw / up;
	double scale_amp = bw / sqrt(up);
	create_windowed_sinc(filter1, len1, scale_len, scale_amp);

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

// The interpolating sampler (6-point, 5th order polynomial on a 32x oversampled signal) is not
// flat: its gain droops with the square of the frequency (-0.01 dB at 15 kHz for a 44.1 kHz input,
// -0.02 dB at 20 kHz). The droop is the same at every fractional position, so a fixed correction
// is enough. It is folded into the kernel of the last upsampler in front of the interpolator,
// which costs nothing at run time.
//
// The frequency axis is the 32x grid, where the input Nyquist is always pi/32 whatever the input
// sample rate is, so one correction fits all rates.
//
// Designs a symmetric 5-tap correction c[0] + c[1]*(z + 1/z) + c[2]*(z^2 + 1/z^2) with DC gain 1
// whose response is the inverse of the interpolator's gain, least squares over 0..pi/32.
void design_interpolator_compensation(double c[3])
{
	const int k_phases = 32;	// fractional positions averaged
	const int k_freqs = 64;
	const double w_max = M_PI / 32.0;

	// impulse responses h[phase][j] of the interpolator (it is linear in the six input samples)
	double h[k_phases][6];
	for (int p = 0; p < k_phases; ++p)
	{
		double frac = (double)p / (double)k_phases;
		for (int j = 0; j < 6; ++j)
		{
			double buf[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
			buf[j] = 1.0;
			h[p][j] = sample_32x_6p_5z(buf, 7, 0, frac);
		}
	}

	// least squares: minimise sum (1 + a1*f1(w) + a2*f2(w) - G(w))^2 with f_k = 2*(cos(k*w) - 1)
	double m11 = 0, m12 = 0, m22 = 0, r1 = 0, r2 = 0;
	for (int i = 1; i <= k_freqs; ++i)
	{
		double w = w_max * (double)i / (double)k_freqs;

		// gain of the interpolator at w, averaged over the fractional positions
		// a sine at w gives sum_j h_j(t) e^(i*w*j), the ideal result is e^(i*w*(2+t))
		double gain = 0;
		for (int p = 0; p < k_phases; ++p)
		{
			double t = (double)p / (double)k_phases;
			double re = 0, im = 0;
			for (int j = 0; j < 6; ++j)
			{
				double ph = w * ((double)j - 2.0 - t);
				re += h[p][j] * cos(ph);
				im += h[p][j] * sin(ph);
			}
			gain += sqrt(re * re + im * im);
		}
		gain /= (double)k_phases;

		double target = 1.0 / gain - 1.0;
		double f1 = 2.0 * (cos(w) - 1.0);
		double f2 = 2.0 * (cos(2.0 * w) - 1.0);
		m11 += f1 * f1; m12 += f1 * f2; m22 += f2 * f2;
		r1 += f1 * target; r2 += f2 * target;
	}

	double det = m11 * m22 - m12 * m12;
	double a1 = (r1 * m22 - r2 * m12) / det;
	double a2 = (m11 * r2 - m12 * r1) / det;

	c[1] = a1;
	c[2] = a2;
	c[0] = 1.0 - 2.0 * (a1 + a2);
}

// convolve the kernel (in place) with the symmetric 5-tap filter, the few taps that would
// fall outside the kernel are dropped (the kernel is practically zero there)
void apply_compensation_to_kernel(double* kernel, int len, const double c[3])
{
	std::vector<double> src(kernel, kernel + len);
	for (int i = 0; i < len; ++i)
	{
		double v = c[0] * src[(size_t)i];
		for (int k = 1; k <= 2; ++k)
		{
			if (i - k >= 0)
				v += c[k] * src[(size_t)(i - k)];
			if (i + k < len)
				v += c[k] * src[(size_t)(i + k)];
		}
		kernel[i] = v;
	}
}

// compensate_interpolator: this is the last stage in front of an InterpolatedSampler
ISampleProducer* make_integer_upsampler(int up, double bw, ISampleProducer* input, int quality_percentage, int limit = 100000, bool compensate_interpolator = false)
{
	if (quality_percentage < 1)
		fputs("ERROR\n", stderr);

	if (quality_percentage > 100)
		fputs("ERROR\n", stderr);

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
	create_filter_self_convolved(filter_kernel, filter_1_len, transform_len, bw, up);

	if (compensate_interpolator)
	{
		double c[3];
		design_interpolator_compensation(c);
		apply_compensation_to_kernel(filter_kernel, filter_2_len, c);
	}

	normalize_filter(filter_kernel, filter_2_len, up);

	ISampleProducer* upsampler = new StreamerPoly(filter_kernel, filter_2_len, up, input);

	pffftd_aligned_free(filter_kernel); // filter_kernel is only used in init

	return upsampler;
}








ISampleProducer* make_upsampler_pair(int up1, int up2, double bw, ISampleProducer* input, int quality_percentage, bool compensate_interpolator)
{
	fprintf(stderr, "Up-pair of %dx(HQ) and %dx\n", up1, up2);
	// Half-length limit of the second stage. It decides the ripple in the passband of that stage, which
	// is a gain error that wiggles with frequency: 6e-5 dB at 600, 2e-6 dB at 2400 (96k -> 44.1k, 3 to 8 kHz).
	// Longer than that does not improve it any further.
	int limit = 2400;
	if (quality_percentage < 90)
		limit = 80;

	return make_integer_upsampler(up2, 0.75, make_integer_upsampler(up1, bw, input, quality_percentage), quality_percentage, limit, compensate_interpolator);
}

ISampleProducer* make_upsampler_chain(int up, double bw, ISampleProducer* input, int quality_percentage, bool compensate_interpolator = false)
{
#if 1
	// special case 1,2,3
	if (up < 4)
		return make_integer_upsampler(up, bw, input, quality_percentage, 100000, compensate_interpolator);

	// try split in 2
	int factors[] = { 2,3,5,7 };
	int fcount = sizeof(factors) / sizeof(int);
	for (int i = 0 ; i < fcount; ++i)
	{
		// find the lowest factor and use HQ for that
		int f = factors[i];
		if (f >= up)
			break;

		if ((up % f) == 0)
			return make_upsampler_pair(f, up / f, bw, input, quality_percentage, compensate_interpolator);
	}
#endif

	// need to use HQ for whole thing
	return make_integer_upsampler(up, bw, input, quality_percentage, 100000, compensate_interpolator);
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
	}

	// try and find integer ratio (too high becomes very expensive)
	for (int up = 1; up <= 32; ++up)
	{
		for (int decimate = 1; decimate < 513; ++decimate)
		{
			if ( (sr_out * decimate) == (sr_in * up))
			{
				// found rational, very cool, avoids interpolation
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

	// interpolated
	fprintf(stderr, "Not rational enough: %d / %d (will go through 32x)\n", sr_out, sr_in);
	return new InterpolatedSampler(sr_out, make_upsampler_chain(32, bw, input, quality_percentage, true));
}


