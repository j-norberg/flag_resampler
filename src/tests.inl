// Self tests, run with --test. Included by main.cpp.
//
// Resamples sines in memory and measures what came out. For every channel the output is fitted
// with a sine of the known frequency (amplitude and phase free), which gives:
//
//   gain error     the output level relative to the input level, must be 0 dB
//   timing offset  a delay/advance of the output, must be 0 samples
//   residual       everything that is not that sine (noise, distortion, aliasing), relative to
//                  the sine level
//
// Each has its own limit, so a wrong gain is reported as a gain error instead of being mixed
// into one "error" number.
//
// Downsampling also gets a foldback test: a tone just above the output Nyquist frequency must not come
// back (mirrored) below it.

struct SineMeasurement
{
	double gain_db = 0;		// worst over channels (largest magnitude)
	double timing = 0;		// worst over channels, in output samples (largest magnitude), positive = output is early
	double residual_db = -400;	// worst over channels
	bool ok = false;		// false if the converter could not be created
};

const double k_input_amplitude = 0.5;

static std::vector<double> make_sine_interleaved(double freq, int sr, int64_t frames, int channels)
{
	std::vector<double> v((size_t)(frames * channels));
	for (int64_t i = 0; i < frames; ++i)
	{
		for (int c = 0; c < channels; ++c)
		{
			// different phase per channel so channel mixups are detected
			double ph = 2.0 * M_PI * freq * (double)i / (double)sr + 0.7 * c;
			v[(size_t)(i * channels + c)] = k_input_amplitude * sin(ph);
		}
	}
	return v;
}

// the producers are planar, the measurements work on interleaved data
static void get_next_interleaved(ISampleProducer* producer, double* out, int64_t frames, int channels)
{
	std::vector<double> planar((size_t)(frames * channels));
	std::vector<double*> planes((size_t)channels);
	for (int c = 0; c < channels; ++c)
		planes[(size_t)c] = planar.data() + (size_t)c * (size_t)frames;
	producer->get_next(planes.data(), frames);
	for (int c = 0; c < channels; ++c)
		for (int64_t i = 0; i < frames; ++i)
			out[i * channels + c] = planes[(size_t)c][i];
}

static SineMeasurement measure_sine(int in_sr, int out_sr, int channels, double freq)
{
	SineMeasurement m;

	// The signal starts and ends abruptly, which rings through the (long) filters. Only the middle,
	// further than the longest filter reaches from either end, is measured (the first stage filter
	// is up to about 0.8 s long at the lowest rate tested).
	const int64_t in_frames = (int64_t)in_sr * 6; // 6 seconds
	std::vector<double> in = make_sine_interleaved(freq, in_sr, in_frames, channels);

	MemoryReader* reader = new MemoryReader(in, in_sr, channels);
	std::unique_ptr<ISampleProducer> producer(streamer_factory(reader, out_sr, 100));
	if (!producer)
		return m;

	// same as the Writer: throw away the remaining padding
	producer->skip_next(producer->get_padding_frame_count());

	const int64_t out_frames = (out_sr * in_frames + (in_sr / 2)) / in_sr;
	std::vector<double> out((size_t)(out_frames * channels));
	get_next_interleaved(producer.get(), out.data(), out_frames, channels);

	const int64_t margin = (int64_t)out_sr * 2;
	m.ok = true;

	for (int c = 0; c < channels; ++c)
	{
		// least squares fit of out = a * sin + b * cos
		double sos = 0, soc = 0, sss = 0, scc = 0, ssc = 0;
		for (int64_t i = margin; i < out_frames - margin; ++i)
		{
			double ph = 2.0 * M_PI * freq * (double)i / (double)out_sr + 0.7 * c;
			double s = sin(ph);
			double co = cos(ph);
			double o = out[(size_t)(i * channels + c)];
			sos += o * s; soc += o * co; sss += s * s; scc += co * co; ssc += s * co;
		}

		double det = sss * scc - ssc * ssc;
		double a = (sos * scc - soc * ssc) / det;
		double b = (sss * soc - ssc * sos) / det;

		double amplitude = sqrt(a * a + b * b);
		double gain_db = 20.0 * log10(amplitude / k_input_amplitude);
		double timing = atan2(b, a) / (2.0 * M_PI * freq / (double)out_sr);

		// residual: what is left after removing the fitted sine (second pass, subtracting the
		// energies instead would lose all precision below about -130 dB)
		double res_energy = 0;
		double fit_energy = 0;
		for (int64_t i = margin; i < out_frames - margin; ++i)
		{
			double ph = 2.0 * M_PI * freq * (double)i / (double)out_sr + 0.7 * c;
			double fit = a * sin(ph) + b * cos(ph);
			double e = out[(size_t)(i * channels + c)] - fit;
			res_energy += e * e;
			fit_energy += fit * fit;
		}
		double residual_db = 10.0 * log10((res_energy + 1e-40) / fit_energy);

		if (fabs(gain_db) > fabs(m.gain_db)) m.gain_db = gain_db;
		if (fabs(timing) > fabs(m.timing)) m.timing = timing;
		if (residual_db > m.residual_db) m.residual_db = residual_db;
	}

	return m;
}

// Impulse response: a single sample of 1.0 in the middle of a silent mono signal. The converters are
// linear phase, so the response is symmetric around the position the impulse moves to, which gives
//
//   centroid error  the energy centre of the output minus the ideal position (impulse position times
//                   out_sr / in_sr), in output samples: the group delay, for all frequencies at once
//   asymmetry       largest difference between the samples k steps before and after the ideal position
//                   relative to the peak (only measured when that position is a whole sample)
//
// "aligned" puts the impulse where the ideal position is a whole sample, otherwise it lands in between.
struct ImpulseMeasurement
{
	double centroid_error = 0;	// output samples
	double asymmetry = 0;		// relative to the peak, 0 if not measured
	bool ok = false;
};

static ImpulseMeasurement measure_impulse(int in_sr, int out_sr, bool aligned)
{
	ImpulseMeasurement m;

	const int64_t in_frames = (int64_t)in_sr * 4;
	int64_t g = in_sr, b = out_sr;
	while (b)
	{
		int64_t t = g % b;
		g = b;
		b = t;
	}
	const int64_t step = in_sr / g; // impulse positions that are a multiple of this land on a whole output sample
	int64_t t0 = (in_frames / 2 / step) * step;
	if (!aligned && step > 1)
		t0 += 1;

	std::vector<double> in((size_t)in_frames, 0.0);
	in[(size_t)t0] = 1.0;

	std::unique_ptr<ISampleProducer> producer(streamer_factory(new MemoryReader(in, in_sr, 1), out_sr, 100));
	if (!producer)
		return m;
	producer->skip_next(producer->get_padding_frame_count());

	const int64_t out_frames = (out_sr * in_frames + (in_sr / 2)) / in_sr;
	std::vector<double> out((size_t)out_frames);
	get_next_interleaved(producer.get(), out.data(), out_frames, 1);

	const double ideal = (double)t0 * (double)out_sr / (double)in_sr;

	double sum_w = 0, sum_wx = 0, peak = 0;
	for (int64_t i = 0; i < out_frames; ++i)
	{
		double v = out[(size_t)i];
		sum_w += v * v;
		sum_wx += v * v * (double)i;
		if (fabs(v) > peak)
			peak = fabs(v);
	}
	m.centroid_error = sum_wx / sum_w - ideal;

	if (aligned)
	{
		const int64_t c = (int64_t)llround(ideal);
		const int64_t reach = 20000;
		double worst = 0;
		for (int64_t k = 1; k < reach && c - k >= 0 && c + k < out_frames; ++k)
			worst = fmax(worst, fabs(out[(size_t)(c + k)] - out[(size_t)(c - k)]));
		m.asymmetry = worst / peak;
	}

	m.ok = true;
	return m;
}

// Foldback (aliasing) near the output Nyquist: a sine slightly above the output Nyquist frequency
// folds to (out_sr - freq) if the filter lets it through. Returns the level of that frequency in the
// output relative to the input level in dB (-400 if the converter could not be created).
static double measure_foldback_db(int in_sr, int out_sr, double freq_above_nyquist)
{
	const double freq = 0.5 * out_sr + freq_above_nyquist;
	const double alias = (double)out_sr - freq;
	const int channels = 1;

	const int64_t in_frames = (int64_t)in_sr * 6;
	std::vector<double> in = make_sine_interleaved(freq, in_sr, in_frames, channels);

	MemoryReader* reader = new MemoryReader(in, in_sr, channels);
	std::unique_ptr<ISampleProducer> producer(streamer_factory(reader, out_sr, 100));
	if (!producer)
		return -400;

	producer->skip_next(producer->get_padding_frame_count());

	const int64_t out_frames = (out_sr * in_frames + (in_sr / 2)) / in_sr;
	std::vector<double> out((size_t)out_frames);
	get_next_interleaved(producer.get(), out.data(), out_frames, channels);

	// amplitude of the alias frequency (least squares fit with free phase; sin and cos are not exactly
	// orthogonal over the window, so the fit solves for both together)
	const int64_t margin = (int64_t)out_sr * 2;
	double sos = 0, soc = 0, sss = 0, scc = 0, ssc = 0;
	for (int64_t i = margin; i < out_frames - margin; ++i)
	{
		double ph = 2.0 * M_PI * alias * (double)i / (double)out_sr;
		double s = sin(ph);
		double co = cos(ph);
		double o = out[(size_t)i];
		sos += o * s; soc += o * co; sss += s * s; scc += co * co; ssc += s * co;
	}

	double det = sss * scc - ssc * ssc;
	double a = (sos * scc - soc * ssc) / det;
	double b = (sss * soc - ssc * sos) / det;
	double amplitude = sqrt(a * a + b * b);
	return 20.0 * log10((amplitude + 1e-30) / k_input_amplitude);
}

static int run_tests()
{
	struct Case { int in_sr; int out_sr; int channels; };
	const Case cases[] = {
		{ 32000, 48000, 1 }, // rational 3/2 (upsample + trivial decimator)
		{ 48000, 32000, 2 }, // rational 2/3
		{ 44100, 22050, 1 }, // integer down 2x
		{ 44100, 88200, 1 }, // integer up 2x
		{ 32000, 96000, 2 }, // integer up 3x
		{ 11025, 88200, 1 }, // integer up 8x (chain of two)
		{ 96000, 48000, 2 }, // integer down 2x, stereo
		{ 44100, 48000, 1 }, // not rational enough: 2x then the interpolating sampler
		{ 48000, 44100, 2 }, // interpolating sampler, stereo
		{ 96000, 44100, 1 }, // interpolating sampler
		{ 44100, 96000, 2 }, // interpolating sampler
		{ 48000, 45000, 2 }, // 15/16: too high a factor for the rational path, interpolating sampler
		{ 24000, 31000, 1 }, // 31/24, same
	};

	// test tones, limited to what the lower of the two rates can carry (the highest ones are close to the
	// top of the passband, where the interpolating sampler has the hardest job)
	const double freqs[] = { 1000.0, 3000.0, 5000.0, 7000.0, 10000.0, 15000.0, 20000.0, 21000.0, 21500.0 };

	// limits
	const double k_max_gain_error_db = 5e-7;	// 6e-8 relative (-144 dB), the passband ripple of the filters shows up here
	const double k_max_timing_samples = 0.001;	// output samples
	const double k_max_residual_db = -200.0;	// noise + distortion, relative to the signal

	int failures = 0;

	for (const Case& c : cases)
	{
		const int low_sr = c.in_sr < c.out_sr ? c.in_sr : c.out_sr;
		bool case_ok = true;
		double worst_gain = 0, worst_timing = 0, worst_residual = -400;
		char details[2048];
		details[0] = 0;
		size_t used = 0;

		for (double f : freqs)
		{
			if (f > 0.4985 * low_sr)
				continue;

			SineMeasurement m = measure_sine(c.in_sr, c.out_sr, c.channels, f);

			bool ok = m.ok &&
				fabs(m.gain_db) <= k_max_gain_error_db &&
				fabs(m.timing) <= k_max_timing_samples &&
				m.residual_db <= k_max_residual_db;

			if (fabs(m.gain_db) > fabs(worst_gain)) worst_gain = m.gain_db;
			if (fabs(m.timing) > fabs(worst_timing)) worst_timing = m.timing;
			if (m.residual_db > worst_residual) worst_residual = m.residual_db;

			if (!ok)
			{
				case_ok = false;
				if (used < sizeof(details) - 200)
					used += (size_t)snprintf(details + used, sizeof(details) - used,
						"    %6.0f Hz: gain %+.2e dB, timing %+.5f samples, residual %.1f dB  <-- outside limits\n",
						f, m.gain_db, m.timing, m.residual_db);
			}
		}

		fprintf(stderr, "test %6d -> %6d, %d ch: worst gain %+.2e dB, timing %+.5f smp, residual %7.1f dB  %s\n",
			c.in_sr, c.out_sr, c.channels, worst_gain, worst_timing, worst_residual, case_ok ? "ok" : "FAIL");

		if (!case_ok)
		{
			fputs(details, stderr);
			++failures;
		}
	}

	// foldback right above the output Nyquist, where the filter transition is (worst case)
	struct FoldCase { int in_sr; int out_sr; };
	const FoldCase fold_cases[] = {
		{ 48000, 44100 },
		{ 48000, 40000 }, // 5/6: would fail as a rational ratio
		{ 48000, 46000 }, // 23/24, same
		{ 96000, 48000 },
		{ 96000, 44100 },
		{ 192000, 44100 },
	};
	const double fold_offsets_hz[] = { 2.0, 5.0, 10.0, 20.0 };
	const double k_max_foldback_db = -100.0;

	for (const FoldCase& c : fold_cases)
	{
		double worst = -400;
		double worst_offset = 0;
		for (double d : fold_offsets_hz)
		{
			double db = measure_foldback_db(c.in_sr, c.out_sr, d);
			if (db > worst)
			{
				worst = db;
				worst_offset = d;
			}
		}

		bool ok = worst <= k_max_foldback_db;
		fprintf(stderr, "test %6d -> %6d: worst foldback %7.1f dB (tone %.0f Hz above Nyquist)  %s\n", c.in_sr, c.out_sr, worst, worst_offset, ok ? "ok" : "FAIL");
		if (!ok)
			++failures;
	}

	// impulse response: group delay and symmetry (linear phase)
	const double k_max_impulse_centroid_samples = 1e-6;
	const double k_max_impulse_asymmetry = 1e-9;
	struct ImpulseCase { int in_sr; int out_sr; };
	const ImpulseCase impulse_cases[] = {
		{ 44100, 48000 },
		{ 48000, 44100 },
		{ 96000, 44100 },
		{ 44100, 96000 },
		{ 48000, 32000 },
		{ 32000, 48000 },
		{ 48000, 45000 },
		{ 192000, 44100 },
		{ 96000, 48000 },
		{ 44100, 88200 },
	};

	for (const ImpulseCase& c : impulse_cases)
	{
		ImpulseMeasurement a = measure_impulse(c.in_sr, c.out_sr, true);
		ImpulseMeasurement f = measure_impulse(c.in_sr, c.out_sr, false);
		bool ok = a.ok && f.ok
			&& fabs(a.centroid_error) <= k_max_impulse_centroid_samples
			&& fabs(f.centroid_error) <= k_max_impulse_centroid_samples
			&& a.asymmetry <= k_max_impulse_asymmetry;
		fprintf(stderr, "test %6d -> %6d: impulse centroid error %+.1e / %+.1e smp (aligned / between), asymmetry %.1e  %s\n",
			c.in_sr, c.out_sr, a.centroid_error, f.centroid_error, a.asymmetry, ok ? "ok" : "FAIL");
		if (!ok)
			++failures;
	}

	fprintf(stderr, "limits: gain %.1e dB, timing %.4f samples, residual %.0f dB, foldback %.0f dB, impulse centroid %.0e samples, impulse asymmetry %.0e\n",
		k_max_gain_error_db, k_max_timing_samples, k_max_residual_db, k_max_foldback_db, k_max_impulse_centroid_samples, k_max_impulse_asymmetry);
	if (failures == 0)
		fputs("all tests passed\n", stderr);
	else
		fprintf(stderr, "%d test(s) FAILED\n", failures);
	return failures;
}
