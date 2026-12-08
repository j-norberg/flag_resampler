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

// LPC (edge prediction). Signals are built so the right answer is known:
//   - the coefficients of a pure sine are exactly {2cos(w), -1}
//   - a sum of sines is predicted to within rounding by a model of high enough order
//   - noise can't be predicted, but the prediction must stay finite and bounded
//   - lpc_predict must work in both directions (negative stride) and fade out

// Gapless case: one sine, cut in two, each part converted on its own (as separate files, so through the
// file reader and its edge prediction), then joined again. The converted parts must continue the ideal
// sine across the join. Without the prediction the first/last samples of each part ring against a hard
// edge and the join glitches (and can exceed full scale). The cut is placed where the output timing
// is a whole number of samples, so "timing continues" and "timing restarts for each file" are the same.

struct JoinMeasurement
{
	double max_dev = 0;		// largest difference from the ideal sine around the join (full scale = 1)
	double max_over = 0;	// how far above +1/-1 anything gets around the join (0 if it stays inside)
	bool ok = false;
};

static bool write_f64_wav(const char* path, const std::vector<double>& mono, int sr)
{
	FILE* f = fopen(path, "wb");
	if (!f)
		return false;
	uint32_t data_bytes = (uint32_t)(mono.size() * 8), riff = 36 + data_bytes, fmt_size = 16;
	uint32_t rate = (uint32_t)sr, byte_rate = rate * 8;
	uint16_t tag = 3 /* ieee float */, ch = 1, align = 8, bits = 64;
	bool ok = fwrite("RIFF", 1, 4, f) == 4 && fwrite(&riff, 4, 1, f) == 1 && fwrite("WAVEfmt ", 1, 8, f) == 8
		&& fwrite(&fmt_size, 4, 1, f) == 1 && fwrite(&tag, 2, 1, f) == 1 && fwrite(&ch, 2, 1, f) == 1
		&& fwrite(&rate, 4, 1, f) == 1 && fwrite(&byte_rate, 4, 1, f) == 1 && fwrite(&align, 2, 1, f) == 1
		&& fwrite(&bits, 2, 1, f) == 1 && fwrite("data", 1, 4, f) == 4 && fwrite(&data_bytes, 4, 1, f) == 1
		&& fwrite(mono.data(), 8, mono.size(), f) == mono.size();
	return fclose(f) == 0 && ok;
}

// converts a mono file the way the command line does (file reader, padding thrown away)
static bool convert_file(const char* path, int out_sr, std::vector<double>& out)
{
	FileReader* reader = new FileReader(path);
	if (reader->get_error_code() != FileReader::eOk)
	{
		delete reader;
		return false;
	}
	const int in_sr = reader->get_sample_rate();
	const int64_t in_frames = reader->get_frame_count();
	std::unique_ptr<ISampleProducer> producer(streamer_factory(reader, out_sr, 100));
	if (!producer)
		return false;
	producer->skip_next(producer->get_padding_frame_count());
	const int64_t out_frames = ((int64_t)out_sr * in_frames + (in_sr / 2)) / in_sr;
	out.assign((size_t)out_frames, 0.0);
	double* plane = out.data();
	producer->get_next(&plane, out_frames);
	return true;
}

static JoinMeasurement measure_split_sine(int in_sr, int out_sr, double freq)
{
	JoinMeasurement m;

	// in_sr / gcd frames is the smallest cut that is a whole number of output samples as well
	int64_t a = in_sr, b = out_sr;
	while (b) { int64_t t = a % b; a = b; b = t; }
	const int64_t unit = in_sr / a;
	const int64_t cut_in = unit * (((int64_t)in_sr * 2 / unit) + 37);	// about 2 s, not a round number
	const int64_t total_in = (int64_t)in_sr * 4;
	const int64_t cut_out = cut_in / unit * (out_sr / a);

	const double phase = 0.9;
	auto ideal = [&](int64_t out_index) { return sin(2.0 * M_PI * freq * (double)out_index / (double)out_sr + phase); };

	std::vector<double> first((size_t)cut_in), second((size_t)(total_in - cut_in));
	for (int64_t i = 0; i < total_in; ++i)
	{
		double v = sin(2.0 * M_PI * freq * (double)i / (double)in_sr + phase);
		if (i < cut_in) first[(size_t)i] = v; else second[(size_t)(i - cut_in)] = v;
	}

	char name_a[512], name_b[512];
	const char* dir = getenv("TMP");
	if (!dir) dir = getenv("TEMP");
	if (!dir) dir = getenv("TMPDIR");
	if (!dir) dir = ".";
	snprintf(name_a, sizeof(name_a), "%s/flag_resampler_test_a_%d.wav", dir, (int)freq);
	snprintf(name_b, sizeof(name_b), "%s/flag_resampler_test_b_%d.wav", dir, (int)freq);

	std::vector<double> out_a, out_b;
	bool ok = write_f64_wav(name_a, first, in_sr) && write_f64_wav(name_b, second, in_sr)
		&& convert_file(name_a, out_sr, out_a) && convert_file(name_b, out_sr, out_b);
	remove(name_a);
	remove(name_b);
	if (!ok || (int64_t)out_a.size() != cut_out)
		return m;

	// the join, 256 output samples either side
	for (int64_t i = -256; i < 256; ++i)
	{
		double v = i < 0 ? out_a[(size_t)(cut_out + i)] : out_b[(size_t)i];
		double dev = fabs(v - ideal(cut_out + i));
		if (dev > m.max_dev) m.max_dev = dev;
		if (fabs(v) - 1.0 > m.max_over) m.max_over = fabs(v) - 1.0;
	}
	m.ok = true;
	return m;
}

// A short sine file (shorter than the prediction window, so the whole file is "edge"): the 20 output samples
// at each end must still follow the ideal sine. Returns the largest deviation, -1 if the conversion failed.
static double measure_short_sine_edges(int in_sr, int out_sr, double freq, double freq2, int frames)
{
	// freq2 > 0 adds a second tone (the two together peak at 0.98)
	const double phase = 0.3;
	const double amplitude = freq2 > 0 ? 0.5623 : 0.95, amplitude2 = freq2 > 0 ? 0.4217 : 0.0;
	auto ideal = [&](double t_in_samples, int sr) {
		return amplitude * sin(2.0 * M_PI * freq * t_in_samples / (double)sr + phase)
			+ (freq2 > 0 ? amplitude2 * sin(2.0 * M_PI * freq2 * t_in_samples / (double)sr + phase) : 0.0);
	};
	std::vector<double> in((size_t)frames);
	for (int i = 0; i < frames; ++i)
		in[(size_t)i] = ideal((double)i, in_sr);

	char name[512];
	const char* dir = getenv("TMP");
	if (!dir) dir = getenv("TEMP");
	if (!dir) dir = getenv("TMPDIR");
	if (!dir) dir = ".";
	snprintf(name, sizeof(name), "%s/flag_resampler_test_short_%d.wav", dir, frames);

	std::vector<double> out;
	bool ok = write_f64_wav(name, in, in_sr) && convert_file(name, out_sr, out);
	remove(name);
	if (!ok || out.size() < 40)
		return -1.0;

	double dev = 0;
	for (size_t j = 0; j < 20; ++j)
	{
		size_t k = out.size() - 1 - j;
		dev = fmax(dev, fabs(out[j] - ideal((double)j, out_sr)));
		dev = fmax(dev, fabs(out[k] - ideal((double)k, out_sr)));
	}
	return dev;
}

static double rms_error_db(const double* a, const double* b, int n)
{
	double e = 0, s = 0;
	for (int i = 0; i < n; ++i)
	{
		e += (a[i] - b[i]) * (a[i] - b[i]);
		s += b[i] * b[i];
	}
	return 10.0 * log10(e / s + 1e-300);
}

static int run_lpc_tests()
{
	int failures = 0;
	auto report = [&](const char* name, bool ok, const char* fmt, double v)
	{
		char buf[128];
		snprintf(buf, sizeof(buf), fmt, v);
		fprintf(stderr, "test lpc: %-44s %s  %s\n", name, buf, ok ? "ok" : "FAIL");
		if (!ok)
			++failures;
	};

	const int H = 2048, F = 2048;
	std::vector<double> sine2(H + F), chord(H + F), noise(H + F);
	uint32_t seed = 12345;
	for (int i = 0; i < H + F; ++i)
	{
		sine2[(size_t)i] = 0.5 * sin(i * 0.05) + 0.3 * sin(i * 0.131 + 1.0);
		seed = seed * 1664525u + 1013904223u;
		noise[(size_t)i] = ((seed >> 8) / (double)(1 << 24)) - 0.5;
		chord[(size_t)i] = 0.3 * sin(i * 0.03) + 0.2 * sin(i * 0.0771 + 0.5) + 0.2 * sin(i * 0.2 + 2.0)
			+ 0.1 * sin(i * 0.41 + 1.0) + 0.01 * noise[(size_t)i];
	}

	// history in the order lpc wants it: most recent first
	auto reversed_history = [&](const std::vector<double>& sig) {
		std::vector<double> h(H);
		for (int k = 0; k < H; ++k)
			h[(size_t)k] = sig[(size_t)(H - 1 - k)];
		return h;
	};

	// 1. exact coefficients of a sine
	{
		const double w = 0.3;
		std::vector<double> sig(H);
		for (int i = 0; i < H; ++i)
			sig[(size_t)i] = sin(w * i + 0.4);
		std::vector<double> h = reversed_history(sig);
		double c[8];
		int order = lpc_burg(c, 2, h.data(), 1, H);
		double err = fabs(c[0] - 2.0 * cos(w)) + fabs(c[1] + 1.0);
		// Burg on a finite window is biased by about 1/n at the window ends, so not exact
		report("burg coefficients of a sine (order 2)", order == 2 && err < 1e-3, "coefficient error %.1e", err);
	}

	// 2. unfaded extrapolation of two sines (the small bias above makes the phase drift slowly, so
	// only the first 256 samples are held to a tight limit)
	{
		std::vector<double> h = reversed_history(sine2);
		double c[16];
		int order = lpc_burg(c, 16, h.data(), 1, H);
		std::vector<double> out(F);
		lpc_extrapolate(out.data(), 1, F, c, order, h.data(), 1);
		double db = rms_error_db(out.data(), sine2.data() + H, 256);
		double db_all = rms_error_db(out.data(), sine2.data() + H, F);
		report("extrapolate two sines, first 256 samples", db < -40.0, "error %.1f dB", db);
		report("extrapolate two sines, all 2048 samples", db_all < -10.0, "error %.1f dB", db_all);
	}

	// 3. five components plus a little noise, first 256 samples, fade included
	{
		std::vector<double> h = reversed_history(chord);
		std::vector<double> out(F);
		lpc_predict(out.data(), 1, F, h.data(), 1, H);
		double db = rms_error_db(out.data(), chord.data() + H, 256);
		report("predict chord + noise, first 256 samples", db < -20.0, "error %.1f dB", db);
	}

	// 4. predicting backwards (negative strides) gives the same as predicting forward in reversed time
	{
		// the signal runs t = 0..H-1, predict t = -1, -2, ... from the start of it
		std::vector<double> fwd(H);
		for (int i = 0; i < H; ++i)
			fwd[(size_t)i] = sine2[(size_t)i];
		std::vector<double> out(F + 1, 0.0);
		// out[F - 1 - i] is time -1-i, write walking backwards from out + F - 1
		lpc_predict(out.data() + F - 1, -1, F, fwd.data(), 1, H);
		// truth: sine2 evaluated at negative time
		std::vector<double> truth(256);
		std::vector<double> got(256);
		for (int i = 0; i < 256; ++i)
		{
			double t = -1.0 - i;
			truth[(size_t)i] = 0.5 * sin(t * 0.05) + 0.3 * sin(t * 0.131 + 1.0);
			got[(size_t)i] = out[(size_t)(F - 1 - i)];
		}
		double db = rms_error_db(got.data(), truth.data(), 256);
		report("predict backwards in time (negative stride)", db < -20.0, "error %.1f dB", db);
	}

	// 5. strided (interleaved) input and output give the same numbers as contiguous
	{
		std::vector<double> h = reversed_history(chord);
		std::vector<double> ref(512);
		lpc_predict(ref.data(), 1, 512, h.data(), 1, H);
		std::vector<double> hs((size_t)H * 3, 7.0), os(512 * 3, 7.0);
		for (int k = 0; k < H; ++k)
			hs[(size_t)k * 3] = h[(size_t)k];
		lpc_predict(os.data(), 3, 512, hs.data(), 3, H);
		double worst = 0;
		for (int i = 0; i < 512; ++i)
			worst = fmax(worst, fabs(os[(size_t)i * 3] - ref[(size_t)i]));
		report("strided input/output matches contiguous", worst == 0.0, "max difference %.1e", worst);
	}

	// 6. fades out
	{
		std::vector<double> h = reversed_history(sine2);
		std::vector<double> out(F);
		lpc_predict(out.data(), 1, F, h.data(), 1, H);
		double tail = 0;
		for (int i = F - 16; i < F; ++i)
			tail = fmax(tail, fabs(out[(size_t)i]));
		report("prediction fades to silence", tail < 1e-3, "last 16 samples peak %.1e", tail);
	}

	// 7. noise: finite and bounded (the model is stable)
	{
		std::vector<double> h = reversed_history(noise);
		std::vector<double> out(F);
		double c[64];
		int order = lpc_burg(c, 64, h.data(), 1, H);
		lpc_extrapolate(out.data(), 1, F, c, order, h.data(), 1);
		double peak = 0;
		bool finite = true;
		for (double v : out)
		{
			finite = finite && std::isfinite(v);
			peak = fmax(peak, fabs(v));
		}
		report("noise: unfaded extrapolation stays bounded", finite && peak < 1.0, "peak %.3f (input peak 0.5)", peak);
	}

	// 8. silence and too little history give zeros, not NaN
	{
		std::vector<double> zeros(H, 0.0), out(64, 1.0);
		lpc_predict(out.data(), 1, 64, zeros.data(), 1, H);
		bool ok = true;
		for (double v : out)
			ok = ok && v == 0.0;
		std::vector<double> tiny = { 0.5, 0.25, -0.1 };
		std::vector<double> out2(64, 1.0);
		lpc_predict(out2.data(), 1, 64, tiny.data(), 1, 3);
		for (double v : out2)
			ok = ok && v == 0.0;
		report("silence / too short history gives zeros", ok, "%.0f", ok ? 0.0 : 1.0);
	}

	return failures;
}

static int run_tests()
{
	struct Case { int in_sr; int out_sr; int channels; };
	const Case cases[] = {
		{ 32000, 48000, 1 }, // 3/2: interpolating sampler
		{ 48000, 32000, 2 }, // 2/3: interpolating sampler
		{ 44100, 22050, 1 }, // integer down 2x
		{ 44100, 88200, 1 }, // integer up 2x
		{ 32000, 96000, 2 }, // integer up 3x
		{ 11025, 88200, 1 }, // integer up 8x (chain of two)
		{ 96000, 48000, 2 }, // integer down 2x, stereo
		{ 44100, 48000, 1 }, // no integer ratio: 2x then the interpolating sampler
		{ 48000, 44100, 2 }, // interpolating sampler, stereo
		{ 96000, 44100, 1 }, // interpolating sampler
		{ 96000, 40000, 2 }, // 12/5: band limit only (no 2x first stage), interpolating sampler
		{ 88200, 32000, 1 }, // same, 441/160
		{ 176400, 48000, 2 }, // 40/147, same
		{ 44100, 96000, 2 }, // interpolating sampler
		{ 48000, 45000, 2 }, // 15/16, interpolating sampler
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
		{ 48000, 40000 }, // 5/6: failed (-91 dB) as an exact up/down ratio
		{ 48000, 46000 }, // 23/24, same
		{ 96000, 48000 },
		{ 96000, 44100 },
		{ 192000, 44100 },
		{ 96000, 40000 },
		{ 176400, 48000 },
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
		{ 96000, 40000 },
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

	// a sine cut in two, both parts converted separately (through the file reader), joined again
	const double k_max_join_deviation = 1e-4;	// -80 dB; without edge prediction this is 1e-2 or worse (and clips)
	struct JoinCase { int in_sr; int out_sr; double freq; };
	const JoinCase join_cases[] = {
		{ 44100, 48000, 1000.0 },
		{ 44100, 48000, 5000.0 },
		{ 44100, 48000, 10000.0 },
		{ 44100, 48000, 15000.0 },
		{ 44100, 48000, 20000.0 },
		{ 48000, 44100, 1000.0 },
		{ 48000, 44100, 15000.0 },
		{ 96000, 44100, 1000.0 },
		{ 96000, 44100, 15000.0 },
		{ 44100, 96000, 1000.0 },
		{ 44100, 96000, 15000.0 },
		{ 32000, 48000, 1000.0 },
		{ 32000, 48000, 15000.0 },
		{ 48000, 32000, 1000.0 },
		{ 48000, 32000, 15000.0 },
	};
	for (const JoinCase& c : join_cases)
	{
		JoinMeasurement m = measure_split_sine(c.in_sr, c.out_sr, c.freq);
		bool ok = m.ok && m.max_dev <= k_max_join_deviation && m.max_over <= 1e-6;
		fprintf(stderr, "test %6d -> %6d: sine cut in two and joined, %5.0f Hz: deviation %.1e, over full scale %.1e  %s\n",
			c.in_sr, c.out_sr, c.freq, m.max_dev, m.max_over, ok ? "ok" : "FAIL");
		if (!ok)
			++failures;
	}

	// files shorter than the prediction window (2048 frames): the end of the file must be predicted too
	const int short_lengths[] = { 100, 561, 1000, 2047, 2048 };
	for (int frames : short_lengths)
	{
		double dev = measure_short_sine_edges(44100, 48000, 600.0, 0.0, frames);
		bool ok = dev >= 0 && dev <= k_max_join_deviation;
		fprintf(stderr, "test  44100 ->  48000: %4d frame sine file, first/last 20 samples: deviation %.1e  %s\n", frames, dev, ok ? "ok" : "FAIL");
		if (!ok)
			++failures;
	}

	// the two-tone file that exposed the short-file bug in a benchmark (239 Hz + 1000 Hz, 1503 frames)
	{
		double dev = measure_short_sine_edges(44100, 48000, 239.0, 1000.0, 1503);
		bool ok = dev >= 0 && dev <= k_max_join_deviation;
		fprintf(stderr, "test  44100 ->  48000: 1503 frame two-tone file, first/last 20 samples: deviation %.1e  %s\n", dev, ok ? "ok" : "FAIL");
		if (!ok)
			++failures;
	}

	failures += run_lpc_tests();

	fprintf(stderr, "limits: gain %.1e dB, timing %.4f samples, residual %.0f dB, foldback %.0f dB, impulse centroid %.0e samples, impulse asymmetry %.0e\n",
		k_max_gain_error_db, k_max_timing_samples, k_max_residual_db, k_max_foldback_db, k_max_impulse_centroid_samples, k_max_impulse_asymmetry);
	if (failures == 0)
		fputs("all tests passed\n", stderr);
	else
		fprintf(stderr, "%d test(s) FAILED\n", failures);
	return failures;
}
