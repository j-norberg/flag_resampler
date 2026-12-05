// Self tests, run with --test. Included by main.cpp.
// Resamples sines in memory and compares against the ideal sine at the target rate.

struct TestResult
{
	double error_db; // rms error (relative to full scale rms) over the checked region
};

static std::vector<double> make_sine_interleaved(double freq, int sr, int64_t frames, int channels)
{
	std::vector<double> v((size_t)(frames * channels));
	for (int64_t i = 0; i < frames; ++i)
	{
		for (int c = 0; c < channels; ++c)
		{
			// different phase per channel so channel mixups are detected
			double ph = 2.0 * M_PI * freq * (double)i / (double)sr + 0.7 * c;
			v[(size_t)(i * channels + c)] = 0.5 * sin(ph);
		}
	}
	return v;
}

// returns false if the converter could not be created
static bool run_sine_test(int in_sr, int out_sr, int channels, double freq, double& error_db, int64_t& out_frames_produced)
{
	const int64_t in_frames = (int64_t)in_sr * 2; // 2 seconds
	std::vector<double> in = make_sine_interleaved(freq, in_sr, in_frames, channels);

	MemoryReader* reader = new MemoryReader(in, in_sr, channels);
	std::unique_ptr<ISampleProducer> producer(streamer_factory(reader, out_sr, 100));
	if (!producer)
		return false;

	// same as the Writer: throw away the remaining padding
	producer->skip_next(producer->get_padding_frame_count());

	const int64_t out_frames = (out_sr * in_frames + (in_sr / 2)) / in_sr;
	std::vector<double> out((size_t)(out_frames * channels));
	producer->get_next(out.data(), out_frames);
	out_frames_produced = out_frames;

	// ideal output, compare the middle (filter edges and the predicted tail are excluded)
	std::vector<double> ideal = make_sine_interleaved(freq, out_sr, out_frames, channels);
	const int64_t margin = out_sr / 4;
	double sum_err = 0;
	double sum_ref = 0;
	for (int64_t i = margin; i < out_frames - margin; ++i)
	{
		for (int c = 0; c < channels; ++c)
		{
			size_t k = (size_t)(i * channels + c);
			double e = out[k] - ideal[k];
			sum_err += e * e;
			sum_ref += ideal[k] * ideal[k];
		}
	}

	error_db = 10.0 * log10((sum_err + 1e-30) / (sum_ref + 1e-30));
	return true;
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
		{ 44100, 48000, 1 }, // not rational enough: 32x then the interpolating sampler
		{ 48000, 44100, 2 }, // interpolating sampler, stereo
		{ 96000, 44100, 1 }, // interpolating sampler
		{ 44100, 96000, 2 }, // interpolating sampler
	};

	const double threshold_db = -90.0;
	int failures = 0;

	for (const Case& c : cases)
	{
		double err_db = 0;
		int64_t frames = 0;
		bool ok = run_sine_test(c.in_sr, c.out_sr, c.channels, 1000.0, err_db, frames);
		ok = ok && err_db < threshold_db;

		fprintf(stderr, "test %6d -> %6d, %d ch: error %7.1f dB (limit %.0f) %s\n",
			c.in_sr, c.out_sr, c.channels, err_db, threshold_db, ok ? "ok" : "FAIL");

		if (!ok)
			++failures;
	}

	fprintf(stderr, failures == 0 ? "all tests passed\n" : "%d test(s) FAILED\n", failures);
	return failures;
}
