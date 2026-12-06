#pragma warning( disable : 4514 ) // unref. inline
#pragma warning( disable : 4710 ) // not inlined
#pragma warning( disable : 4711 ) // inline expansion
#pragma warning( disable : 4820 ) // padding
#pragma warning( disable : 5045 ) // spectre

#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

#define _USE_MATH_DEFINES 
#include <math.h>

#ifdef _WIN32
#include <io.h>
#define IS_TERMINAL(f) (_isatty(_fileno(f)) != 0)
#else
#include <unistd.h>
#define IS_TERMINAL(f) (isatty(fileno(f)) != 0)
#endif

#include "streamer.h"

#include "memory_reader.h"

#include "file_reader.h"
#include "writer.h"

#include "options.inl"
#include "timer.inl"

enum ExitCode {
	ExitSuccess   = 0, // success
	ExitBadArgs   = 1, // bad arguments(message names the offending flag)
	ExitBadInput  = 2, // cannot read input / unsupported input format
	ExitBadOutput = 3, //  cannot write output(exists without --overwrite, permission, disk full)
	ExitError     = 4  // internal error
};

// some constants
const int k_min_sample_rate = 8000;
const int k_max_sample_rate = 768000;

#define FLAG_VERSION "0.89"
const char* VERSION_STRING = "flag_resampler " FLAG_VERSION;

const char* USAGE_STRING =
R"(
FLAG Sample Rate Converter (flagaudio.com)

Converts the sample rate of one audio file. Reads WAV or FLAC, writes WAV.
Channel count is preserved. Metadata chunks are dropped.

USAGE
  flag_resampler -i <input> -o <output> -r <rate> [-f <format>] [-q <percent>] [--overwrite]
  flag_resampler --help | --version | --test

REQUIRED
  -i, --input <path>        WAV (PCM 8/16/24/32-bit, float 32/64) or FLAC (any bit depth).
                            Reading from stdin is not supported.
  -o, --output <path>       Output WAV path. Fails if the file exists unless --overwrite is given.
  -r, --sample_rate <hz>    Target rate, integer 8000–768000. Any value works; it isn't limited
                            to the common ones (44100, 48000, 88200, 96000, 176400, 192000).
                            If it equals the input rate, the audio is copied with only format
                            conversion.

OPTIONAL
  -f, --format <fmt>        Output sample format (default: f32), independent of the input's bit depth.
                            Processing is 64-bit float; only 16 and 24 add dither on the final write.
                            Write exactly one value, no brackets.
                              16   16-bit int, TPDF dithered
                              24   24-bit int, TPDF dithered
                              f32  32-bit IEEE float, no dither
                              f64  64-bit IEEE float, no dither
  -q, --quality <1-100>     Filter length as a percent of maximum (default: 100).
                            Lower is faster, with a wider transition band. Has no effect on
                            output size.
  -h, --help                Print this text to stdout and exit 0.
  -v, --version             Print "flag_resampler )" FLAG_VERSION R"(" to stdout and exit 0.
  -t, --test                Run the built-in self tests (resamples sines in memory and checks
                            the error against the ideal result). Progress goes to stderr;
                            exits 0 if all pass, 4 if any fail. No other flags are needed.

OUTPUT
  Progress and diagnostics go to stderr.
  stdout gets a single line of json:
    {"input_rate":44100,"output_rate":48000,"channels":2,"frames_in":1323000,"frames_out":1440000,"format":"f32"}

  Clipping: integer formats clamp samples beyond full scale (above 0 dBFS in either polarity); float formats never clamp.

EXIT CODES
  0  success
  1  bad arguments (message names the offending flag)
  2  cannot read input / unsupported input format
  3  cannot write output (exists without --overwrite, permission, disk full)
  4  internal error

EXAMPLES
  # CD master from a 96 kHz FLAC
  flag_resampler -i master.flac -o cd.wav -r 44100 -f 16

  # Game audio to 48 kHz float
  flag_resampler -i sfx_44k.wav -o sfx_48k.wav -r 48000

  # Fast preview at low quality
  flag_resampler -i in.wav -o preview.wav -r 22050 -q 30
)";

// only draws when stderr is a terminal, and only when the percentage changed
void put_progress(int pct)
{
	static const bool is_terminal = IS_TERMINAL(stderr);
	static int last_pct = -1;

	if (!is_terminal || pct == last_pct)
		return;

	last_pct = pct;

	for (int i = 0; i < pct; ++i)
		putc('>', stderr);
	for (int i = pct; i < 100; ++i)
		putc('.', stderr);
	putc('\r', stderr);
	fflush(stderr);
}

const char* OutFormatToString(Writer::OutFormat format)
{
	switch (format)
	{
		case Writer::eFmtDouble: return "f64";
		case Writer::eFmtFloat: return "f32";
		case Writer::eFmtInt24Dithered: return "24";
		case Writer::eFmtInt16Dithered: return "16";
	}
	return "unknown";
}

// takes ownership of reader (it is deleted on all paths)
ExitCode perform_conversion(const std::string& out_file, int out_sr, int quality, Writer::OutFormat format, ISampleProducer* reader, int64_t in_frame_count, bool is_flac)
{
	std::unique_ptr<ISampleProducer> owned_reader(reader);

	// time the whole thing, setup and all
	Timer t1;
	t1.reset();

	int in_channel_count = reader->get_channel_count();
	int in_sample_rate = reader->get_sample_rate();

	// calculate out-file samples, round to closest
	int64_t out_frame_count = (out_sr * in_frame_count + (in_sample_rate / 2)) / in_sample_rate;

	// the streamer owns its input (the reader), so release ownership once it is created
	std::unique_ptr<ISampleProducer> streamer;

	// check special case
	if (in_sample_rate == out_sr)
	{
		fputs("note: sample-rates same, will still output file\n", stderr);
		streamer = std::move(owned_reader);
	}
	else
	{
		streamer.reset(streamer_factory(owned_reader.release(), out_sr, quality));
	}

	if (!streamer)
	{
		fputs("error: can not create converter?\n", stderr);
		return ExitError;
	}

	Writer writer(out_file.c_str(), out_frame_count, streamer.get(), format);

	if (writer.get_error_code() == Writer::eNoFile)
	{
		fprintf(stderr, "error: can not create output file %s\n", out_file.c_str());
		return ExitBadOutput;
	}

	while (writer.update())
		put_progress(writer.get_progress_percent());

	if (writer.get_error_code() == Writer::eWriteError)
	{
		fprintf(stderr, "\nerror: failed writing output file %s (disk full?)\n", out_file.c_str());
		return ExitBadOutput;
	}

	float elapsed1 = (float)t1.elapsed_ms();

	put_progress(100);

	if (elapsed1 > 1000.0f)
		fprintf(stderr, "\nConversion Done in %f s \n", elapsed1 / 1000.0f);
	else
		fprintf(stderr, "\nConversion Done in %f ms \n", elapsed1);

	streamer.reset(); // deletes their input

	printf(R"({"input_rate":%d,"output_rate":%d,"channels":%d,"frames_in":%lld,"frames_out":%lld,"format":"%s"})" "\n",
		in_sample_rate,
		out_sr,
		in_channel_count,
		in_frame_count,
		out_frame_count,
		OutFormatToString(format)
	);

	return ExitSuccess;
}

std::vector<double> generate_sine_sweep(
	double start_freq = 20.0,
	double end_freq = 48000.0,
	double duration = 10.0,
	double sample_rate = 96000.0)
{
	const size_t numSamples = static_cast<size_t>(duration * sample_rate);
	std::vector<double> sweep(numSamples);

	// Rate of frequency increase per second
	const double chirp_rate = (end_freq - start_freq) / duration;

	for (size_t i = 0; i < numSamples; ++i)
	{
		const double t = static_cast<double>(i) / sample_rate;
		const double phase = 2.0 * M_PI * (start_freq * t + 0.5 * chirp_rate * t * t);
		sweep[i] = std::cos(phase);
	}

	return sweep;
}

#include "tests.inl"

// fixme maybe other tools, like generate sweeps?
int main(int argc, const char** argv)
{
	Options s = get_options(argc, argv);

	if (s.bad_args)
	{
		// the message was already printed to stderr
		fputs("try --help for usage\n", stderr);
		return ExitBadArgs;
	}

	if (s.test)
	{
		return run_tests() == 0 ? ExitSuccess : ExitError;
	}

	if (s.show_version)
	{
		puts(VERSION_STRING);
		return ExitSuccess;
	}

	if (s.show_usage)
	{
		puts(VERSION_STRING);
		puts(USAGE_STRING);
		return ExitSuccess;
	}

	if (s.out_sr == 0)
	{
		fputs("error: missing target sample rate (-r)\n", stderr);
		return ExitBadArgs;
	}

	if (s.out_sr < k_min_sample_rate || s.out_sr > k_max_sample_rate)
	{
		fprintf(stderr, "error: sample rate must be %d - %d\n", k_min_sample_rate, k_max_sample_rate);
		return ExitBadArgs;
	}

	if (s.quality < 1 || s.quality > 100)
	{
		fputs("error: quality must be 1 - 100\n", stderr);
		return ExitBadArgs;
	}

	if (s.in_file.empty())
	{
		fputs("error: missing input file (-i)\n", stderr);
		return ExitBadArgs;
	}

	if (s.out_file.empty())
	{
		fputs("error: missing output file (-o)\n", stderr);
		return ExitBadArgs;
	}

	if (s.in_file == "-")
	{
		fputs("error: reading from stdin is not supported\n", stderr);
		return ExitBadInput;
	}

	if (!s.overwrite)
	{
		FILE* existing = fopen(s.out_file.c_str(), "rb");
		if (existing != nullptr)
		{
			fclose(existing);
			fprintf(stderr, "error: %s exists, use --overwrite to replace it\n", s.out_file.c_str());
			return ExitBadOutput;
		}
	}

	// check input file
	std::unique_ptr<FileReader> reader(new FileReader(s.in_file.c_str()));
	if (reader->get_error_code() != FileReader::eOk)
	{
		fprintf(stderr, "can not open file %s\n", s.in_file.c_str());
		return ExitBadInput;
	}

	// read these before handing over ownership
	int64_t frame_count = reader->get_frame_count();
	bool is_flac = reader->is_flac();
	return perform_conversion(s.out_file, s.out_sr, s.quality, s.format, reader.release(), frame_count, is_flac);
}
