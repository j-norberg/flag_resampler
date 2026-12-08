# flag_resampler
High quality sample rate converter (src) a.k.a resampler. Loads wav and flac and produces wav.

It is an offline command-line tool: one input file in, one output file out, at the sample rate you ask for
(for example `flag_resampler -i in.flac -o out.wav -r 44100`). It is not a library, and it does not read or
write audio on stdin/stdout. Build and verify it with the steps under "How do I get set up?", and see
"Notes for scripts and agents" for how to call it from a program.

* Overlap-Save Convolution
* Self-Convolved Kernel
* Large Filter-Kernel (depending on source and target rate)
* Support very long files (much larger than your RAM could hold)
* Internal resolution of 64-bit (required for convolution of very long filters)
* Support reading and writing 64-bit audio (needed for testing, less for practical use)
* Attempts to predict the signal before and after the input file (Linear Predictive Coding: a 64th-order model fitted with Burg's method to the last 2048 samples at each end, extrapolated 2048 samples and faded out) to gracefully handle a "gapless playback" issue where a continous audio-stream (an entire album) is cut up and resampled as individual tracks. (IMHO an engineer should resample the complete-stream before cutting up the individual tracks).

### Algorithm / Approach ###

* Integer upsampling by U is a polyphase overlap-save convolution: the filter kernel is split into U phases, the
  input block is transformed once (FFT), each phase is multiplied with its own kernel spectrum and transformed
  back, and the phases are interleaved. This is the same as zero-stuffing and filtering with the whole kernel,
  but the transforms are U times shorter and the zeros are never convolved. Factors of 4 and above are usually split over two such
  stages (for example 2x then 16x for 32x) to keep the filters reasonable.
* Integer downsampling is done with convolution with a filter kernel that band-limits the signal followed by a trivial decimator (just skip N samples for every sample output).
* Integer upsampling (any factor up to 32) and integer downsampling need no interpolation and are done exactly as above. Every other ratio, such as 2/3, 6/5, 15/16 or 147/320 (96k -> 44k1), is done by a sharp first stage (which also sets the cutoff) followed by an interpolating sampler. The first stage upsamples 2x as well, unless the signal is downsampled by about 2 or more (like 147/320): then its cutoff is already below a quarter of the input rate, which is all the interpolator needs, and it is only a band limit (no upsampling), which is faster and keeps the foldback below -260 dB instead of -120 dB. That band limit uses a Kaiser window with a higher beta (26) than the 2x stage and a margin of 0.04 % of the input rate below the output Nyquist frequency: the stopband just above Nyquist is deeper, so a sweep passing Nyquist leaves less behind (it scores as well in the benchmark's sweep spectrogram as the 2x stage did). Doing those ratios exactly would run the filters at the upsampled rate, which is slower, and the factors without a 2x first stage (5, 7, 11, 23...) have too little foldback rejection (-80 to -91 dB).
* The interpolating sampler is a 96-point (95th order) Lagrange polynomial through the 2x signal. It is flat in the passband (no gain droop to compensate) and, even for content right at the top of the passband (0.4996 of the input rate), the interpolation error is about -310 dB, the noise floor of double precision. (With 72 points it was about -235 dB, which showed up as narrow spikes of -244 to -271 dB in the leakage beyond 22.05 kHz of 44.1k -> 48k, at 66, 110, 154, 198 and 242 kHz...) The weights only depend on the fractional position, which repeats (160 positions for 44.1k -> 48k), so they are tabulated, and the dot product uses AVX2/FMA when the build has it (`-march=native`, the default). A long interpolator costs much less than oversampling further.
* The filter kernels are windowed sincs, self-convolved. From quality 90 up the window is a Kaiser window (beta 14 for the sharp first stage, 20 for the wide second stage of a pair), which keeps the passband flat to about 4e-8 dB; below 90 the filters are very short and a Blackman-Nuttall window is used. Every polyphase phase is normalized to the same gain, with the sums and the scaling in double-double arithmetic (plain IEEE doubles and `std::fma`, so the kernels are bit-identical with every compiler): a gain mismatch between the phases would show up as a mirrored image of the passband (-285 dB with plain `double` sums, -310 dB now).
* When downsampling, the filter cutoff is placed below the output Nyquist frequency by a margin proportional to the input rate (never less than 0.08 % of the output Nyquist frequency), because the filter transition band is wider (in Hz) at higher rates. This keeps foldback (aliasing) from the region just above the output Nyquist below -100 dB.


### Quality ###

Quality measurements by "Hydrogen Audio" here (of an earlier version of the converter):
https://src.hydrogenaudio.org/compareresults?id1=e7edd41d-14ee-41f5-ac11-3a7d9fdcdf9d&id2=0

`flag_resampler --test` checks the following at the default quality (`-q 100`) by resampling sines in memory
(sines of 1, 3, 5, 7, 10, 15, 20, 21 and 21.5 kHz, those below 0.4985 x the lower rate, over 13 rate pairs including 44.1k<->48k, 96k->44.1k and 15/16 and 31/24 ratios; the foldback check also runs on 48k->44.1k, 48k->40k, 48k->46k, 96k->48k, 96k->44.1k and 192k->44.1k):

| Check | Limit |
|-------|-------|
| gain error | within 5e-7 dB (6e-8 relative; measured worst case is about 2.5e-7 dB, for a 21.5 kHz tone at 96k -> 44.1k where the filter edge is close; elsewhere below 1e-7 dB) |
| timing offset (delay) | within 0.001 samples |
| residual (noise, distortion, aliasing, relative to the signal) | below -200 dB |
| foldback of a tone 2 to 20 Hz above the output Nyquist frequency | below -100 dB |
| impulse response (a single sample, 10 rate pairs, impulse on and between output samples): group delay | energy centre within 1e-6 samples of the ideal position (measured about 2e-9) |
| impulse response: symmetry (linear phase) | mirrored samples within 1e-9 of the peak (measured about 1e-12) |
| gapless join: a full-scale sine cut in two, each part written to a wav file and converted on its own, then joined (15 cases, 1 to 20 kHz, 44.1k/48k/96k/32k) | within 1e-4 (-80 dB) of the ideal sine for 256 samples either side of the join, never above full scale (measured 5e-6 at worst, about 1e-8 for most; without edge prediction the deviation is 1e-2 or worse and it clips) |
| gapless join, short files: sine files of 100, 561, 1000, 2047 and 2048 frames (shorter than the 2048 frame prediction window) | the first and last 20 output samples within 1e-4 of the ideal sine (measured 2e-7 at worst) |

The edge prediction (LPC) has its own checks as well: Burg coefficients of a sine, extrapolation of sines, prediction in both directions, strided access, fade-out, stability on noise, and silence / short history.

Lower `-q` values use shorter filters. They are faster, but those limits are not guaranteed (the transition band
is wider, so gain near Nyquist and foldback are worse).


### How do I get set up? ###

You need git, `make` and a C++17 compiler (`g++`) plus a C compiler (`gcc`, for the FFT library). There are no other dependencies, everything else is in src/dep.

* Linux: install `build-essential` (or your distribution's equivalent).
* Windows: install MSYS2 (https://www.msys2.org), then in an MSYS2 MinGW shell: `pacman -S git make mingw-w64-x86_64-gcc`. Some setups name the make program `mingw32-make` or `gmake`; use that name instead of `make` below.

```bash
git clone https://github.com/j-norberg/flag_resampler.git
cd flag_resampler
make
./flag_resampler --test
```

* The program is written to the repository root: `flag_resampler` (`flag_resampler.exe` on Windows). Intermediate `.o`/`.d` files go there too, `make clean` removes them all.
* Compiler warnings while building are expected (about 30, from the FFT library and unknown `#pragma warning` lines); the build succeeded if the program was produced. It takes a few seconds.
* `--test` should end with `all tests passed` and exit code 0 (it takes a few seconds). Exit code 4 means a check failed.
* The default build uses `-march=native`, so the binary may not run on a different (older) CPU. For a portable build run `make clean` first, then `make MARCH=` (or for example `make MARCH=-march=x86-64-v2`); changing MARCH does not by itself trigger a rebuild.
* On Windows, `vsProj/vsProj.sln` is a Visual Studio alternative to make (tested with Visual Studio 2022, Release x64: `MSBuild vsProj.sln -p:Configuration=Release -p:Platform=x64`; the program ends up in `vsProj/x64/Release`). New source files have to be added to it by hand.


### Easiest way to use ###

In windows, drag and drop wav or flac files onto the bat-files named "Convert-To-44100.bat" and similar


### Command-line Options ###

Converts the sample rate of one audio file. Reads WAV or FLAC, writes WAV.
Channel count is preserved. Metadata chunks are dropped.

```
flag_resampler -i <input> -o <output> -r <rate> [-f <format>] [-q <percent>] [--overwrite]
flag_resampler --help | --version | --test
```

(`flag_resampler --help` prints this information too.)

#### Required ####

* `-i`, `--input <path>`: WAV (PCM 8/16/24/32-bit, float 32/64) or FLAC (any bit depth). Reading from stdin is not supported.
* `-o`, `--output <path>`: output WAV path. Fails if the file exists unless `--overwrite` is given.
* `-r`, `--sample_rate <hz>`: target rate, integer 8000-768000. Any value works; it isn't limited to the common ones (44100, 48000, 88200, 96000, 176400, 192000). If it equals the input rate, the audio is copied with only format conversion.

#### Optional ####

* `-f`, `--format <fmt>`: output sample format (default: f32), independent of the input's bit depth. All processing is done in 64-bit floating point, and only the final write to `16` or `24` adds dither. Write exactly one value, no brackets.
  * `16`: 16-bit int, TPDF dithered (useful for CD)
  * `24`: 24-bit int, TPDF dithered (useful for DVD/Blu-ray)
  * `f32`: 32-bit IEEE float, no dither (default)
  * `f64`: 64-bit IEEE float, no dither (best quality)
* `-q`, `--quality <1-100>`: filter length as a percent of maximum (default: 100). Lower is faster, with a wider transition band. Has no effect on output size.
* `--overwrite`: replace the output file if it already exists (otherwise the program refuses).
* `-h`, `--help`: print the usage text to stdout and exit 0.
* `-v`, `--version`: print `flag_resampler 0.99` to stdout and exit 0.
* `-t`, `--test`: run the built-in self tests (resamples sines in memory and checks the error against the ideal result). Progress goes to stderr; exits 0 if all pass, 4 if any fail. No other flags are needed.

#### Output ####

Progress and diagnostics go to stderr. stdout gets a single line of json:

```
{"input_rate":44100,"output_rate":48000,"channels":2,"frames_in":1323000,"frames_out":1440000,"format":"f32"}
```

Clipping: integer formats clamp samples beyond full scale (above 0 dBFS in either polarity); float formats never clamp.

#### Exit codes ####

| Code | Meaning |
|------|---------|
| 0 | success |
| 1 | bad arguments (message names the offending flag) |
| 2 | cannot read input / unsupported input format |
| 3 | cannot write output (exists without `--overwrite`, permission, disk full) |
| 4 | internal error |

#### Notes for scripts and agents ####

* Success is exit code 0. Read the one line of json on stdout for the details (rates, channel count, frame counts, format). A successful run still prints about ten lines on stderr (filter sizes, timing, and a progress bar only when stderr is a terminal); that is diagnostics and can be ignored unless the exit code is not 0, then it holds the error message.
* The output file is written during the run. Do not rely on it unless the exit code is 0 (after a failure it may be missing or incomplete).
* Run time grows with the file length and with how large the filters are. As a rough guide a 2 minute stereo 44.1k -> 48k file takes about 0.6 seconds on a desktop CPU, roughly 0.3 seconds per minute of audio, and rate ratios that need long filters (large integer upsampling) take longer. For a quick result use a lower `-q`.
* Memory use does not depend on the file length (files are streamed).
* Exit 0 means the conversion ran to the end; it does not prove the input file was complete (a truncated wav is converted using the length from its header).
* Use `--overwrite` when re-running a script, otherwise the second run fails with exit code 3.

#### Examples ####

```bash
# CD master from a 96 kHz FLAC
flag_resampler -i master.flac -o cd.wav -r 44100 -f 16

# Game audio to 48 kHz float
flag_resampler -i sfx_44k.wav -o sfx_48k.wav -r 48000

# Fast preview at low quality
flag_resampler -i in.wav -o preview.wav -r 22050 -q 30
```


### Dependencies ###

All included in src/dep

* pffft-double Copyright (c) 2013  Julien Pommier
* dr_wav by David Reid (Public Domain)
* dr_flac by David Reid (Public Domain)
