# flag_resampler
High quality sample rate converter (src) a.k.a resampler. Loads wav and flac and produces wav.

* Overlap-Save Convolution
* Self-Convolved Kernel
* Large Filter-Kernel (depending on source and target rate)
* Support very long files (much larger than your RAM could hold)
* Internal resolution of 64-bit (required for convolution of very long filters)
* Support reading and writing 64-bit audio (needed for testing, less for practical use)
* Attempts to predict the signal before and after the input file to gracefully handle a "gapless playback" issue where a continous audio-stream (an entire album) is cut up and resampled as individual tracks. (IMHO an engineer should resample the complete-stream before cutting up the individual tracks).

### Algorithm / Approach ###

* Integer upsampling is done with zero-padding and convolution with a filter kernel that creates a nice interpolator.  
* Integer downsampling is done with convolution with a filter kernel that band-limits the signal followed by a trivial decimator (just skip N samples for every sample output).  
* Rational ratios up to a numerator of 31 are handled with a first convolution-step that upsample (by the numerator) and bandlimit and then a trivial decimation step (the divisor)
* More uneven ratios (such as 147/320, needed for 96k -> 44k1) are done by first an upsample-and-bandlimit-step to get to 32x and then an interpolating sampler is used based on "Polynomial Interpolators for
High-Quality Resampling of
Oversampled Audio" by Olli Niemitalo (2001)


### Quality ###

Quality measurements by "Hydrogen Audio" here:
https://src.hydrogenaudio.org/compareresults?id1=7ad149e6-7495-493b-a9c0-f9b17d8d8a34


### How do I get set up? ###

(For Windows, install Msys2)

```bash
git clone https://github.com/j-norberg/flag_resampler.git
cd flag_resampler
make
```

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

* `-f`, `--format <fmt>`: output sample format (default: f32). Write exactly one value, no brackets.
  * `16`: 16-bit int, TPDF dithered (useful for CD)
  * `24`: 24-bit int, TPDF dithered (useful for DVD/Blu-ray)
  * `f32`: 32-bit IEEE float, no dither (default)
  * `f64`: 64-bit IEEE float, no dither (best quality)
* `-q`, `--quality <1-100>`: filter length as a percent of maximum (default: 100). Lower is faster, with a wider transition band. Has no effect on output size.
* `--overwrite`: replace the output file if it already exists (otherwise the program refuses).
* `-h`, `--help`: print the usage text to stdout and exit 0.
* `-v`, `--version`: print `flag_resampler 0.89` to stdout and exit 0.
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

#### Examples ####

```bash
# CD master from a 96 kHz FLAC
flag_resampler -i master.flac -o cd.wav -r 44100 -f 16

# Game audio to 48 kHz float
flag_resampler -i sfx_44k.wav -o sfx_48k.wav -r 48000

# Fast preview at low quality
flag_resampler -i in.wav -o preview.wav -r 22050 -q 30
```


### Depencencies ###

All included in src/dep

* pffft-double Copyright (c) 2013  Julien Pommier
* dr_wav by David Reid (Public Domain)
* dr_flac by David Reid (Public Domain)
