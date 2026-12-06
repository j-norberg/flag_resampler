// Lagrange interpolation through 8 samples (7th order polynomial), for a signal that is oversampled
// 32x so that every frequency in it is far below the Nyquist frequency of the buffer. There the
// passband is flat (no gain droop to compensate) and the error is far below the double precision
// noise of everything else: worst case about -235 dB for a 20 kHz tone in a 44.1 kHz signal
// (6 points would be -180 dB there, which shows in the residual).
//
// buf[index + 0 .. 7] are the samples at positions -3 .. 4, frac (0 to 1) is the position between
// the fourth (0) and the fifth (1) of them.
enum { k_interp_points = 8, k_interp_lead = k_interp_points / 2 - 1 }; // samples in front of position 0

inline double interpolate_lagrange(const double* buf, int mask, int index, double frac)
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
	static const double w[k_interp_points] = {
		-1.0 / 5040.0, 1.0 / 720.0, -1.0 / 240.0, 1.0 / 144.0, -1.0 / 144.0, 1.0 / 240.0, -1.0 / 720.0, 1.0 / 5040.0 };

	double r = 0.0;
	for (int i = 0; i < k_interp_points; ++i)
		r += w[i] * pre[i] * suf[i + 1] * buf[(index + i) & mask];
	return r;
}

struct InterpolatedSampler : ISampleProducer
{
	ISampleProducer* _input;
	int _channel_count;
	int _out_sr;

	enum {
		k_bufs = 64, // interpolation only uses k_interp_points samples
		k_mask = k_bufs - 1,
		k_half = k_bufs >> 1
	};

	struct Buf {
		double _b[k_bufs] = { -0.99 }; // fixme should never be visited
	};

	std::vector<double> _channel_buffer;

	Buf* _bufs;

	int _read_index;
	int _read_index_frac;
	int _read_index_frac_add;
	int _read_index_frac_limit;
	double _read_index_frac_limit_recip;

	InterpolatedSampler(int sr, ISampleProducer* input)
	{
		_input = input;
		_channel_count = input->get_channel_count();
		_out_sr = sr;

		_read_index = 0;

		_read_index_frac = 0;
		_read_index_frac_add = input->get_sample_rate();
		_read_index_frac_limit = sr;
		_read_index_frac_limit_recip = 1.0 / (double)sr;

		_channel_buffer.resize((size_t)_channel_count * k_half); // one half-buffer of interleaved input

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
		if (_channel_count < 2)
		{
			// no need for de-interleave
			_input->get_next(_bufs[0]._b + ofs, k_half);
			return;
		}

		// read a block (one virtual call) and de-interleave
		_input->get_next(_channel_buffer.data(), k_half);
		const double* src = _channel_buffer.data();
		for (int i = 0; i < k_half; ++i)
			for (size_t c = 0; c < (size_t)_channel_count; ++c)
				_bufs[c]._b[ofs + i] = *src++;
	}

	int get_padding_frame_count() override
	{
		// the padding is eaten in constructor and return 0 here
		return 0;
	}

	void get_next(double* buf_interleaved, int64_t frame_count) override
	{
		int write_index = 0;
		for (int64_t frame_index = 0; frame_index < frame_count; ++frame_index)
		{
			// calculate frac (common for all channels)
			double frac = (double)_read_index_frac * _read_index_frac_limit_recip;

			// write interleaved
			for (int c = 0; c < _channel_count; ++c)
			{
				buf_interleaved[write_index] = interpolate_lagrange(_bufs[c]._b, k_mask, _read_index, frac);
				++write_index;
			}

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
