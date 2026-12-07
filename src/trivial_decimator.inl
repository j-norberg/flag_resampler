
// very simple
struct TrivialDecimator : ISampleProducer
{
	ISampleProducer* _input;
	int _channel_count;
	int _out_sr;

	int _skipFrames;
	std::vector<double*> _planes_tmp;

	TrivialDecimator(int multiplier, ISampleProducer* input)
	{
		_input = input;
		_channel_count = input->get_channel_count();
		_out_sr = input->get_sample_rate() / multiplier;

		_skipFrames = multiplier - 1;
		_planes_tmp.resize((size_t)_channel_count);

		// throw away all padding
		input->skip_next(input->get_padding_frame_count());
	}

	~TrivialDecimator()
	{
		delete _input;
	}

	int get_sample_rate() override { return _out_sr; };
	int get_channel_count() override { return _channel_count; }

	virtual int get_padding_frame_count() override
	{
		// padding skipped in contructor
		return 0;
	}

	void get_next(double* const* planes, int64_t frame_count) override
	{
		if (_skipFrames == 0)
		{
			// pass-through (common for integer-upscaling)
			_input->get_next(planes, frame_count);
			return;
		}

		for (int64_t i = 0; i < frame_count; ++i)
		{
			// read one frame
			for (int c = 0; c < _channel_count; ++c)
				_planes_tmp[(size_t)c] = planes[c] + i;
			_input->get_next(_planes_tmp.data(), 1);

			_input->skip_next(_skipFrames);
		}
	}

	void skip_next(int64_t frame_count) override
	{
		int64_t skip_frames = frame_count * (_skipFrames + 1);
		_input->skip_next(skip_frames);
	}

};

