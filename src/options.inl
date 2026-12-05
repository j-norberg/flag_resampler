struct Options
{
	bool show_version = false;
	bool show_usage = false;
	bool test = false;
	bool overwrite = false;
	bool bad_args = false; // a flag was invalid, message already printed to stderr

	std::string in_file;
	std::string out_file;
	int quality = 100;
	Writer::OutFormat format = Writer::eFmtFloat;

	int out_sr = 0; // required (-r)
};

// returns nullptr (after printing error_msg to stderr) if the flag has no value
const static char* next_arg(int argc, const char** argv, int& index, const char* error_msg)
{
	if (index < (argc - 1))
	{
		++index;
		return argv[index];
	}

	fputs(error_msg, stderr);
	return nullptr;
}

// strict parse of a whole string as a positive int, returns 0 on any problem
static int parse_positive_int(const char* str)
{
	if (str == nullptr || *str == '\0')
		return 0;

	char* end = nullptr;
	long v = strtol(str, &end, 10);
	if (*end != '\0' || v < 1 || v > 0x7fffffff)
		return 0;

	return (int)v;
}

bool handle_flag(Options& o, int argc, const char** argv, int& index)
{
	std::string arg(argv[index]);

	if (arg == "-t" || arg == "--test")
	{
		o.test = true;
		return true;
	}

	if (arg == "-v" || arg == "--version")
	{
		o.show_version = true;
		return true;
	}

	if (arg == "-h" || arg == "--help")
	{
		o.show_usage = true;
		return true;
	}

	if (arg == "--overwrite")
	{
		o.overwrite = true;
		return true;
	}

	if (arg == "-i" || arg == "--input")
	{
		const char* str = next_arg(argc, argv, index, "error: -i should be followed by filename\n");
		if (str == nullptr)
			return false;
		o.in_file = str;
		return !o.in_file.empty();
	}

	if (arg == "-o" || arg == "--output")
	{
		const char* str = next_arg(argc, argv, index, "error: -o should be followed by filename\n");
		if (str == nullptr)
			return false;
		o.out_file = str;
		return !o.out_file.empty();
	}

	if (arg == "-r" || arg == "--sample_rate")
	{
		const char* str = next_arg(argc, argv, index, "error: -r should be followed by sample rate\n");
		if (str == nullptr)
			return false;
		o.out_sr = parse_positive_int(str);
		if (o.out_sr < 1)
		{
			fprintf(stderr, "error: bad sample rate '%s'\n", str);
			return false;
		}
		return true;
	}

	if (arg == "-q" || arg == "--quality")
	{
		const char* str = next_arg(argc, argv, index, "error: -q should be followed by quality percentage\n");
		if (str == nullptr)
			return false;
		o.quality = parse_positive_int(str);
		if (o.quality < 1)
		{
			fprintf(stderr, "error: bad quality '%s'\n", str);
			return false;
		}
		return true;
	}

	if (arg == "-f" || arg == "--format")
	{
		const char* format_error_message = "error: -f should be followed by format (16, 24, f32, f64)\n";
		const char* fmt_str = next_arg(argc, argv, index, format_error_message);
		if (fmt_str == nullptr)
			return false;

		if (0 == strcmp(fmt_str, "16"))
		{
			o.format = Writer::eFmtInt16Dithered;
			return true;
		}

		if (0 == strcmp(fmt_str, "24"))
		{
			o.format = Writer::eFmtInt24Dithered;
			return true;
		}

		if (0 == strcmp(fmt_str, "f32"))
		{
			o.format = Writer::eFmtFloat;
			return true;
		}

		if (0 == strcmp(fmt_str, "f64"))
		{
			o.format = Writer::eFmtDouble;
			return true;
		}

		fputs(format_error_message, stderr);
		return false;
	}

	fprintf(stderr, "error: unhandled flag %s\n", arg.c_str());
	return false;
}


Options get_options(int argc, const char** argv)
{
	Options o;

	for (int i = 1; i < argc; ++i)
	{
		if (!handle_flag(o, argc, argv, i))
		{
			o.bad_args = true;
			return o;
		}
	}

	// no arguments at all, show usage
	if (argc < 2)
		o.show_usage = true;

	return o;
}
