#include <cstddef>
#include <vector>

#include "lpc.h"

// tuning constants for lpc_predict()
namespace lpc_tuning
{
	const int k_order = 64;					// number of past samples each prediction looks at
	const int k_analysis_frames = 2048;		// how much history is analyzed (most recent samples)
}

int lpc_burg(double* coeffs, int max_order, const double* history, int stride, int count)
{
	int order = max_order;
	if (order > count / 4)
		order = count / 4;
	if (order < 1)
		return 0;

	const size_t n = (size_t)count;

	// forward and backward prediction errors, in time order (oldest first)
	std::vector<double> f(n), b(n);
	for (int k = 0; k < count; ++k)
		f[n - 1 - (size_t)k] = b[n - 1 - (size_t)k] = history[(ptrdiff_t)k * stride];

	std::vector<double> tmp((size_t)order);
	int done = 0;
	for (int m = 1; m <= order; ++m)
	{
		double num = 0, den = 0;
		for (size_t i = (size_t)m; i < n; ++i)
		{
			num += f[i] * b[i - 1];
			den += f[i] * f[i] + b[i - 1] * b[i - 1];
		}
		if (!(den > 0))
			break; // silence (or exhausted), the coefficients so far are still good
		double k = 2.0 * num / den; // reflection coefficient, |k| <= 1

		for (size_t i = n - 1; i >= (size_t)m; --i)
		{
			double fi = f[i];
			f[i] = fi - k * b[i - 1];
			b[i] = b[i - 1] - k * fi;
		}

		for (int j = 0; j < m - 1; ++j)
			tmp[(size_t)j] = coeffs[j] - k * coeffs[m - 2 - j];
		for (int j = 0; j < m - 1; ++j)
			coeffs[j] = tmp[(size_t)j];
		coeffs[m - 1] = k;
		done = m;
	}
	return done;
}

void lpc_extrapolate(double* out, int out_stride, int fill_count,
	const double* coeffs, int order, const double* history, int stride)
{
	// seeded with the most recent samples (oldest first)
	std::vector<double> x((size_t)(order + fill_count));
	for (int k = 0; k < order; ++k)
		x[(size_t)(order - 1 - k)] = history[(ptrdiff_t)k * stride];

	for (int i = 0; i < fill_count; ++i)
	{
		double v = 0;
		for (int j = 1; j <= order; ++j)
			v += coeffs[j - 1] * x[(size_t)(order + i - j)];
		x[(size_t)(order + i)] = v;
		out[(ptrdiff_t)i * out_stride] = v;
	}
}

void lpc_predict(double* out, int out_stride, int fill_count, const double* history, int stride, int history_count)
{
	using namespace lpc_tuning;

	int n = history_count < k_analysis_frames ? history_count : k_analysis_frames;
	double coeffs[k_order];
	int order = lpc_burg(coeffs, k_order, history, stride, n);

	// nothing to learn from, predict silence
	if (order < 1)
	{
		for (int i = 0; i < fill_count; ++i)
			out[(ptrdiff_t)i * out_stride] = 0.0;
		return;
	}

	lpc_extrapolate(out, out_stride, fill_count, coeffs, order, history, stride);

	// fade out (smoothstep) over the whole prediction
	for (int i = 0; i < fill_count; ++i)
	{
		double t = (i + 0.5) / (double)fill_count;
		out[(ptrdiff_t)i * out_stride] *= 1.0 - t * t * (3.0 - 2.0 * t);
	}
}
