#ifndef LPC_H
#define LPC_H

// Linear predictive coding, used to extrapolate a signal past the ends of a file.
//
// Signals are described the way the predictor sees them: history[0] is the most recent sample and
// history[k * stride] is k samples further back (stride may be negative, which lets the same code
// walk a buffer in either direction and predict backwards in time).

// Fit an all-pole model to the history with Burg's method (no window, always stable).
// Writes up to max_order coefficients, c[j-1] is the weight of x[t-j] in the prediction of x[t]:
//     x[t] ~= c[0] * x[t-1] + c[1] * x[t-2] + ...
// Returns the number of coefficients written (the order is limited to count / 4, 0 for silence).
int lpc_burg(double* coeffs, int max_order, const double* history, int stride, int count);

// Run the model forward: out[i * out_stride] receives the i-th sample after the history.
// Not faded, so a model with poles on the unit circle (a pure tone) keeps ringing.
void lpc_extrapolate(double* out, int out_stride, int fill_count,
	const double* coeffs, int order, const double* history, int stride);

// Predict fill_count samples after the history: Burg fit on the most recent samples, extrapolation,
// faded to silence with a smoothstep over the whole length. History too short or silent gives zeros.
void lpc_predict(double* out, int out_stride, int fill_count, const double* history, int stride, int history_count);

#endif
