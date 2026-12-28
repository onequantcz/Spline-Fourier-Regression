Spline-Fourier Regression

A flexible framework for nonlinear time-series decomposition and extrapolation in R

Spline-Fourier Regression is an experimental R project exploring a flexible approach to time-series modelling through spectral analysis, harmonic decomposition, and nonlinear regression.

The project was inspired by the component-based forecasting perspective of Meta's Prophet. Instead of reproducing Prophet's model, it explores an alternative framework built around two complementary tools:

Fourier decomposition for identifying and extrapolating periodic structures.

Cubic B-spline regression for approximating complex nonlinear relationships.

These methods can be used independently or combined into a joint Spline-Fourier regression model.

1. Fourier Decomposition

The first part of the project focuses on extracting periodic components from a time series using the periodogram and Fourier harmonics.

The general workflow is:

Estimate and inspect the periodogram.

Identify dominant spectral peaks.

Choose the number of harmonics (K).

Estimate Fourier coefficients.

Reconstruct individual harmonic components and aggregate seasonality.

Extrapolate the extracted seasonal structure.

Spectral analysis

The periodogram is used to examine how the signal's power is distributed across frequencies.

For a series (y_t), the periodogram is defined as

[
I(f_j)=\frac{1}{n}\left|
\sum_{t=0}^{n-1}y_t e^{-2\pi i f_jt}
\right|^2.
]

Dominant peaks indicate frequencies that account for a substantial part of the signal's periodic structure.



Figure 1. Periodogram of a simulated time series. The red dashed lines indicate the known frequencies used to generate the synthetic seasonal components.

The number of harmonics (K) is selected by inspecting the periodogram. The implementation then automatically retains the (K) frequencies with the highest spectral power.

Harmonic reconstruction

The seasonal component is represented as a sum of sine and cosine functions:

[
S_t =
\sum_{k=1}^{K}
\left[
a_k\sin(2\pi f_kt)
+
b_k\cos(2\pi f_kt)
\right].
]

The remaining component is calculated as

[
R_t=y_t-S_t.
]

The coefficients are estimated through linear regression, with optional ridge regularization.

Example: Multiple seasonal frequencies

The following simulation generates a signal containing eight seasonal components with different periods, amplitudes, and phases, together with a linear trend and Gaussian noise.


Several spectral peaks can be observed, indicating that a significant part of the signal is concentrated within a relatively small number of frequencies. This is precisely the situation for which fourier-based decomposition is most effective. Rather than requiring the user to manually specify seasonal periods, the model identifies dominant frequencies directly from the data and incorporates them into the regression through sine and cosine basis functions. The fitted series demonstrates that the model successfully captures both the long-run trend and the cyclical behavior of the signal.



