# Spline-Fourier Regression

### Nonlinear Time-Series Decomposition and Forecasting in R

An experimental framework combining spectral analysis, Fourier decomposition and cubic B-spline regression.

The project explores a flexible approach to time-series modelling inspired by the decomposable forecasting perspective of [Meta's Prophet](https://facebook.github.io/prophet/).

Rather than reproducing Prophet's methodology, this project develops an alternative framework built around two complementary components:

- **Fourier decomposition** — extraction and extrapolation of dominant periodic patterns.
- **Spline regression** — approximation of nonlinear relationships using cubic B-spline basis functions.

These components can be used independently or combined into a joint Spline-Fourier regression model.

# 1. Fourier Decomposition

The first component of the project focuses on extracting periodic structures from a time series.

The general workflow consists of:

1. Estimating the periodogram.
2. Inspecting dominant spectral peaks.
3. Selecting the number of harmonics.
4. Estimating Fourier coefficients.
5. Reconstructing individual harmonic components.
6. Extrapolating the extracted seasonal structure.

The implementation provides three main functions:

| Function | Description |
|---|---|
| `periodogram()` | Estimates the periodogram of a time series. |
| `fourier()` | Extracts dominant frequencies and estimates harmonic coefficients. |
| `predict_fourier()` | Extrapolates the selected harmonic components. |
| `report_fourier()` | Produces a multi-panel decomposition report. |

# 2. Spectral Analysis

The periodogram is used to investigate how the signal's power is distributed across frequencies.

For a time series of length $n$, the periodogram is calculated as:

```math
I(f_j) = \frac{1}{n}
\left|
\sum_{t=0}^{n-1}
y_t e^{-2\pi i f_j t}
\right|^2
```

The implementation ranks non-zero frequencies according to their spectral power.

The number of harmonics, $K$, is selected by inspecting the periodogram. The model then automatically retains the $K$ strongest spectral components.

### Example: Periodogram

The following simulation contains eight periodic components with different frequencies, amplitudes and phases, together with a linear trend and Gaussian noise.
