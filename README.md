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

<img width="661" height="592" alt="image" src="https://github.com/user-attachments/assets/f8150ecc-892c-4f21-b8b1-926010b53e6c" />
*Figure 1. Periodogram of the simulated time series. Red dashed lines indicate the frequencies used to generate the seasonal components.*
# 3. Harmonic Reconstruction

The seasonal component is represented as a sum of sine and cosine functions:

```math
S_t =
\sum_{k=1}^{K}
\left[
a_k \sin(2\pi f_k t)
+
b_k \cos(2\pi f_k t)
\right]
```

The coefficients are estimated using linear regression, with optional ridge regularization.

The deseasonalized component is calculated as:

```math
R_t = y_t - S_t
```

Each harmonic can be inspected separately, allowing the contribution of individual frequencies to be examined.

### Decomposition Report

The `report_fourier()` function produces four visualizations:

- **Original series** — the observed training sample.
- **Total Fourier seasonality** — the aggregate reconstructed periodic component.
- **Deseasonalized series** — the original signal after removing the estimated seasonal component.
- **Individual Fourier harmonics** — the contribution of each selected frequency.
<img width="1815" height="743" alt="image" src="https://github.com/user-attachments/assets/7ab3ef47-3755-4bc4-9598-09df626a4edd" />
*Figure 2. Fourier decomposition of the simulated signal. The vertical dotted line separates the training sample from the extrapolation horizon.*

# 4. Seasonal Extrapolation

After estimating the harmonic coefficients, the selected Fourier components can be extrapolated beyond the training sample.

For a forecast horizon $h$, the model evaluates the same harmonic functions at future time points.

The resulting forecast represents the extrapolated seasonal component, rather than a complete forecast of the original series.

An important distinction is that the deseasonalized component retains the underlying trend and unexplained variation.

---


