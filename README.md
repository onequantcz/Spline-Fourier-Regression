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

# 5. Joint Spline-Fourier Model

The second component combines Fourier seasonality with nonlinear regression based on cubic B-splines.

The objective is to approximate complex relationships between a response variable and multiple explanatory variables while incorporating periodic structure into the same regression model.

The model can be expressed as:

```math
y_t =
\beta_0
+
\sum_{j=1}^{p} g_j(x_{jt})
+
S_t
+
\varepsilon_t
```

where:

- $\beta_0$ is the intercept;
- $g_j(x_{jt})$ represents the nonlinear effect of the $j$-th explanatory variable;
- $S_t$ is the Fourier seasonal component;
- $\varepsilon_t$ is the residual component.

Each nonlinear function is represented through a cubic B-spline expansion:

```math
g_j(x) =
\sum_{m=1}^{M}
\beta_{jm} B_{jm}(x)
```

The spline basis is constructed using the Cox–de Boor recursion.

### Main Features

- Cubic B-spline basis construction.
- Multiple nonlinear explanatory variables.
- Automatic ranking of dominant Fourier frequencies.
- Optional seasonal component.
- Separate ridge penalties for spline and Fourier coefficients.
- Historical component decomposition.
- Out-of-sample prediction using future explanatory variables.
- Analytical prediction intervals.
- Monte Carlo prediction intervals with Gaussian or kernel-based residual simulation.

The joint model is intended as a flexible approximation framework for nonlinear and seasonal patterns.

### Joint Model Visualization
<img width="1880" height="958" alt="image" src="https://github.com/user-attachments/assets/b7df8f94-cb18-4874-a3c9-36bbc8803f8e" />
*Figure 3. Joint Spline-Fourier model reconstruction and forecast. Replace this image with the actual output of `report_full()`.*

---

# 6. Usage

The project currently provides R source files that can be loaded directly into an R session.

### Dependencies

The estimation routines primarily use base R functionality.

Visualization functions require:

```r
install.packages(c("ggplot2", "gridExtra"))
```

### Fourier Decomposition

Load the relevant functions:

```r
source("R/periodogram.R")
source("R/fourier.R")
source("R/fourier_report.R")
```

Fit the model and generate a seasonal extrapolation:

```r
fit <- fourier(y_train, K = 8)

forecast <- predict_fourier(
  model = fit,
  h = 120
)

report_fourier(fit, forecast)
```

### Joint Spline-Fourier Model

Load the joint model functions:

```r
source("R/periodogram.R")
source("R/spline.R")
source("R/predict.R")
source("R/report.R")
```

Estimate the model:

```r
fit <- cubical_spline(
  y = y,
  X = X,
  K = 5,
  knots = 12,
  seasonal = TRUE,
  lambda_spline = 1,
  lambda_fourier = 1
)
```

Generate forecasts:

```r
forecast <- predict_cubical_spline(
  model = fit,
  X_new = X_future
)

historical <- decomposition(fit)
future <- predict_decomposition(fit, forecast)

report_full(historical, future)
```

The `X` matrix must contain historical observations followed by future explanatory-variable values.

Complete simulation examples are available in the `examples/` directory.

---

# 7. Project Structure

```text
Spline-Fourier-Regression/
│
├── R/
│   ├── matrix_utils.R
│   ├── periodogram.R
│   ├── fourier.R
│   ├── fourier_report.R
│   ├── spline.R
│   ├── spline_report.R
│   ├── predict.R
│   └── report.R
│
├── examples/
│   ├── fourier_decomposition.R
│   └── spline_fourier_simulation.R
│
├── figures/
│   ├── periodogram.png
│   ├── fourier_decomposition.png
│   └── joint_model.png
│
├── tests/
│
├── DESCRIPTION
├── NAMESPACE
├── LICENSE
└── README.md
```

---

# 8. Limitations and Further Development

The project is an experimental framework and currently has several limitations:

- The number of retained harmonics, $K$, is selected by the user.
- Periodogram peaks may reflect trends or low-frequency dynamics rather than genuine seasonality.
- Fourier extrapolation assumes that the selected periodic structure remains stable.
- The Fourier-only decomposition does not explicitly model the trend.
- Spline extrapolation outside the observed range of explanatory variables requires caution.
- Model complexity and regularization parameters should be evaluated using out-of-sample validation.

Further development may focus on improved frequency selection, more flexible trend modelling, additional regularization methods and systematic forecasting evaluation.

---

## Inspiration

The project takes inspiration from the decomposable forecasting perspective of [Prophet](https://facebook.github.io/prophet/), while exploring a different technical approach based on spectral analysis, harmonic regression and cubic B-spline approximation.

The main idea is to provide a flexible framework for decomposing and extrapolating time series with complex nonlinear and seasonal structure.


