# Spline-Fourier Regression

### Nonlinear Time-Series Decomposition and Forecasting in R

An experimental framework combining spectral analysis, Fourier decomposition and cubic B-spline regression.

The project explores a flexible approach to time-series modelling inspired by the decomposable forecasting perspective of [Meta's Prophet](https://facebook.github.io/prophet/).

Rather than reproducing Prophet's methodology, this project develops an alternative framework built around two complementary components:

- **Fourier decomposition** — extraction and extrapolation of dominant periodic patterns.
- **Spline regression** — approximation of nonlinear relationships using cubic B-spline basis functions.

These components can be used independently or combined into a joint Spline-Fourier regression model.


