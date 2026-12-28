# Joint Spline-Fourier simulation
# Run from the repository root.

source("R/01_periodogram.R")
source("R/04_spline.R")
source("R/06_predict.R")
source("R/07_report.R")

set.seed(123)

n <- 180
h <- 36
time <- 1:(n + h)

# Two bounded regressors with known future values.
x1 <- 0.5 + 0.35 * sin(2 * pi * time / 90)
x2 <- 0.5 + 0.30 * cos(2 * pi * time / 110)
X <- cbind(driver_1 = x1, driver_2 = x2)

nonlinear_effect <- 35 * x1^2 + 20 * sin(pi * x2) + 10 * x2^3
season <- 12 * sin(2 * pi * time / 12) +
  7 * cos(2 * pi * time / 24)
Y <- 80 + nonlinear_effect + season + rnorm(n + h, 0, 3)

y_train <- Y[1:n]
X_future <- X[(n + 1):(n + h), , drop = FALSE]

fit <- cubical_spline(
  y = y_train,
  X = X,
  K = 3,
  knots = 12,
  seasonal = TRUE,
  lambda_spline = 1,
  lambda_fourier = 1
)

forecast <- predict_cubical_spline(
  model = fit,
  X_new = X_future,
  monte_carlo = FALSE
)

historical <- decomposition(fit)
future <- predict_decomposition(fit, forecast)

print(sqrt(mean((as.numeric(forecast$predict) - Y[(n + 1):(n + h)])^2)))
report_full(historical, future)
