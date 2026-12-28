# Fourier decomposition example
# Run from the repository root.

source("R/01_periodogram.R")
source("R/02_fourier.R")
source("R/03_fourier_report.R")

set.seed(123)

n <- 360
h <- 120
time <- 1:(n + h)

periods <- c(12, 18, 24, 30, 40, 45, 60, 72)
amplitudes <- c(10, 8, 7, 6, 5.5, 5, 4.5, 4)
phases <- c(0.3, 1.1, 2, 0.7, 1.7, 2.5, 0.4, 1.3)

trend <- 20 + 0.03 * time
season <- numeric(length(time))

for (i in seq_along(periods)) {
  season <- season + amplitudes[i] *
    sin(2 * pi * time / periods[i] + phases[i])
}

errors <- rnorm(n + h, 0, 2.5)
y <- trend + season + errors

y_train <- y[1:n]

pg <- periodogram(y_train)
plot(pg$freq[-1], pg$I[-1], type = "l",
     main = "Periodogram", xlab = "Frequency", ylab = "Power")
abline(v = 1 / periods, col = "red", lty = 2)

fit <- fourier(y_train, K = 8)
print(data.frame(frequency = fit$w, period = 1 / fit$w))

forecast <- predict_fourier(fit, h = h)
report_fourier(fit, forecast)
