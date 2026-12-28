# Fourier decomposition and extrapolation

fourier <- function(y, K, lambda_fourier = 0) {
  
  y <- as.numeric(y)
  
  w <- ((periodogram(y)$freq[-1])[order(periodogram(y)$I[-1], decreasing = TRUE)])[1:K]
  
  tmp <- vector("list", K)
  for (i in 1:length(w)) {
    fourier_sin <- numeric(length(y))
    fourier_cos <- numeric(length(y))
    fourier_sin <- sin(2 * pi * w[i] * c(1:length(y)))
    fourier_cos <- cos(2 * pi * w[i] * c(1:length(y)))
    tmp[[i]] <- cbind(fourier_sin, fourier_cos)
  }
  
  X_fourier <- do.call(cbind, tmp)
  
  P <- diag(rep(lambda_fourier, ncol(X_fourier)))
  
  A <- t(X_fourier) %*% X_fourier + P
  
  beta <- as.vector(solve(A) %*% t(X_fourier) %*% y)
  
  harmonics <- vector("list", K)
  
  for (i in 1:length(w)) {
    
    harmonics[[i]] <- X_fourier[, c(2*i - 1, 2*i)] %*% beta[c(2*i - 1, 2*i)]
  }
  
  names(harmonics) <- paste0(
    "period_", signif(1/w, 4)
  )
  
  seasonality <- rowSums(do.call(cbind, harmonics))
  
  residuals <- y - seasonality
  
  return(list(
    harmonics = harmonics,
    seasonality = seasonality,
    residuals = residuals,
    w = w,
    beta = beta,
    n = length(y)
  ))
}

predict_fourier <- function(model, h) {
  
  time <- model$n + seq_len(h)
  
  tmp <- vector("list", length(model$w))
  
  for (i in 1:length(model$w)) {
    
    fourier_sin <- numeric(h)
    fourier_cos <- numeric(h)
    
    fourier_sin <- sin(2 * pi * model$w[i] * time)
    fourier_cos <- cos(2 * pi * model$w[i] * time)
    
    tmp[[i]] <- fourier_sin * model$beta[2*i - 1] +
      fourier_cos * model$beta[2*i]
  }
  
  names(tmp) <- names(model$harmonics)
  
  harmonics <- vector("list", length(model$w))
  
  for (i in 1:length(model$w)) {
    harmonics[[i]] <- c(model$harmonics[[i]], tmp[[i]])
  }
  
  names(harmonics) <- names(model$harmonics)
  
  seasonality_future <- rowSums(do.call(cbind, tmp))
  
  seasonality <- c(model$seasonality, seasonality_future)
  
  return(list(
    harmonics = harmonics,
    seasonality = seasonality,
    predict = seasonality_future,
    time = c(seq_len(model$n), time)
  ))
}
