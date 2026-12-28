# Cubic B-spline regression and historical decomposition

cubical_spline <- function(y, X, K, knots, seasonal = TRUE, lambda_spline = 0, lambda_fourier = 0, alpha = 0.05) {
  
  h <- nrow(X) - length(y)
  
  X_train <- X[1:(nrow(X) - h), , drop = FALSE]
  
  min <- numeric(ncol(X))
  spread <- numeric(ncol(X))
  for (i in 1:ncol(X)) {
    min[i] <- min(X[1:(nrow(X) - h), i])
    spread[i] <- (max(X[1:(nrow(X) - h), i]) - min[i])
    X[, i] <- (X[, i] - min[i]) / spread[i]
  }
  
  p <- 3
  t <- numeric(knots)
  t[1:3] <- 0
  t[(knots - 2):knots] <- 1
  t[4:(knots - 3)] <- seq(0, 1, length.out = (knots - 6))
  
  B <- vector("list", ncol(X))
  for (j in 1:ncol(X)) {
    B[[j]] <- matrix(0, nrow = nrow(X), ncol = (knots - 4))
  }
  
  for (i in 1:nrow(X)) {
    for (j in 1:ncol(X)) {
      
      tmp <- matrix(0, nrow = (p + 1), ncol = (knots - 4))
      
      #степень 0
      for (k in 1:(knots - 4)) {
        tmp[1, k] <- as.numeric(X[i, j] >= t[k] && X[i, j] < t[k + 1])
      }
      
      #закрываем правую границу (x==1) в последнем спане
      if (X[i, j] >= 1 - 1e-12) {
        tmp[1, (knots - 4)] <- 1
      }
      
      #степени 1..3 (Cox–de Boor)
      for (d in 1:p) {
        for (k in 1:(knots - 4)) {
          
          term1 <- 0
          if ((t[k + d] - t[k]) != 0) {
            term1 <- ((X[i, j] - t[k]) / (t[k + d] - t[k])) * tmp[d, k]
          }
          
          term2 <- 0
          if (k < (knots - 4)) {
            if ((t[k + d + 1] - t[k + 1]) != 0) {
              term2 <- ((t[k + d + 1] - X[i, j]) / (t[k + d + 1] - t[k + 1])) * tmp[d, k + 1]
            }
          }
          
          tmp[d + 1, k] <- term1 + term2
        }
      }
      
      B[[j]][i, ] <- tmp[p + 1, ]
    }
  }
  
  X_spline <- do.call(cbind, B)
  
  w <- ((periodogram(y)$freq[-1])[order(periodogram(y)$I[-1], decreasing = TRUE)])[1:K]
  
  tmp <- vector("list", K)
  for (i in 1:length(w)) {
    fourier_sin <- numeric(nrow(X))
    fourier_cos <- numeric(nrow(X))
    fourier_sin <- sin(2 * pi * w[i] * c(1:nrow(X)))
    fourier_cos <- cos(2 * pi * w[i] * c(1:nrow(X)))
    tmp[[i]] <- cbind(fourier_sin, fourier_cos)
  }
  
  X_fourier <- do.call(cbind, tmp)
  if (seasonal == FALSE) {X_fourier <- matrix(0, nrow=nrow(X), ncol=0)}
  
  P <- diag(c(0, rep(lambda_spline, ncol(X_spline)), rep(lambda_fourier, ncol(X_fourier))))
  X_model <- cbind(rep(1, nrow(X)), X_spline, X_fourier)
  
  X_learn <- X_model[1:(nrow(X_model) - h), ]
  
  keep <- c(TRUE, apply(X_learn[, -1, drop = FALSE], 2, sd) > 1e-8)
  X_learn <- X_learn[, keep, drop = FALSE]
  P <- P[keep, keep, drop = FALSE]
  
  A <- t(X_learn) %*% X_learn + P
  
  beta <- as.vector(solve(A) %*% t(X_learn) %*% y)
  estimate <- X_learn %*% as.matrix(beta)
  errors <- y - estimate
  
  df <- nrow(X_learn) - ncol(X_learn)
  sigma2 <- sum(errors^2) / df
  
  vcov <- sigma2 * solve(A) %*% t(X_learn) %*% X_learn %*% solve(A)
  
  #Historical confidence interval
  se_mean <- sqrt(pmax(diag(X_learn %*% vcov %*% t(X_learn)), 0))
  
  q <- qt(1 - alpha/2, df = df)
  
  CI <- list(
    min = estimate - q * se_mean,
    max = estimate + q * se_mean
  )
  
  return(list(
    beta = beta,
    estimate = estimate,
    errors = errors,
    vcov = vcov,
    sigma2 = sigma2,
    df = df,
    CI = CI,
    min = min,
    spread = spread,
    knots = knots,
    w = w,
    seasonal = seasonal,
    keep = keep,
    X_train = X_train,
    h = h
  ))
}

decomposition <- function(model) {
  
  X <- model$X_train
  
  for (i in 1:ncol(X)) {
    X[, i] <- (X[, i] - model$min[i]) / model$spread[i]
  }
  
  p <- 3
  t <- numeric(model$knots)
  t[1:3] <- 0
  t[(model$knots - 2):model$knots] <- 1
  t[4:(model$knots - 3)] <- seq(0, 1, length.out = (model$knots - 6))
  
  B <- vector("list", ncol(X))
  for (j in 1:ncol(X)) {
    B[[j]] <- matrix(0, nrow = nrow(X), ncol = (model$knots - 4))
  }
  
  for (i in 1:nrow(X)) {
    for (j in 1:ncol(X)) {
      
      tmp <- matrix(0, nrow = (p + 1), ncol = (model$knots - 4))
      
      #степень 0
      for (k in 1:(model$knots - 4)) {
        tmp[1, k] <- as.numeric(X[i, j] >= t[k] && X[i, j] < t[k + 1])
      }
      
      #закрываем правую границу
      if (X[i, j] >= 1 - 1e-12) {
        tmp[1, (model$knots - 4)] <- 1
      }
      
      #степени 1..3 (Cox–de Boor)
      for (d in 1:p) {
        for (k in 1:(model$knots - 4)) {
          
          term1 <- 0
          if ((t[k + d] - t[k]) != 0) {
            term1 <- ((X[i, j] - t[k]) / (t[k + d] - t[k])) * tmp[d, k]
          }
          
          term2 <- 0
          if (k < (model$knots - 4)) {
            if ((t[k + d + 1] - t[k + 1]) != 0) {
              term2 <- ((t[k + d + 1] - X[i, j]) / (t[k + d + 1] - t[k + 1])) * tmp[d, k + 1]
            }
          }
          
          tmp[d + 1, k] <- term1 + term2
        }
      }
      
      B[[j]][i, ] <- tmp[p + 1, ]
    }
  }
  
  X_spline <- do.call(cbind, B)
  
  tmp <- vector("list", length(model$w))
  for (i in 1:length(model$w)) {
    fourier_sin <- sin(2 * pi * model$w[i] * c(1:nrow(X)))
    fourier_cos <- cos(2 * pi * model$w[i] * c(1:nrow(X)))
    tmp[[i]] <- cbind(fourier_sin, fourier_cos)
  }
  
  X_fourier <- do.call(cbind, tmp)
  if (model$seasonal == FALSE) {
    X_fourier <- matrix(0, nrow = nrow(X), ncol = 0)
  }
  
  #Restoring full coefficient vector
  beta_full <- numeric(length(model$keep))
  beta_full[model$keep] <- model$beta
  
  #Intercept
  constant <- rep(beta_full[1], nrow(X))
  
  #Spline contributions
  spline_components <- matrix(0, nrow = nrow(X), ncol = ncol(X))
  
  for (j in 1:ncol(X)) {
    
    idx <- 1 + ((j - 1) * (model$knots - 4) + seq_len(model$knots - 4))
    
    spline_components[, j] <- B[[j]] %*% beta_full[idx]
  }
  
  colnames(spline_components) <- colnames(model$X_train)
  if (is.null(colnames(spline_components))) {
    colnames(spline_components) <- paste0("X", seq_len(ncol(X)))
  }
  
  spline <- rowSums(spline_components)
  
  #Fourier contributions
  fourier_components <- matrix(0, nrow = nrow(X), ncol = 0)
  
  if (ncol(X_fourier) > 0) {
    
    fourier_components <- matrix(0, nrow = nrow(X), ncol = length(model$w))
    
    fourier_start <- 2 + ncol(X_spline)
    
    for (i in 1:length(model$w)) {
      
      idx <- fourier_start + c(2*i - 2, 2*i - 1)
      
      fourier_components[, i] <- X_fourier[, c(2*i - 1, 2*i)] %*% beta_full[idx]
    }
    
    colnames(fourier_components) <- paste0(
      "period_", signif(1/model$w, 4)
    )
  }
  
  seasonality <- rowSums(fourier_components)
  
  reconstruction <- constant + spline + seasonality
  
  return(list(
    constant = constant,
    spline = spline,
    spline_components = spline_components,
    seasonality = seasonality,
    fourier_components = fourier_components,
    estimate = model$estimate,
    reconstruction = reconstruction,
    errors = model$errors
  ))
}
