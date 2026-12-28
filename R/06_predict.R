# Joint Spline-Fourier forecasting and forecast decomposition

predict_cubical_spline <- function(model, X_new = NULL, forecast_X = FALSE, alpha = 0.05, monte_carlo = FALSE, nsim = 10000, error_dist = c("normal", "kde"), kde_bw = "SJ-dpi", kde_adjust = 1) {
  
  error_dist <- match.arg(error_dist)
  
  if (is.null(X_new)) {
    
    if (forecast_X == FALSE) {
      stop("X_new is missing")
    }
    
    time <- seq_len(nrow(model$X_train))
    
    X_new <- matrix(0, nrow = model$h, ncol = ncol(model$X_train))
    
    for (i in 1:ncol(model$X_train)) {
      X_new[, i] <- stats::predict(
        stats::lm(model$X_train[, i] ~ time),
        newdata = data.frame(
          time = nrow(model$X_train) + seq_len(model$h)
        )
      )
    }
  }
  
  X_new <- as.matrix(X_new)
  
  for (i in 1:ncol(X_new)) {
    X_new[, i] <- (X_new[, i] - model$min[i]) / model$spread[i]
  }
  
  p <- 3
  t <- numeric(model$knots)
  t[1:3] <- 0
  t[(model$knots - 2):model$knots] <- 1
  t[4:(model$knots - 3)] <- seq(0, 1, length.out = (model$knots - 6))
  
  B <- vector("list", ncol(X_new))
  for (j in 1:ncol(X_new)) {
    B[[j]] <- matrix(0, nrow = nrow(X_new), ncol = (model$knots - 4))
  }
  
  for (i in 1:nrow(X_new)) {
    for (j in 1:ncol(X_new)) {
      
      tmp <- matrix(0, nrow = (p + 1), ncol = (model$knots - 4))
      
      #степень 0
      for (k in 1:(model$knots - 4)) {
        tmp[1, k] <- as.numeric(X_new[i, j] >= t[k] && X_new[i, j] < t[k + 1])
      }
      
      #закрываем правую границу (x==1) в последнем спане
      if (X_new[i, j] >= 1 - 1e-12) {
        tmp[1, (model$knots - 4)] <- 1
      }
      
      #степени 1..3 (Cox–de Boor)
      for (d in 1:p) {
        for (k in 1:(model$knots - 4)) {
          
          term1 <- 0
          if ((t[k + d] - t[k]) != 0) {
            term1 <- ((X_new[i, j] - t[k]) / (t[k + d] - t[k])) * tmp[d, k]
          }
          
          term2 <- 0
          if (k < (model$knots - 4)) {
            if ((t[k + d + 1] - t[k + 1]) != 0) {
              term2 <- ((t[k + d + 1] - X_new[i, j]) / (t[k + d + 1] - t[k + 1])) * tmp[d, k + 1]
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
    fourier_sin <- numeric(nrow(X_new))
    fourier_cos <- numeric(nrow(X_new))
    fourier_sin <- sin(2 * pi * model$w[i] * (nrow(model$X_train) + c(1:nrow(X_new))))
    fourier_cos <- cos(2 * pi * model$w[i] * (nrow(model$X_train) + c(1:nrow(X_new))))
    tmp[[i]] <- cbind(fourier_sin, fourier_cos)
  }
  
  X_fourier <- do.call(cbind, tmp)
  if (model$seasonal == FALSE) {X_fourier <- matrix(0, nrow=nrow(X_new), ncol=0)}
  
  X_model <- cbind(rep(1, nrow(X_new)), X_spline, X_fourier)
  
  X_predict <- X_model[, model$keep, drop = FALSE]
  
  predict <- X_predict %*% as.matrix(model$beta)
  
  result <- list(
    predict = predict,
    design = list(
      X_spline = X_spline,
      X_fourier = X_fourier
    )
  )
  
  if (monte_carlo == FALSE) {
    
    #Analytical prediction interval
    se_mean <- sqrt(pmax(diag(X_predict %*% model$vcov %*% t(X_predict)), 0))
    se_predict <- sqrt(se_mean^2 + model$sigma2)
    
    q <- qt(1 - alpha/2, df = model$df)
    
    result$PI <- list(
      min = predict - q * se_predict,
      max = predict + q * se_predict
    )
    
  } else {
    
    errors <- as.numeric(model$errors)
    error_mean <- mean(errors)
    errors <- errors - error_mean
    
    #Simulating regression coefficients
    eigen_vcov <- eigen(model$vcov, symmetric = TRUE)
    
    beta_sim <- matrix(
      rnorm(nsim * length(model$beta)),
      nrow = nsim
    ) %*%
      diag(sqrt(pmax(eigen_vcov$values, 0))) %*%
      t(eigen_vcov$vectors)
    
    beta_sim <- sweep(beta_sim, 2, model$beta, "+")
    
    #Simulating residuals
    if (error_dist == "normal") {
      
      errors_sim <- rnorm(
        nsim * nrow(X_predict),
        mean = error_mean,
        sd = sqrt(model$sigma2)
      )
      
    } else {
      
      kde <- stats::density(
        errors,
        bw = kde_bw,
        adjust = kde_adjust,
        kernel = "gaussian"
      )
      
      errors_sim <- errors[
        sample.int(
          length(errors),
          nsim * nrow(X_predict),
          replace = TRUE
        )
      ] + rnorm(
        nsim * nrow(X_predict),
        mean = 0,
        sd = kde$bw
      )
      
      errors_sim <- errors_sim + error_mean
    }
    
    errors_sim <- matrix(
      errors_sim,
      nrow = nsim,
      ncol = nrow(X_predict)
    )
    
    #Simulating future observations
    predict_sim <- beta_sim %*% t(X_predict) + errors_sim
    
    #Empirical quantiles
    quantiles <- vapply(
      seq_len(nrow(X_predict)),
      function(i) {
        quantile(
          predict_sim[, i],
          probs = c(alpha/2, 1 - alpha/2),
          names = FALSE
        )
      },
      numeric(2)
    )
    
    result$PI_MC <- list(
      min = quantiles[1, ],
      max = quantiles[2, ]
    )
  }
  
  return(result)
}

predict_decomposition <- function(model, forecast) {
  
  X_spline <- forecast$design$X_spline
  X_fourier <- forecast$design$X_fourier
  
  if (is.null(X_spline) || is.null(X_fourier)) {
    stop("Forecast design is missing. Update predict_cubical_spline().")
  }
  
  #Restoring full coefficient vector
  beta_full <- numeric(length(model$keep))
  beta_full[model$keep] <- model$beta
  
  #Intercept
  constant <- rep(beta_full[1], nrow(X_spline))
  
  #Spline contributions
  spline_components <- matrix(
    0,
    nrow = nrow(X_spline),
    ncol = ncol(model$X_train)
  )
  
  for (j in 1:ncol(model$X_train)) {
    
    idx <- 1 + ((j - 1) * (model$knots - 4) + seq_len(model$knots - 4))
    
    spline_components[, j] <- X_spline[
      , ((j - 1) * (model$knots - 4) + 1):(j * (model$knots - 4)),
      drop = FALSE
    ] %*% beta_full[idx]
  }
  
  colnames(spline_components) <- colnames(model$X_train)
  if (is.null(colnames(spline_components))) {
    colnames(spline_components) <- paste0("X", seq_len(ncol(model$X_train)))
  }
  
  spline <- rowSums(spline_components)
  
  #Fourier contributions
  fourier_components <- matrix(0, nrow = nrow(X_spline), ncol = 0)
  
  if (ncol(X_fourier) > 0) {
    
    fourier_components <- matrix(
      0,
      nrow = nrow(X_spline),
      ncol = length(model$w)
    )
    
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
    predict = forecast$predict,
    reconstruction = reconstruction,
    PI = forecast$PI,
    PI_MC = forecast$PI_MC
  ))
}
