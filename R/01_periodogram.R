# Periodogram estimation

periodogram <- function(y) {
  
  t <- length(y)
  w <- numeric(floor(t/2))
  k <- c(0:(length(w)))
  alpha <- 2*pi*k/t
  
  I <- numeric(length(alpha))
  
  v <- c(0:(t-1)) 
  for (j in 1:length(alpha)) {
    X <- sum(y * exp(-1i * alpha[j] * v))
    I[j] <- (1/t) * Mod(X)^2
  }
  
  return(list(alpha = alpha, freq = k / t, I = I))
}
