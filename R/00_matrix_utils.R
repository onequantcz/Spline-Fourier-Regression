# Matrix decomposition utilities

singular_decomp <- function(A) {
  R <- eigen(A %*% t(A), symmetric = T)
  L <- eigen(t(A) %*% A, symmetric = T)
  
  L$values[is.na(L$values)] <- 1e-10
  R$values[is.na(R$values)] <- 1e-10
  L$vectors[is.na(L$vectors)] <- 1e-10
  R$vectors[is.na(R$vectors)] <- 1e-10
  
  U <- matrix(nrow = nrow(R$vectors))
  V <- L$vectors
  Lv <- diag(sqrt(L$values))
  
  Lv[is.na(Lv)] <- 1e-10
  
  for (i in 1:ncol(V)) {
    U <- cbind(U, (A %*% V[ ,i]) / (sqrt(L$values[i])))
  }
  U <- U[ ,2:ncol(U)]
  
  U  %*% Lv %*% t(V)
  
  U[is.na(U)] <- 1e-10
  
  return(list(U = U, Lv = Lv, V = V, deconstructed = (U  %*% Lv %*% t(V)), type = "reduced"))
}

moore_penrose <- function(model) {
  model$V %*% solve(model$Lv) %*% t(model$U)
}
