compute_n <- function(n0, r) ceiling(n0 / (1 - r^2))

generate_study <- function(n, r, delta) {
  S <- matrix(c(1, r, r, 1), 2, 2)
  X <- MASS::mvrnorm(n, mu = c(0, 0), Sigma = S)
  colnames(X) <- c("X1", "X2")
  Y <- delta * X[, 1] + rnorm(n, 0, 1)
  data.frame(Y = Y, X1 = X[, 1], X2 = X[, 2])
}

generate_all_studies <- function(K, Delta, tau, r, n0) {
  # Compute n using r
  n <- compute_n(n0, r)
  
  # Compute list of deltas for K studies
  delta_j <- rnorm(K, Delta, tau)
  
  studies <- vector("list", K)
  # Generate K studies
  for (k in seq_len(K)){
    studies[[k]] <- generate_study(n, r, delta_j[k])
  }
  
  list(
    studies = studies,
    delta_j  = delta_j,
    n = rep(n, K),
    Delta = Delta, 
    tau = tau, 
    r = r, 
    K = K, 
    n0 = n0
  )
}