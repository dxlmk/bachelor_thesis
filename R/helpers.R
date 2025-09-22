# dpost0_kde <- function(draws, n = 2048, adjust = 1) {
#   rng <- max(abs(range(draws)))
#   kd  <- density(draws, from = -rng, to = rng, n = n, adjust = adjust)
#   approx(kd$x, kd$y, xout = 0, rule = 2)$y
# }

log_kde0 <- function(draws, adjust = 1, h_min = 1e-8) {
  draws <- draws[is.finite(draws)]
  n <- length(draws); if (n < 2L) return(-Inf)
  h <- max(bw.nrd0(draws) * adjust, h_min)
  t <- -0.5 * (draws / h)^2
  
  # shift trick to prevent overflow
  m <- max(t)
  -log(h) - 0.5 * log(2*pi) + m + log(mean(exp(t - m)))
}

calculate_logbfs <- function(draws) {
  # correction to keeps p_pos in (0,1)
  p_pos <- (sum(draws > 0) + 0.5) / (length(draws) + 1)
  p_neg <- 1-p_pos
  
  log_BF0u <- log_kde0(draws) - dnorm(0, mean = 0, sd = 1, log = TRUE)
  log_BF1u <- log(p_pos) - log(0.5)
  log_BFcu <- log(p_neg) - log(0.5)
  c(H0 = log_BF0u, H1 = log_BF1u, Hc = log_BFcu)
}

calculate_pmps <- function(logBFs) {
  # equal priors. use of softmax to not overflow exp()
  s <- max(logBFs)
  PMPs <- exp(logBFs - s) / sum(exp(logBFs - s))
  return(PMPs = PMPs)
}

aggregate_logbfs <- function(logbfs)

decision <- function(PMPs, thres) {
  if (max(PMPs) >= thres) names(PMPs)[which.max(PMPs)] 
  else "none"
}

quick_diag <- function(smp, pars) {
  smp_sub <- smp[, pars, drop = FALSE]
  psrf <- gelman.diag(smp_sub, autoburnin = FALSE)$psrf
  rh   <- psrf[, 1, drop = FALSE]
  es   <- effectiveSize(smp_sub)
  
  data.frame(
    param = rownames(rh),
    rhat  = as.numeric(rh[, 1]),
    ess   = as.numeric(es[rownames(rh)])
  )
}