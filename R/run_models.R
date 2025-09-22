# Run BES on one study
run_bes_one_study <- function(data, n_adapt = 1000, n_iter = 2000, 
                              burn = 500, n_chains = 4) {
  data_jags <- list(
    Y = data$Y,
    X1 = data$X1,
    X2 = data$X2,
    N = nrow(data)
  )
  
  con <- textConnection(jags_model_bes)
  on.exit(close(con), add = TRUE)
  
  jags_model <- jm <- jags.model(
    file = con, 
    data = data_jags, 
    n.chains = n_chains, 
    quiet = TRUE
  )
  
  update(jm, n_adapt, progress.bar = "none")
  smp <- coda.samples(jm, c("delta"), n.iter = n_iter, progress.bar = "none")
  
  # conv checks
  diag <- quick_diag(smp, "delta")
  
  draws <- as.numeric(do.call(rbind, smp)[, "delta"])
  if (burn > 0 && length(draws) > burn) {
    draws <- draws[(burn + 1):length(draws)]
  }
  logBFs <- calculate_logbfs(draws)
  list(logBFs = logBFs, diag = diag)
}

# Run BES
run_bes <- function(studies, ...) {
  fits <- lapply(
    studies, 
    function(data) run_bes_one_study(data, ...))
  
  logBFs_list <- lapply(fits, `[[`, "logBFs")
  diag <- lapply(fits, `[[`, "diag")
  list(logBFs_list = logBFs_list, diag = diag)
}

#Run HM
run_hm <- function(studies, n_adapt = 1000, n_iter = 4000, 
                   burn = 1500, n_chains = 4) {
  
  K  <- length(studies)
  N  <- sapply(studies, nrow)
  N_start <- c(1, head(cumsum(N) + 1, -1))
  N_end   <- cumsum(N)
  
  Y  <- unlist(lapply(studies, `[[`, "Y"),  use.names = FALSE)
  X1 <- unlist(lapply(studies, `[[`, "X1"), use.names = FALSE)
  X2 <- unlist(lapply(studies, `[[`, "X2"), use.names = FALSE)
  
  data_jags <- list(
    K = K,
    N_start = N_start, 
    N_end = N_end,
    Y = Y, 
    X1 = X1, 
    X2 = X2
  )
  
  con <- textConnection(jags_model_hm)
  on.exit(close(con), add = TRUE)
  
  jm <- jags.model(
    file=con, 
    data = data_jags,
    n.chains = n_chains, 
    quiet = TRUE
  )
  update(jm, n_adapt, progress.bar = "none")
  smp <- coda.samples(jm, c("mu_delta", "tau"), n.iter = n_iter, progress.bar = "none")
  
  # conv checks
  diag <- quick_diag(smp, c("mu_delta","tau"))
  
  draws <- as.matrix(do.call(rbind, smp))
  
  if (burn > 0 && nrow(draws) > burn) {
    draws <- draws[(burn + 1):nrow(draws), , drop = FALSE]
  }
  
  mu_draws  <- draws[, "mu_delta"]
  tau_draws <- draws[, "tau"]
  
  # bf and pmp calcs
  logBFs <- calculate_logbfs(mu_draws)
  
  # tau calcs
  tau_median <- median(tau_draws)
  tau_ci     <- quantile(tau_draws, c(0.025, 0.975))
  
  list(logBFs = logBFs, tau_hat = tau_median, 
       tau_lo = tau_ci[1], tau_hi = tau_ci[2], diag = diag)
}

# Run one condition
run_condition <- function(Delta, tau, r, K, n0, thres) {
  
  sim <- generate_all_studies(K, Delta, tau, r, n0)
  
  iter_BES <- 1000
  iter_HM  <- 2000
  
  burn_BES <- 500
  burn_HM  <- 1000
  
  if (tau <= 0.2 && r >= 0.75){ #hard
    iter_BES  <- 4000
    iter_HM   <- 8000
  } else if(tau <= 0.2 || r >= 0.75) { #medium
    iter_BES  <- 3000
    iter_HM   <- 6000
  }
  
  cap_BES   <- 8000
  cap_HM    <- 18000
  
  target_rhat <- 1.01
  target_ess  <- 400
  
  # BES fit until conv
  outB <- run_bes(sim$studies, n_adapt = 1000, n_iter = iter_BES, burn = burn_BES, n_chains = 4)
  
  dB <- do.call(rbind, outB$diag)
  worst_rhat_BES <- max(as.numeric(dB$rhat))
  min_ess_BES <- min(as.numeric(dB$ess))
  
  while ((worst_rhat_BES >= target_rhat || min_ess_BES < target_ess) &&
         iter_BES <= cap_BES) {
    iter_BES <- min(iter_BES * 2, cap_BES)
    outB <- run_bes(sim$studies, n_adapt = 1000, n_iter = iter_BES, burn = burn_BES, n_chains = 4)
    dB <- do.call(rbind, outB$diag)
    worst_rhat_BES <- max(as.numeric(dB$rhat))
    min_ess_BES <- min(as.numeric(dB$ess))
  }
  
  # HM fit until conv
  outH <- run_hm(sim$studies, n_adapt = 1000, n_iter = iter_HM, burn = burn_HM, n_chains = 4)
  
  dH <- outH$diag
  worst_rhat_HM <- max(as.numeric(dH$rhat))
  min_ess_HM    <- min(as.numeric(dH$ess))
  
  while ((worst_rhat_HM >= target_rhat || min_ess_HM < target_ess) &&
         iter_HM <= cap_HM) {
    iter_HM <- min(iter_HM * 2, cap_HM)
    outH <- run_hm(sim$studies, n_adapt = 1000, n_iter = iter_HM, burn = burn_HM, n_chains = 4)
    dH <- outH$diag
    worst_rhat_HM <- max(as.numeric(dH$rhat))
    min_ess_HM <- min(as.numeric(dH$ess))
  }
  
  # BES sum logBFs
  logBFs_matrix <- do.call(rbind, outB$logBFs_list)
  logBFs <- colSums(logBFs_matrix)
  
  # calc pmps
  PMPs_BES <- calculate_pmps(logBFs)
  PMPs_HM <- calculate_pmps(outH$logBFs)
  
  # decide on hypothesis via thres
  dec_BES <- decision(PMPs_BES, thres)
  dec_HM  <- decision(PMPs_HM, thres)
  
  # return
  list(
    BES = list(logBFs_list = outB$logBFs_list,
               logBFs = logBFs,
               PMPs = PMPs_BES, 
               dec = dec_BES, 
               worst_rhat = worst_rhat_BES, min_ess = min_ess_BES),
    
    HM  = list(logBFs = outH$logBFs, 
               PMPs = PMPs_HM, 
               dec = dec_HM,
               worst_rhat = worst_rhat_HM, min_ess = min_ess_HM,
               tau_hat = outH$tau_hat, tau_lo = outH$tau_lo, tau_hi = outH$tau_hi)
    )
}