run_simulation_grid <- function(taus, rs, deltas, Ks, reps, n0, thres) {

  conds <- expand.grid(
    tau = taus, r = rs, Delta = deltas, K = Ks, rep = seq_len(reps),
    KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE
  )
  
  n_sims <- nrow(conds)
  
  
  cat(sprintf("Total simulations: %d \n", n_sims))
  cat("Running simulation...\n")
  t0 <- Sys.time()
  
  rows <- with_progress({
    p <- progressor(steps = n_sims)
    future_lapply(
      seq_len(n_sims),
      function(i) {
        tau <- conds$tau[i]
        r <- conds$r[i]
        Delta <- conds$Delta[i]
        K <- conds$K[i]  
        rep <- conds$rep[i]
        
        rc <- run_condition(Delta, tau, r, K, n0, thres)
        
        # tick bar
        p()
        
        data.frame(
          tau=tau, r=r, Delta=Delta, K=K, rep=rep,
          
          # BES
          logBFs_list = I(list(rc$BES$logBFs_list)),
          logBFs_BES = I(list(rc$BES$logBFs)),
          PMPs_BES = I(list(rc$BES$PMPs)),
          dec_BES = rc$BES$dec,
          
          worst_rhat_BES = rc$BES$worst_rhat, min_ess_BES = rc$BES$min_ess,
          
          #HM
          logBFs_HM = I(list(rc$HM$logBFs)),
          PMPs_HM = I(list(rc$HM$PMPs)),
          dec_HM = rc$HM$dec,
          
          tau_hat = rc$HM$tau_hat, tau_lo = rc$HM$tau_lo, tau_hi = rc$HM$tau_hi,

          worst_rhat_HM  = rc$HM$worst_rhat,  min_ess_HM  = rc$HM$min_ess,
          
          check.names = FALSE, row.names = NULL, stringsAsFactors = FALSE
        )
      },
      future.seed = TRUE,
      future.scheduling = 1
    )
  })
  
  result <- do.call(rbind, rows)
  cat(sprintf("Done. Rows: %d | Time: %s\n", nrow(result), format(Sys.time() - t0)))
  result
}
