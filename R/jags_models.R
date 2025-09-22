jags_model_bes <- "
model {
  
  for (i in 1:N) {
    # beta1 = beta2 + delta  ->  mu = (beta2 + delta)*X1 + beta2*X2
    mu[i] <- (beta2 + delta) * X1[i] + beta2 * X2[i]
    
    Y[i] ~ dnorm(mu[i], pow(sigma, -2))
  }
  
  # Priors
  beta2 ~ dnorm(0, 1.0)
  sigma ~ dnorm(0,  1.0) T(0,)
  delta ~ dnorm(0, 1.0)
}
"

jags_model_hm <- "
model {

  for (j in 1:K) {
    for (i in N_start[j]:N_end[j]) {
     # beta1_j = beta2_j + delta_j ->  beta1_j = beta2_j + delta_j
      mu[i] <- (beta2[j] + delta[j]) * X1[i] + beta2[j] * X2[i]

      Y[i] ~ dnorm(mu[i], pow(sigma[j], -2))
    }
    
    # Priors
    beta2[j] ~ dnorm(0, 1.0)
    sigma[j] ~ dnorm(0, 1.0) T(0,)
    delta[j] ~ dnorm(mu_delta, pow(tau, -2))
  }

  # Hyper priors
  mu_delta ~ dnorm(0, 1.0) # across-study mean difference
  tau ~ dnorm(0, pow(0.5, -2)) T(0,) # heterogeneity
}
"