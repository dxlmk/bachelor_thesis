# main.R

source("R/data_gen.R")
source("R/jags_models.R")
source("R/helpers.R")
source("R/run_models.R")
source("R/sim_loop.R")
#source("R/plots.R")


# ---- Packages ----
library(MASS)
library(bain)
library(rjags)
library(coda)
library(ggplot2)
library(future.apply)
library(progressr)
library(dplyr)
library(tidyr)
library(forcats)
library(stringr)
library(ggh4x)

set.seed(123)


# ---- Params  ----
taus   <- c(0, 0.05, 0.10, 0.20, 0.60, 0.80, 1.00) # heterogeneity values
rs     <- c(0, 0.25, 0.75)                           # correlation values
deltas <- c(0, 0.25, 0.75)                           # true mean effect size
Ks     <- c(5, 10, 15)                              # amount of studies
reps   <- 500                                       # replicates per condition
n0     <- 30                                       # base n per-study
thres  <- 0.91                                     # decision threshold

# run_sim <- function(parallel = TRUE) {
#   if (parallel) {
#     workers <- max(1, parallel::detectCores(logical = TRUE) - 1)
#     cat("Number of workers: ", workers, "\n")
#     plan(multisession, workers = workers)
#   } else plan(sequential)
#   
#   # run sim grid
#   df <- run_simulation_grid(taus, rs, deltas, Ks, reps, n0, thres)
# }

save_results <- function(df, path="data/results.rds") {
  saveRDS(df, path)
}

load_results <- function(path = "data/results.rds") {
  readRDS(path)
}