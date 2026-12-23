# scripts/precompute_surviving_stats.R
#
# Precompute sufficient statistics from surviving trajectories.
#
# Baseline parameter, used for Figures 4 to 7:
#   theta0 = c(b1 = 1.01, b2 = 3.70, mu = 1)
#
# Outputs for T = 100, 200, ..., 1000:
#   data/simulated/stats_baseline_T{T}_M200.rds
#
# Outputs for testing:
# data/simulated/
#   stats_test_b1_1.45_b2_0.00_T1000_M1000.rds
#   stats_test_b1_1.45_b2_0.20_T1000_M1000.rds
#   stats_test_b1_1.45_b2_0.40_T1000_M1000.rds
#   stats_test_b1_1.45_b2_0.60_T1000_M1000.rds
#
# Each file contains:
#   stats    : list of sufficient-statistics objects
#   n_tries  : number of simulated paths required to obtain each survivor
#
# The baseline seed rule is seed = 1000 * T + m, matching the estimator
# scripts used for Figures 4 to 7.
# 

library(parallel)

source("R/01_rates.R")
source("R/02_simulation.R")
source("R/03_path_statistics.R")

N <- 100
I0 <- 10

# Baseline parameters for Figures 4 to 7
theta_baseline <- c(b1 = 1.01, b2 = 3.70, mu = 1.0)

# Parameter grid for the one-sided Wald test
test_grid <- expand.grid(
  b2 = c(0, 0.2, 0.4, 0.6, 0.8),
  b1 = c(1.45, 1.55, 2.00, 2.875)
)

# Dataset names
test_grid$tag <- with(test_grid, sprintf("test_b1_%g_b2_%.2f", b1, b2))

# Retain the original null dataset
test_grid$tag[test_grid$b1 == 2.875 & test_grid$b2 == 0] <- "null"


ncores <- detectCores()

dir.create("data/simulated", recursive = TRUE, showWarnings = FALSE)


simulate_stats_one <- function(m, T_max, theta, seed) {
  set.seed(seed)

  tries <- 0

  repeat {
    tries <- tries + 1
    traj <- simulate_path(theta, N = N, I0 = I0, time_max = T_max)
    if (tail(traj$k, 1) > 0) break
  }

  list(
    stats = compute_sufficient_stats(traj, N),
    n_tries = tries
  )
}


simulate_stats_set <- function(theta, T_max, M, outfile, seed_fun) {

  # avoid recomputing previously generated datasets
  if (file.exists(outfile)) {
    cat("Skipping existing", outfile, "\n")
    return(invisible(NULL))
  }

  cat("\n=== Simulating", outfile, "===\n")
  t0 <- proc.time()

  sims <- mclapply(
    1:M,
    function(m) simulate_stats_one(
      m = m,
      T_max = T_max,
      theta = theta,
      seed = seed_fun(T_max, m)
    ),
    mc.cores = ncores
  )

  obj <- list(
    N = N,
    I0 = I0,
    T_max = T_max,
    M = M,
    theta = theta,
    stats = lapply(sims, `[[`, "stats"),
    n_tries = sapply(sims, `[[`, "n_tries")
  )

  saveRDS(obj, outfile)

  elapsed <- (proc.time() - t0)["elapsed"]

  cat("Saved", outfile, "\n")
  cat("Done in", round(elapsed, 1), "seconds\n")
  cat("Avg tries:", mean(obj$n_tries), "\n")
}

# Baseline simulations for Figures 4 to 7
for (T_max in seq(100, 1000, by = 100)) {
  simulate_stats_set(
    theta = theta_baseline,
    T_max = T_max,
    M = 200,
    outfile = sprintf("data/simulated/stats_baseline_T%d_M200.rds", T_max),
    seed_fun = function(T, m) 1000 * T + m
  )
}

# Type I error probability and power of the one-sided Wald test
T_max <- 1000L
M <- 1000L # TODO: change to 1000L for final results
# M <- 100L

for (j in seq_len(nrow(test_grid))) {
  b1 <- test_grid$b1[j]
  b2 <- test_grid$b2[j]

  simulate_stats_set(
    theta = c(b1 = b1, b2 = b2, mu = 1),
    T_max = T_max,
    M = M,
    outfile = sprintf(
      "data/simulated/stats_%s_T%d_M%d.rds",
      test_grid$tag[j], T_max, M
    ),
    seed_fun = function(T, m) 1000000L * (j + 1L) + m
  )
}

cat("\nAll done.\n")
