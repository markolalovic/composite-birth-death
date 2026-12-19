# scripts/boundary_test_MLE_parallel.R
#
# Compute the boundary-test statistics used in Figure 8.
#
# Test:
#   H0: b2 = 0
#   H1: b2 > 0
#
# Input:
#   data/simulated/stats_null_T1000_M1000.rds
#
# Output:
#   data/boundary_test_MLE.csv
#
# The input file contains sufficient statistics from 1000 trajectories of the
# null complete-graph SIS model conditioned to survive up to T = 1000
#
# For each replicate script computes the unconstrained conditional MLE
# and the Fisher-information-based standard error of b2
#
# The standardized statistic is
#   Z_b2 = b2_hat / se_b2
#
# The projected one-sided Wald statistic is also saved:
#   W_iT = max(0, Z_b2)^2
#

library(parallel)

source("R/01_rates.R")
source("R/generator.R")
source("R/pf.R")
source("R/mle.R")
source("R/fisher.R")

alpha <- 0.05
# z_crit <- qnorm(1 - alpha) # NOTE: not needed

init <- c(b1 = 2.5, b2 = 0.2, mu = 0.9)

ncores <- detectCores()

# cat("Using", ncores, "cores for M =", M, "replicates\n")

run_one <- function(m) {
  stats <- stats_list[[m]]

  # Q-process MLE
  fit <- fit_mle_complete(stats, N, init = init)
  par_hat <- fit$par_hat

  # Fisher information per unit time
  I_hat <- compute_fisher_complete(par_hat, N)
  U <- tryCatch(chol(I_hat), error = function(e) NULL)

  # One-sided Wald test
  if (is.null(U)) {
    se_b2 <- NA_real_
    Z_b2 <- 0
    p_b2 <- 1
  } else {
    T_obs <- sum(stats$T_k)

    se_b2 <- sqrt(chol2inv(U)[2, 2] / T_obs)
    Z_b2 <- par_hat[["b2"]] / se_b2
    p_b2 <- pnorm(Z_b2, lower.tail = FALSE)
  }

  c(
    b1_hat = par_hat[["b1"]],
    b2_hat = par_hat[["b2"]],
    mu_hat = par_hat[["mu"]],
    se_b2 = se_b2,
    Z_b2 = Z_b2,
    p_b2 = p_b2,
    reject = as.numeric(p_b2 < alpha),
    convergence = fit$convergence
  )
}

# Parameter settings for empirical size and power
tags <- c(
  "null",
  sprintf("test_b1_1.45_b2_%.2f", c(0, 0.2, 0.4, 0.6))
)

rows <- list()

for (tag in tags) {

  # Load sufficient statistics
  file <- sprintf("data/simulated/stats_%s_T1000_M1000.rds", tag)
  obj <- readRDS(file)

  N <- obj$N
  M <- obj$M
  stats_list <- obj$stats

  b1 <- obj$theta[["b1"]]
  b2 <- obj$theta[["b2"]]

  cat("\nProcessing", file, "\n")

  # Compute the Wald test for each surviving trajectory
  t0 <- proc.time()

  fits <- mclapply(seq_len(M), run_one, mc.cores = ncores)

  elapsed <- (proc.time() - t0)["elapsed"]
  cat("Done in", round(elapsed, 1), "seconds\n")

  results <- data.frame(
    replicate = seq_len(M),
    do.call(rbind, fits),
    n_tries = obj$n_tries
  )

  results$reject <- as.logical(results$reject)

  # Save individual results
  outfile <- if (tag == "null") {
    "data/boundary_test_MLE.csv"
  } else {
    paste0("data/", tag, ".csv")
  }

  write.csv(results, outfile, row.names = FALSE)

  # Empirical rejection frequency and Monte Carlo standard error
  stopifnot(all(results$convergence == 0))

  rate <- mean(results$reject)

  rows[[tag]] <- data.frame(
    b1 = b1,
    b2 = b2,
    M = M,
    survival_hat = 1 / mean(obj$n_tries),
    measure = if (b2 == 0) "size" else "power",
    rejections = sum(results$reject),
    rate = rate,
    mcse = sqrt(rate * (1 - rate) / M)
  )
}

# Summary of empirical size and power
tab <- do.call(rbind, rows)

print(tab, row.names = FALSE, digits = 4)

write.csv(tab, "data/wald_summary.csv", row.names = FALSE)


# DONE
#     b1  b2    M survival_hat measure rejections  rate     mcse
#  2.875 0.0 1000       1.0000    size         28 0.028 0.005217
#  1.450 0.0 1000       0.3529    size         40 0.040 0.006197
#  1.450 0.2 1000       0.4346   power        231 0.231 0.013328
#  1.450 0.4 1000       0.5498   power        561 0.561 0.015693
#  1.450 0.6 1000       0.6184   power        873 0.873 0.010530

