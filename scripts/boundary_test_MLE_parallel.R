# scripts/boundary_test_MLE_parallel.R
# 
# One-sided Wald test of H0: b2 = 0 against H1: b2 > 0.
# Each input file contains surviving trajectories at one true parameter pair.
# Output includes per-trajectory results and a summary for Table 1.
# 

library(parallel)

source("R/01_rates.R")
source("R/generator.R")
source("R/pf.R")
source("R/mle.R")
source("R/fisher.R")

alpha <- 0.05
T_max <- 1000L
M <- 1000L # TODO: change to 1000L for final results
# M <- 100L

ctrl <- list(maxit = 200, reltol = 1e-12, ndeps = rep(1e-5, 3))
ncores <- detectCores()

run_one <- function(m) {
  stats <- stats_list[[m]]

  # Start at the unconditional estimates for the pairwise-only model
  k <- 0:N
  init <- c(
    b1 = sum(stats$B_k) / sum(stats$T_k * k * (1 - k / N)),
    b2 = 0,
    mu = sum(stats$D_k) / sum(stats$T_k * k)
  )

  # Q-process MLE
  fit <- fit_mle_complete(stats, N, init = init, control = ctrl)
  stopifnot(is.finite(fit$loglik))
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

# Select only the Wald simulations for this horizon and sample size
files <- list.files(
  "data/simulated",
  pattern = sprintf("^stats_(null|test_b1_.*_b2_.*)_T%d_M%d[.]rds$", T_max, M),
  full.names = TRUE
)

if (length(files) != 20L)
  stop("Expected 20 Wald datasets, found ", length(files), " for T = ", T_max, ", M = ", M)

rows <- list()

for (file in files) {
  obj <- readRDS(file)

  N <- obj$N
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

  stopifnot(all(results$convergence == 0))

  # Keep the pilot and full simulation results separate
  outfile <- sprintf("data/wald_b1_%g_b2_%.2f_T%d_M%d.csv", b1, b2, T_max, M)
  write.csv(results, outfile, row.names = FALSE)

  # Type I error probability under the null and power under each alternative
  rate <- mean(results$reject)

  rows[[file]] <- data.frame(
    b1 = b1,
    b2 = b2,
    M = M,
    survival_hat = 1 / mean(obj$n_tries),
    measure = if (b2 == 0) "Type I error probability" else "power",
    rejections = sum(results$reject),
    rate = rate,
    mcse = sqrt(rate * (1 - rate) / M)
  )
}

tab <- do.call(rbind, rows)
tab <- tab[order(tab$b1, tab$b2), ]
stopifnot(all(table(tab$b1, tab$b2) == 1L))

print(tab, row.names = FALSE, digits = 4)
print(xtabs(rate ~ b1 + b2, data = tab))

write.csv(tab, sprintf("data/wald_summary_T%d_M%d.csv", T_max, M), row.names = FALSE)
