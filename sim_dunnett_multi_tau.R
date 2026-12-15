################################################################################
# Simulation: Dunnett Test for Multiple RMST at Fixed Timepoints
# Compares theoretical power (dunnettTheoretical.R) with simulated power
#
# Uses ONE-SIDED test (Ha: delta > 0) - reject if max(Z) > critical value.
# Alpha = 0.025 one-sided.
#
# Two scenarios:
# 1. Lambda1 differs only (diminishing effect): t1 = 4, 12, 20; tau = 12, 24
# 2. Lambda2 differs only (delayed effect):     t1 = 1,  6, 11; tau = 24, 36
################################################################################
rm(list = ls())

library(tidyverse)
library(survRM2)
library(pbapply)
library(mvtnorm)
library(PWEXP)
library(doSNOW)
library(parallel)

source("dunnettTheoretical.R")

################################################################################
# Parallel cluster (PSOCK -- avoids fork/Accelerate crashes on macOS)
# setup_strategy = "sequential" works around the "invalid connection" error
# that the default ("parallel") strategy can throw on macOS / RStudio.
################################################################################
n_cores <- 8
cl <- makePSOCKcluster(n_cores, setup_strategy = "sequential")
clusterEvalQ(cl, {
  library(survRM2)
  library(PWEXP)
})

################################################################################
# Parameters
################################################################################
med0 <- 12
lmd0 <- log(2) / med0
lmdc <- -log(0.9) / 12 # independent dropout, 10% per year
seed_base <- 20261007 # per-cell RNG streams, see clusterSetRNGStream below
na <- 350
nc <- 350
Nsim <- 20000
alpha <- 0.025 # one-sided

vhr <- seq(0.1, 1, 0.1)

# Tau pairs are scenario-specific, chosen relative to that scenario's t1 grid.
#
# S1 (diminishing): the benefit is confined to [0, t1], so the RMST difference
#   stops growing after t1 while its variance keeps growing -- power peaks near
#   tau ~ t1 and decays afterwards.  tau = (12, 24) brackets t1 = 4, 12, 20
#   (12 = control median, 24 = twice the control median), so the shorter tau
#   wins for early changepoints and the longer one for late changepoints.
#   tau = (24, 36) would sit past every changepoint: both endpoints diluted,
#   nearly identical power, nothing for the max-test to exploit.
#
# S2 (delayed): the benefit only starts at t1 and then persists, so power keeps
#   increasing with tau over the whole plausible follow-up.  tau = (24, 36)
#   sits well beyond t1 = 1, 6, 11 and remains estimable (control survival
#   25% and 12.5%); a tau below max(t1) would be dead on arrival.
vt1_s1 <- c(4, 12, 20)
tau_s1 <- c(12, 24)

vt1_s2 <- c(1, 6, 11)
tau_s2 <- c(24, 36)

param_grid_s1 <- expand.grid(
  hr1 = vhr,
  hr2 = 1,
  t1 = vt1_s1,
  stringsAsFactors = FALSE
)

param_grid_s2 <- expand.grid(
  hr1 = 1,
  hr2 = vhr,
  t1 = vt1_s2,
  stringsAsFactors = FALSE
)

################################################################################
# Data Generation
################################################################################
dataGen <- function(lmd0, hr1, hr2, t1, na, nc) {
  treat <- rep(c(0, 1), c(nc, na))
  ti_trt <- rpwexp(na, rate = lmd0 * c(hr1, hr2), breakpoint = t1)
  ti_con <- rexp(nc, lmd0)
  ti <- c(ti_con, ti_trt)
  ci <- rexp(na + nc, lmdc) # independent dropout
  event <- as.integer(ti < ci)
  ti <- pmin(ci, ti)
  data.frame(group = treat, event = event, eventT = ti)
}

################################################################################
# Single Simulation Run - Dunnett Test
################################################################################
run_sim_dunnett <- function(
  sim_id,
  lmd0,
  hr1,
  hr2,
  t1,
  na,
  nc,
  tau_vec,
  crit_val
) {
  dat <- dataGen(lmd0, hr1, hr2, t1, na, nc)
  K <- length(tau_vec)

  Z_vals <- numeric(K)
  p_vals <- numeric(K)

  for (k in 1:K) {
    # tau beyond the last observed time: RMST not estimable
    if (max(dat$eventT) < tau_vec[k]) {
      Z_vals[k] <- -Inf
      p_vals[k] <- NA
      next
    }

    res <- tryCatch(
      rmst2(
        time = dat$eventT,
        status = dat$event,
        arm = dat$group,
        tau = tau_vec[k]
      ),
      error = function(e) NULL
    )
    if (is.null(res)) {
      Z_vals[k] <- -Inf
      p_vals[k] <- NA
    } else {
      est <- res$unadjusted.result["RMST (arm=1)-(arm=0)", "Est."]
      p <- res$unadjusted.result["RMST (arm=1)-(arm=0)", "p"]
      Z_vals[k] <- sign(est) * qnorm(1 - p / 2)
      p_vals[k] <- p
    }
  }

  # Dunnett test: reject if max(Z) > critical value (one-sided)
  # -Inf naturally never exceeds critical value, so unavailable endpoints
  # contribute no evidence without discarding valid ones
  reject_dunnett <- as.integer(max(Z_vals) > crit_val)

  # Marginal one-sided tests: Z > z_{1-alpha}
  reject_single <- as.integer(Z_vals > qnorm(1 - alpha))

  list(
    reject_dunnett = reject_dunnett,
    reject_single = reject_single,
    Z_vals = Z_vals
  )
}

################################################################################
# Calculate Dunnett Critical Value Under H0
# Critical value depends on H0 correlation structure (lmd1 = lmd2 = lmd0)
################################################################################
get_dunnett_critical_H0 <- function(lmd0, t1, tau_vec, na, nc, alpha) {
  corr_H0 <- build_dunnett_corr(lmd0, lmd0, lmd0, lmdc, t1, tau_vec, na, nc)
  # One-sided: P(max Z > crit | H0) = alpha
  qmvnorm(1 - alpha, corr = corr_H0, tail = "lower.tail")$quantile
}

################################################################################
# One scenario cell: fixed (hr1, hr2, t1), both tau in tau_vec
################################################################################
run_cell <- function(hr1, hr2, t1, tau_vec, crit_val, scenario, hr_var) {
  clusterExport(
    cl,
    varlist = c(
      "lmd0", "lmdc",
      "hr1",
      "hr2",
      "t1",
      "na",
      "nc",
      "tau_vec",
      "crit_val",
      "alpha",
      "dataGen",
      "run_sim_dunnett"
    ),
    envir = environment()
  )
  clusterSetRNGStream(cl, seed_base + round(1000 * hr1) + 7919 * round(1000 * hr2) + 104729 * t1)
  results <- pblapply(
    1:Nsim,
    function(i) {
      run_sim_dunnett(i, lmd0, hr1, hr2, t1, na, nc, tau_vec, crit_val)
    },
    cl = cl
  )

  sim_dunnett <- mean(sapply(results, `[[`, "reject_dunnett"))
  sim_single_mat <- do.call(rbind, lapply(results, `[[`, "reject_single"))
  sim_single <- colMeans(sim_single_mat, na.rm = TRUE)

  # Theoretical power (uses H0 for critical value, Ha for power)
  theo <- dunnett_rmst_power(
    lmd0 = lmd0,
    lmd1 = lmd0 * hr1,
    lmd2 = lmd0 * hr2,
    lmdc = lmdc,
    t1 = t1,
    tau_vec = tau_vec,
    na = na,
    nc = nc,
    alpha = alpha
  )

  data.frame(
    hr1 = hr1,
    hr2 = hr2,
    # `hr` is the HR that varies within the scenario (plotting x-axis)
    hr = if (hr_var == "hr1") hr1 else hr2,
    t1 = t1,
    tau1 = tau_vec[1],
    tau2 = tau_vec[2],
    sim_dunnett = sim_dunnett,
    sim_single_tau1 = sim_single[1],
    sim_single_tau2 = sim_single[2],
    theo_dunnett = theo$power,
    theo_single_tau1 = theo$marginal_powers[1],
    theo_single_tau2 = theo$marginal_powers[2],
    crit_val = crit_val,
    scenario = scenario
  )
}

################################################################################
# One scenario: a grid of cells sharing a tau vector
################################################################################
run_scenario <- function(param_grid, tau_vec, scenario, hr_var) {
  # Critical values only depend on t1 (and tau_vec) under H0
  crit_vals <- sapply(unique(param_grid$t1), function(t1) {
    get_dunnett_critical_H0(lmd0, t1, tau_vec, na, nc, alpha)
  })
  names(crit_vals) <- unique(param_grid$t1)

  res <- lapply(1:nrow(param_grid), function(i) {
    row <- param_grid[i, ]
    run_cell(
      row$hr1,
      row$hr2,
      row$t1,
      tau_vec,
      crit_vals[as.character(row$t1)],
      scenario,
      hr_var
    )
  })
  bind_rows(res)
}

################################################################################
# Run Simulations
################################################################################
results_df_s1 <- run_scenario(param_grid_s1, tau_s1, "S1_hr1_varies", "hr1")
results_df_s2 <- run_scenario(param_grid_s2, tau_s2, "S2_hr2_varies", "hr2")

results_df <- bind_rows(results_df_s1, results_df_s2)

print(results_df)

saveRDS(results_df, "res/results_dunnett_multi_tau.rds")
write.csv(results_df, "res/results_dunnett_multi_tau.csv", row.names = FALSE)

stopCluster(cl)
