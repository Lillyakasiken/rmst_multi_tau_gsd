################################################################################
# Simulation: One-sided vs Two-sided RMST Power (Single Tau, Single Stage)
#
# survRM2::rmst2() reports only a two-sided p-value, so a one-sided rejection
# at level alpha (Ha: RMST difference > 0) is declared when the estimated RMST
# difference is positive AND the two-sided p-value is below 2 * alpha; this is
# exactly equivalent to a one-sided p-value below alpha.
#
# Two scenarios:
# 1. Lambda1 differs only (diminishing effect): t1 = 4, 12, 20;  tau =  6, 16, 26, 36
# 2. Lambda2 differs only (delayed effect):     t1 = 1,  6, 11;  tau =  2,  9, 16, 23
#
# Theoretical power is reported from both calculators used in the manuscript:
#   rmstpow()       -- two-piece closed form   (updatedPowerCalculation.R)
#   rmstpow_multi() -- multi-piece closed form (multiPiecePowerCalculation.R)
################################################################################
rm(list = ls())

library(tidyverse)
library(survRM2)
library(pbapply)
library(PWEXP)
library(doSNOW)
library(parallel)

source("updatedPowerCalculation.R")
source("multiPiecePowerCalculation.R")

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
Nsim <- 5000
alpha <- 0.025 # one-sided level; 2 * alpha is the two-sided level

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
# Single Simulation Run -- returns the RMST difference and the two-sided p-value
# for every tau (the estimate is needed to pick the tail for the one-sided test)
################################################################################
run_sim_simple <- function(sim_id, lmd0, hr1, hr2, t1, na, nc, tau_vec) {
  dat <- dataGen(lmd0, hr1, hr2, t1, na, nc)
  K <- length(tau_vec)
  est_vals <- rep(NA_real_, K)
  p_vals <- rep(NA_real_, K)

  for (k in 1:K) {
    res <- tryCatch(
      rmst2(
        time = dat$eventT, status = dat$event,
        arm = dat$group, tau = tau_vec[k]
      ),
      error = function(e) NULL
    )
    if (!is.null(res)) {
      est_vals[k] <- res$unadjusted.result["RMST (arm=1)-(arm=0)", "Est."]
      p_vals[k] <- res$unadjusted.result["RMST (arm=1)-(arm=0)", "p"]
    }
  }

  cbind(est = est_vals, p = p_vals)
}

################################################################################
# Theoretical power -- two-piece closed form (rmstpow)
################################################################################
theo_power_2p <- function(lmd0, hr1, hr2, t1, tm, lmdc, na, nc, sides) {
  rmstpow(
    lmd0 = lmd0, lmd1 = lmd0 * hr1, lmd2 = lmd0 * hr2, lmdc = lmdc,
    t1 = t1, tm = tm, na = na, nc = nc,
    alpha = if (sides == 1) alpha else 2 * alpha,
    sides = sides
  )$power
}

################################################################################
# Theoretical power -- multi-piece closed form (two-piece active, one-piece
# control)
################################################################################
theo_power_mp <- function(lmd0, hr1, hr2, t1, tm, lmdc, na, nc, sides) {
  rmstpow_multi(
    lmd_a = c(lmd0 * hr1, lmd0 * hr2),
    lmd_c = c(lmd0, lmd0),
    t_breaks = t1,
    tm = tm,
    lmdc = lmdc,
    na = na,
    nc = nc,
    alpha = if (sides == 1) alpha else 2 * alpha,
    sides = as.integer(sides)
  )$power
}

################################################################################
# One scenario cell: fixed (hr1, hr2, t1), all tau in tau_vec
################################################################################
run_cell <- function(hr1, hr2, t1, tau_vec, scenario) {
  clusterExport(
    cl,
    varlist = c("lmd0", "lmdc", "hr1", "hr2", "t1", "na", "nc", "tau_vec",
                "dataGen", "run_sim_simple"),
    envir = environment()
  )
  clusterSetRNGStream(cl, seed_base + round(1000 * hr1) + 7919 * round(1000 * hr2) + 104729 * t1)
  sim_list <- pblapply(1:Nsim, function(i) {
    run_sim_simple(i, lmd0, hr1, hr2, t1, na, nc, tau_vec)
  }, cl = cl)

  # K x Nsim matrices (one row per tau)
  est_matrix <- sapply(sim_list, function(x) x[, "est"])
  p_matrix <- sapply(sim_list, function(x) x[, "p"])
  if (length(tau_vec) == 1) {
    est_matrix <- matrix(est_matrix, nrow = 1)
    p_matrix <- matrix(p_matrix, nrow = 1)
  }

  n_valid <- rowSums(!is.na(est_matrix) & !is.na(p_matrix))

  sim_twosided <- rowMeans(p_matrix <= 2 * alpha, na.rm = TRUE)
  # One-sided rejection (Ha: delta > 0): positive estimate AND p <= 2 * alpha,
  # i.e. one-sided p = p / 2 <= alpha
  sim_onesided <- rowMeans(
    est_matrix > 0 & p_matrix <= 2 * alpha,
    na.rm = TRUE
  )

  data.frame(
    hr1 = hr1, hr2 = hr2, t1 = t1,
    tau = tau_vec,
    n_valid = n_valid,
    sim_onesided = sim_onesided,
    sim_twosided = sim_twosided,
    theo_onesided = sapply(tau_vec, function(tm) {
      theo_power_2p(lmd0, hr1, hr2, t1, tm, lmdc, na, nc, sides = 1)
    }),
    theo_twosided = sapply(tau_vec, function(tm) {
      theo_power_2p(lmd0, hr1, hr2, t1, tm, lmdc, na, nc, sides = 2)
    }),
    theo_onesided_mp = sapply(tau_vec, function(tm) {
      theo_power_mp(lmd0, hr1, hr2, t1, tm, lmdc, na, nc, sides = 1)
    }),
    theo_twosided_mp = sapply(tau_vec, function(tm) {
      theo_power_mp(lmd0, hr1, hr2, t1, tm, lmdc, na, nc, sides = 2)
    }),
    scenario = scenario,
    row.names = NULL
  )
}

################################################################################
# Run one scenario: a grid of cells sharing a tau vector
################################################################################
run_scenario <- function(param_grid, tau_vec, scenario) {
  results <- lapply(1:nrow(param_grid), function(i) {
    row <- param_grid[i, ]
    run_cell(row$hr1, row$hr2, row$t1, tau_vec, scenario)
  })
  bind_rows(results)
}

################################################################################
# Scenario 1: Lambda1 differs only (diminishing effect)
################################################################################
vt1_s1 <- c(4, 12, 20)
vtm_s1 <- c(6, 16, 26, 36)
vhr1 <- seq(0.1, 1, 0.1)
hr2_fixed <- 1

param_grid_s1 <- expand.grid(
  hr1 = vhr1,
  hr2 = hr2_fixed,
  t1 = vt1_s1,
  stringsAsFactors = FALSE
)

results_df_s1 <- run_scenario(param_grid_s1, vtm_s1, "S1_hr1_varies")

################################################################################
# Scenario 2: Lambda2 differs only (delayed effect)
################################################################################
vt1_s2 <- c(1, 6, 11)
vtm_s2 <- c(2, 9, 16, 23)
hr1_fixed <- 1
vhr2 <- seq(0.1, 1, 0.1)

param_grid_s2 <- expand.grid(
  hr1 = hr1_fixed,
  hr2 = vhr2,
  t1 = vt1_s2,
  stringsAsFactors = FALSE
)

results_df_s2 <- run_scenario(param_grid_s2, vtm_s2, "S2_hr2_varies")

################################################################################
# Combine Results
################################################################################
results_df <- bind_rows(results_df_s1, results_df_s2) %>%
  mutate(
    diff_onesided = sim_onesided - theo_onesided,
    diff_twosided = sim_twosided - theo_twosided
  )

# The two closed forms describe the same design, so they must agree to
# numerical-integration tolerance.
stopifnot(
  max(abs(results_df$theo_onesided - results_df$theo_onesided_mp)) < 1e-6,
  max(abs(results_df$theo_twosided - results_df$theo_twosided_mp)) < 1e-6
)

print(head(results_df, 20))

saveRDS(results_df, "res/results_onesided_vs_twosided.rds")
write.csv(results_df, "res/results_onesided_vs_twosided.csv", row.names = FALSE)

stopCluster(cl)
