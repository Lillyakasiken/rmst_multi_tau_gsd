################################################################################
# Simulation: GSD for Multiple RMST (Strategy A and B) under staggered accrual
#
# Design.
#   1. dataGen draws a staggered enrollment time per patient,
#         enroll ~ Uniform(0, accrual).
#   2. Each analysis is taken at a CALENDAR time T. A patient's available
#      follow-up is (T - enroll); patients with enroll > T are not yet enrolled,
#      and enrolled patients whose event time exceeds (T - enroll) are
#      administratively censored at (T - enroll). For a late enrollee this
#      cuts into [0, tau], so Var(interim) > Var(final).
#   3. The information fractions f1, f2 fed to the theory are the TRUE RMST
#      variance ratios Var_final(tau_k) / Var_interim(tau_k) under the
#      accrual-induced censoring distribution
#         G_T(t) = P(T - enroll > t) = min(max((T - t)/accrual, 0), 1),
#      computed analytically -- NOT the event-count proxy.
#
#   The interim CALENDAR time must lie in (tau2, accrual + tau1): above tau2 so
#   the interim RMST at tau2 is estimable (G_int(tau2) > 0), and below
#   accrual + tau1 so the interim has less than full information on [0, tau1]
#   (f1 < 1). We use accrual = 72, T_int = 54 (75% of accrual).
#
#   The final analysis is at T_final = accrual + tau2, so the last-enrolled
#   patient is followed exactly to tau2 and the final RMST has full information
#   on [0, tau2] (no administrative censoring there).
#
# Two scenario families are run (lambda1-differs and lambda2-differs), each with its own (tau1, tau2) and hence its own T_final;
# see the scenario-grid block below.
#
# Further settings:
#   * Independent dropout: every patient also has an Exp(lmdc) dropout time,
#     10% per year, in the data AND in the analytic f / rho / variances.
#   * The interim cross-tau correlation rho_int is computed under the interim
#     censoring distribution and passed to the 4x4 matrix; it is NOT the final
#     rho (Appendix app:rho).
#   * A third, partial-null family S3 (crossing survival curves, delta(tau1) > 0,
#     delta(tau2) = 0) checks the type I error of H02 when H01 is false.
#   * Every scenario cell has its own RNG seed (seed_base + cell index).
#
# One-rho simplification: theo_H02_{A,B}_1rho are the rejection probabilities
# a planner computes with rho_int := rho_fin (the final, fixed-design
# correlation) in all four cross-tau entries. The OF boundaries of strategies
# A and B do not involve rho, so the simulated columns are unchanged; only the
# calculated reference moves. H01 does not involve rho at all.
#
# Uses ONE-SIDED test (Ha: delta > 0). Alpha = 0.025 one-sided.
################################################################################
rm(list = ls())

library(tidyverse)
library(gsDesign)
library(survRM2)
library(pbapply)
library(mvtnorm)
library(PWEXP)
library(doSNOW)
library(parallel)

source("gsdTheoretical.R")

################################################################################
# Parameters
################################################################################
med0 <- 12
lmd0 <- log(2) / med0
na <- 350
nc <- 350
n_final <- na + nc
Nsim <- 10000
Nsim_partial_null <- 40000 # S3 estimates a type I error: SE ~ 0.0008 at 0.025
seed_base <- 20261007

alpha <- 0.025 # one-sided

# Independent dropout, 10% per year, in both arms.
lmdc <- -log(0.9) / 12

# --- Accrual / calendar-time design -------------------------------------------
accrual <- 72 # months of uniform staggered enrollment
T_int <- 54 # interim at 75% of accrual (see header and the check below)

# --- Scenario grids ----------------------------------------------------------
# Same n, t1 grids and scenario-specific (tau1, tau2) pairs as
# sim_dunnett_multi_tau.R:
#   1. Lambda1 differs only (diminishing): t1 = 4, 12, 20; tau = (12, 24).
#      The benefit stops at t1, so power peaks near tau ~ t1; (12, 24) brackets
#      the changepoint grid instead of sitting past all of it.
#   2. Lambda2 differs only (delayed):     t1 = 1,  6, 11; tau = (24, 36).
#      The benefit starts at t1 and persists, so power keeps growing with tau;
#      both taus are well beyond every changepoint.
vhr <- seq(0.1, 1, 0.1)

vt1_s1 <- c(4, 12, 20)
tau1_s1 <- 12
tau2_s1 <- 24

vt1_s2 <- c(1, 6, 11)
tau1_s2 <- 24
tau2_s2 <- 36

# 3. Partial null (crossing curves): t1 = 6, tau = (12, 24). The active arm has
#    hazard ratio hr1 < 1 on (0, 6] and hr2 > 1 afterwards, with hr2 solved so
#    that delta(tau2) = 0 exactly: H01 is false and H02 is true. The hierarchical
#    strategies must then reject H02 with probability <= alpha.
vt1_s3 <- 6
tau1_s3 <- 12
tau2_s3 <- 24
vhr_s3 <- c(0.4, 0.5, 0.6, 0.7, 0.8)
rmst_pwe2 <- function(lmd1, lmd2, t1, tau) {
  if (tau <= t1) return((1 - exp(-lmd1 * tau)) / lmd1)
  (1 - exp(-lmd1 * t1)) / lmd1 +
    exp(-lmd1 * t1) * (1 - exp(-lmd2 * (tau - t1))) / lmd2
}
hr2_for_null_tau2 <- function(hr1, t1, tau2) {
  target <- (1 - exp(-lmd0 * tau2)) / lmd0
  uniroot(function(h) rmst_pwe2(lmd0 * hr1, lmd0 * h, t1, tau2) - target,
          c(1, 20), tol = 1e-12)$root
}

param_grid <- bind_rows(
  expand.grid(
    hr1 = vhr,
    hr2 = 1,
    t1 = vt1_s1,
    stringsAsFactors = FALSE
  ) %>%
    mutate(
      tau1 = tau1_s1,
      tau2 = tau2_s1,
      T_final = accrual + tau2_s1,
      scenario = "S1_hr1_varies",
      hr_var = "hr1"
    ),
  expand.grid(
    hr1 = 1,
    hr2 = vhr,
    t1 = vt1_s2,
    stringsAsFactors = FALSE
  ) %>%
    mutate(
      tau1 = tau1_s2,
      tau2 = tau2_s2,
      T_final = accrual + tau2_s2,
      scenario = "S2_hr2_varies",
      hr_var = "hr2"
    ),
  data.frame(
    hr1 = vhr_s3,
    hr2 = vapply(vhr_s3, hr2_for_null_tau2, numeric(1),
                 t1 = vt1_s3, tau2 = tau2_s3),
    t1 = vt1_s3,
    stringsAsFactors = FALSE
  ) %>%
    mutate(
      tau1 = tau1_s3,
      tau2 = tau2_s3,
      T_final = accrual + tau2_s3,
      scenario = "S3_partial_null",
      hr_var = "hr1"
    )
) %>%
  mutate(cell = row_number())

# The interim calendar time must satisfy tau2 < T_int < accrual + tau1 in every
# scenario: above tau2 so the interim RMST at tau2 is estimable, below
# accrual + tau1 so the interim has less than full information on [0, tau1].
stopifnot(
  all(T_int > param_grid$tau2),
  all(T_int < accrual + param_grid$tau1)
)

################################################################################
# Analytic machinery: PWE survival and RMST variance under a GENERAL censoring
# survival function G(t). This generalizes updatedPowerCalculation.R's Qf1/Qf2
# (which hard-code exponential censoring G(t) = exp(-lmdc t)) to the
# accrual-induced G of a calendar-time analysis.
################################################################################

# PWE survival S(t): hazard lmd1 on (0, t1], lmd2 on (t1, Inf).
pwe_S <- function(t, lmd1, lmd2, t1) {
  ifelse(t <= t1, exp(-lmd1 * t), exp(-lmd1 * t1 - lmd2 * (t - t1)))
}

# PWE hazard lambda(t).
pwe_lambda <- function(t, lmd1, lmd2, t1) ifelse(t <= t1, lmd1, lmd2)

# q(t, tau) = integral_t^tau S(u) du  (the "h(t)" in the variance integrand).
# Matches the closed forms in dunnettTheoretical.R's CovQf1 / CovQf2.
q_pwe <- function(t, tau, lmd1, lmd2, t1) {
  te <- min(t1, tau)
  # t <= t1 branch
  piece1 <- (exp(-lmd1 * t) - exp(-lmd1 * te)) / lmd1
  piece2 <- if (tau > t1) {
    exp(-lmd1 * t1) * (1 - exp(-lmd2 * (tau - t1))) / lmd2
  } else {
    0
  }
  q_low <- piece1 + piece2
  # t > t1 branch
  q_high <- if (tau > t1) {
    exp(-lmd1 * t1 - lmd2 * (t - t1)) * (1 - exp(-lmd2 * (tau - t))) / lmd2
  } else {
    0
  }
  ifelse(t <= t1, q_low, q_high)
}

# Variance integrand: q(t,tau)^2 * lambda(t) / (S(t) * G(t)).
var_integrand_G <- function(t, lmd1, lmd2, t1, tau, Gfun) {
  q_pwe(t, tau, lmd1, lmd2, t1)^2 *
    pwe_lambda(t, lmd1, lmd2, t1) /
    (pwe_S(t, lmd1, lmd2, t1) * Gfun(t))
}

# Asymptotic variance of one-arm RMST(tau) under censoring survival Gfun,
# divided by n. extra_bp lets the caller flag a kink in G (e.g. t = T - accrual).
rmst_var_arm_G <- function(lmd1, lmd2, t1, tau, n, Gfun, extra_bp = NULL) {
  bps <- c(0, t1, extra_bp, tau)
  bps <- sort(unique(bps[bps >= 0 & bps <= tau]))
  total <- 0
  for (i in seq_len(length(bps) - 1)) {
    total <- total +
      integrate(
        var_integrand_G,
        lower = bps[i],
        upper = bps[i + 1],
        lmd1 = lmd1,
        lmd2 = lmd2,
        t1 = t1,
        tau = tau,
        Gfun = Gfun,
        rel.tol = 1e-9
      )$value
  }
  total / n
}

# Var(delta_hat(tau)) = Var_active + Var_control under Gfun.
var_delta_G <- function(
  lmd0,
  hr1,
  hr2,
  t1,
  tau,
  na,
  nc,
  Gfun,
  extra_bp = NULL
) {
  va <- rmst_var_arm_G(lmd0 * hr1, lmd0 * hr2, t1, tau, na, Gfun, extra_bp)
  vc <- rmst_var_arm_G(lmd0, lmd0, t1, tau, nc, Gfun, extra_bp)
  va + vc
}

# Cross-tau covariance integrand q(t,tau_a) q(t,tau_b) lambda / (S G), and the
# 2x2 covariance matrix of (delta_hat(tau1), delta_hat(tau2)) under Gfun.
cov_integrand_G <- function(t, lmd1, lmd2, t1, tau_a, tau_b, Gfun) {
  q_pwe(t, tau_a, lmd1, lmd2, t1) *
    q_pwe(t, tau_b, lmd1, lmd2, t1) *
    pwe_lambda(t, lmd1, lmd2, t1) /
    (pwe_S(t, lmd1, lmd2, t1) * Gfun(t))
}

rmst_cov_arm_G <- function(lmd1, lmd2, t1, tau_a, tau_b, n, Gfun,
                           extra_bp = NULL) {
  up <- min(tau_a, tau_b)
  bps <- sort(unique(c(0, t1, extra_bp, up)))
  bps <- bps[bps >= 0 & bps <= up]
  total <- 0
  for (i in seq_len(length(bps) - 1)) {
    total <- total + integrate(
      cov_integrand_G,
      lower = bps[i], upper = bps[i + 1],
      lmd1 = lmd1, lmd2 = lmd2, t1 = t1,
      tau_a = tau_a, tau_b = tau_b, Gfun = Gfun,
      rel.tol = 1e-9
    )$value
  }
  total / n
}

cov_delta_G <- function(lmd0, hr1, hr2, t1, taus, na, nc, Gfun,
                        extra_bp = NULL) {
  V <- matrix(0, 2, 2)
  for (a in 1:2) {
    for (b in a:2) {
      V[a, b] <- V[b, a] <-
        rmst_cov_arm_G(lmd0 * hr1, lmd0 * hr2, t1, taus[a], taus[b], na,
                       Gfun, extra_bp) +
        rmst_cov_arm_G(lmd0, lmd0, t1, taus[a], taus[b], nc, Gfun, extra_bp)
    }
  }
  V
}

# Accrual-induced censoring survival at calendar time T_cal:
#   G(t) = P(T_cal - enroll > t) with enroll ~ Uniform(0, accrual),
#        = min(max((T_cal - t)/accrual, 0), 1),
# optionally thinned by exponential dropout exp(-lmdc t).
G_accrual <- function(T_cal, accrual, lmdc = 0) {
  force(T_cal)
  force(accrual)
  force(lmdc)
  function(t) {
    admin <- pmin(pmax((T_cal - t) / accrual, 0), 1)
    admin * exp(-lmdc * t)
  }
}

# True RMST information fraction f(tau) = Var_final(tau) / Var_interim(tau).
compute_f <- function(
  lmd0,
  hr1,
  hr2,
  t1,
  tau,
  na,
  nc,
  T_int,
  T_final,
  accrual
) {
  G_fin <- G_accrual(T_final, accrual, lmdc)
  G_int <- G_accrual(T_int, accrual, lmdc)
  v_fin <- var_delta_G(
    lmd0,
    hr1,
    hr2,
    t1,
    tau,
    na,
    nc,
    G_fin,
    extra_bp = T_final - accrual
  )
  v_int <- var_delta_G(
    lmd0,
    hr1,
    hr2,
    t1,
    tau,
    na,
    nc,
    G_int,
    extra_bp = T_int - accrual
  )
  v_fin / v_int
}

################################################################################
# Data generation with staggered accrual
################################################################################
dataGen <- function(lmd0, hr1, hr2, t1, na, nc, accrual) {
  treat <- rep(c(0, 1), c(nc, na))
  ti_trt <- rpwexp(na, rate = lmd0 * c(hr1, hr2), breakpoint = t1)
  ti_con <- rexp(nc, lmd0)
  ti <- c(ti_con, ti_trt)
  enroll <- runif(na + nc, 0, accrual)
  dropout <- rexp(na + nc, lmdc) # independent dropout, study time
  data.frame(group = treat, eventT = ti, enroll = enroll, dropout = dropout)
}

# Snapshot of the trial at calendar time T_cal: keep enrolled patients, and
# censor each one at the earlier of dropout and available follow-up (T - enroll).
snapshot_at <- function(dat, T_cal) {
  d <- dat[dat$enroll <= T_cal, ]
  cens <- pmin(T_cal - d$enroll, d$dropout)
  status <- as.integer(d$eventT <= cens)
  time <- pmin(d$eventT, cens)
  data.frame(group = d$group, event = status, eventT = time)
}

################################################################################
# Single simulation run (calendar-time interim and final)
################################################################################
run_sim_gsd_multi <- function(
  lmd0,
  hr1,
  hr2,
  t1,
  na,
  nc,
  accrual,
  tau1,
  tau2,
  T_int,
  T_final,
  u_11,
  u_21,
  u_12,
  u_22
) {
  dat <- dataGen(lmd0, hr1, hr2, t1, na, nc, accrual)
  dat_interim <- snapshot_at(dat, T_int)
  dat_final <- snapshot_at(dat, T_final)

  get_Z <- function(analysis_data, tau_val) {
    # Need follow-up to tau in BOTH arms for the RMST at tau to be estimable.
    arm_max <- tapply(analysis_data$eventT, analysis_data$group, max)
    if (length(arm_max) < 2 || any(arm_max < tau_val)) {
      return(-Inf)
    }
    res <- tryCatch(
      rmst2(
        time = analysis_data$eventT,
        status = analysis_data$event,
        arm = analysis_data$group,
        tau = tau_val
      ),
      error = function(e) NULL
    )
    if (is.null(res)) {
      return(-Inf)
    }
    res_table <- res$unadjusted.result
    row_idx <- grep("RMST", rownames(res_table))
    if (length(row_idx) == 0) {
      return(-Inf)
    }
    est <- res_table[row_idx[1], "Est."]
    p <- res_table[row_idx[1], "p"]
    sign(est) * qnorm(1 - p / 2)
  }

  Z_11 <- get_Z(dat_interim, tau1)
  Z_21 <- get_Z(dat_final, tau1)
  Z_12 <- get_Z(dat_interim, tau2)
  Z_22 <- get_Z(dat_final, tau2)

  # Strategy A: stage-wise hierarchical
  H01_interim <- Z_11 > u_11
  H01_final <- (!H01_interim) && (Z_21 > u_21)
  reject_H01 <- H01_interim || H01_final

  H02_interim_A <- H01_interim && (Z_12 > u_12)
  H02_final_A <- (!H01_interim) && (Z_21 > u_21) && (Z_22 > u_22)
  reject_H02_A <- H02_interim_A || H02_final_A

  # Strategy B: overall hierarchical
  H02_additional_B <- H01_interim && (!H02_interim_A) && (Z_22 > u_22)
  reject_H02_B <- reject_H02_A || H02_additional_B

  list(
    reject_H01 = as.integer(reject_H01),
    reject_H02_A = as.integer(reject_H02_A),
    reject_H02_B = as.integer(reject_H02_B),
    H01_interim = as.integer(H01_interim),
    H01_final = as.integer(H01_final)
  )
}

################################################################################
# Theoretical power calculation (uses per-scenario f1, f2 = true variance ratio)
################################################################################
calc_theo_power_multi <- function(
  lmd0,
  hr1,
  hr2,
  t1,
  tau1,
  tau2,
  na,
  nc,
  f1,
  f2,
  alpha,
  rho_int
) {
  res <- gsd_multi_rmst_stagewise(
    lmd0 = lmd0,
    lmd1 = lmd0 * hr1,
    lmd2 = lmd0 * hr2,
    # Final analysis at saturation: administrative factor == 1 on [0, tau2],
    # so the final censoring is dropout only, G(t) = exp(-lmdc t).
    lmdc = lmdc,
    t1 = t1,
    tau1 = tau1,
    tau2 = tau2,
    n_final = na + nc,
    r = 1,
    f1 = f1,
    f2 = f2,
    alpha = alpha,
    rho_int = rho_int
  )

  bounds <- res$bounds
  corr <- res$corr_matrix
  mean_vec <- res$mean_vector

  # H01 power (primary)
  p_H01_interim <- 1 - pnorm(bounds$u_11 - mean_vec[1])
  p_H01_final <- pmvnorm(
    lower = c(-Inf, bounds$u_21),
    upper = c(bounds$u_11, Inf),
    mean = mean_vec[1:2],
    sigma = corr[1:2, 1:2]
  )[1]
  power_H01 <- p_H01_interim + p_H01_final

  # R_a(H02) - Strategy A
  p1 <- pmvnorm(
    lower = c(bounds$u_11, bounds$u_12),
    upper = c(Inf, Inf),
    mean = mean_vec[c(1, 3)],
    sigma = corr[c(1, 3), c(1, 3)]
  )[1]
  p2 <- pmvnorm(
    lower = c(-Inf, bounds$u_21, bounds$u_22),
    upper = c(bounds$u_11, Inf, Inf),
    mean = mean_vec[c(1, 2, 4)],
    sigma = corr[c(1, 2, 4), c(1, 2, 4)]
  )[1]
  power_H02_A <- p1 + p2

  # R_b(H02) - Strategy B
  p3 <- pmvnorm(
    lower = c(bounds$u_11, -Inf, bounds$u_22),
    upper = c(Inf, bounds$u_12, Inf),
    mean = mean_vec[c(1, 3, 4)],
    sigma = corr[c(1, 3, 4), c(1, 3, 4)]
  )[1]
  power_H02_B <- power_H02_A + p3

  list(
    power_H01 = power_H01,
    power_H01_interim = p_H01_interim,
    power_H01_final = p_H01_final,
    power_H02_A = power_H02_A,
    power_H02_B = power_H02_B,
    rho = res$rho,
    rho_int = res$rho_int
  )
}

################################################################################
# One scenario: true f's at the fixed calendar interim, then sim vs theory
################################################################################
run_scenario <- function(hr1, hr2, t1, tau1, tau2, T_final, scenario, hr_var,
                         cell, nsim = Nsim) {
  set.seed(seed_base + cell)
  # True RMST information fractions under the accrual-induced censoring.
  f1 <- compute_f(lmd0, hr1, hr2, t1, tau1, na, nc, T_int, T_final, accrual)
  f2 <- compute_f(lmd0, hr1, hr2, t1, tau2, na, nc, T_int, T_final, accrual)
  # Interim cross-tau correlation under the interim censoring distribution.
  V1_theo <- cov_delta_G(lmd0, hr1, hr2, t1, c(tau1, tau2), na, nc,
                         G_accrual(T_int, accrual, lmdc),
                         extra_bp = T_int - accrual)
  rho_int <- V1_theo[1, 2] / sqrt(V1_theo[1, 1] * V1_theo[2, 2])
  # Guard against the degenerate endpoints of gsDesign's timing.
  f1 <- min(max(f1, 0.01), 0.99)
  f2 <- min(max(f2, 0.01), 0.99)

  # Per-scenario O'Brien-Fleming boundaries on the realized information.
  gs1 <- gsDesign(
    k = 2,
    test.type = 1,
    alpha = alpha,
    timing = c(f1, 1),
    sfu = "OF"
  )
  gs2 <- gsDesign(
    k = 2,
    test.type = 1,
    alpha = alpha,
    timing = c(f2, 1),
    sfu = "OF"
  )
  u_11 <- gs1$upper$bound[1]
  u_21 <- gs1$upper$bound[2]
  u_12 <- gs2$upper$bound[1]
  u_22 <- gs2$upper$bound[2]

  results <- lapply(seq_len(nsim), function(i) {
    run_sim_gsd_multi(
      lmd0,
      hr1,
      hr2,
      t1,
      na,
      nc,
      accrual,
      tau1,
      tau2,
      T_int,
      T_final,
      u_11,
      u_21,
      u_12,
      u_22
    )
  })

  sim_H01 <- mean(sapply(results, `[[`, "reject_H01"))
  sim_H01_interim <- mean(sapply(results, `[[`, "H01_interim"))
  sim_H01_final <- mean(sapply(results, `[[`, "H01_final"))
  sim_H02_A <- mean(sapply(results, `[[`, "reject_H02_A"))
  sim_H02_B <- mean(sapply(results, `[[`, "reject_H02_B"))

  # Theoretical power (same realized f1, f2)
  theo <- calc_theo_power_multi(
    lmd0,
    hr1,
    hr2,
    t1,
    tau1,
    tau2,
    na,
    nc,
    f1,
    f2,
    alpha,
    rho_int
  )
  theo_1rho <- calc_theo_power_multi(
    lmd0, hr1, hr2, t1, tau1, tau2, na, nc, f1, f2, alpha,
    rho_int = theo$rho
  )

  data.frame(
    hr1 = hr1,
    hr2 = hr2,
    # `hr` is the HR that varies within the scenario (plotting x-axis)
    hr = if (hr_var == "hr1") hr1 else hr2,
    t1 = t1,
    tau1 = tau1,
    tau2 = tau2,
    scenario = scenario,
    T_int = T_int,
    T_final = T_final,
    f1 = f1,
    f2 = f2,
    sim_H01 = sim_H01,
    sim_H01_interim = sim_H01_interim,
    sim_H01_final = sim_H01_final,
    sim_H02_A = sim_H02_A,
    sim_H02_B = sim_H02_B,
    theo_H01 = theo$power_H01,
    theo_H01_interim = theo$power_H01_interim,
    theo_H01_final = theo$power_H01_final,
    theo_H02_A = theo$power_H02_A,
    theo_H02_B = theo$power_H02_B,
    theo_H02_A_1rho = theo_1rho$power_H02_A,
    theo_H02_B_1rho = theo_1rho$power_H02_B,
    rho = theo$rho,
    rho_int = theo$rho_int,
    nsim = nsim
  )
}

################################################################################
# Parallel cluster (PSOCK -- avoids fork/Accelerate crashes on macOS)
################################################################################
n_cores <- 8
cl <- makePSOCKcluster(n_cores, setup_strategy = "sequential")
clusterEvalQ(cl, {
  library(gsDesign)
  library(survRM2)
  library(PWEXP)
  library(mvtnorm)
  source("gsdTheoretical.R")
})

clusterExport(
  cl,
  varlist = c(
    "lmd0",
    "lmdc",
    "seed_base",
    "Nsim_partial_null",
    "na",
    "nc",
    "n_final",
    "Nsim",
    "alpha",
    "accrual",
    "T_int",
    "param_grid",
    "pwe_S",
    "pwe_lambda",
    "q_pwe",
    "var_integrand_G",
    "rmst_var_arm_G",
    "var_delta_G",
    "cov_integrand_G",
    "rmst_cov_arm_G",
    "cov_delta_G",
    "G_accrual",
    "compute_f",
    "dataGen",
    "snapshot_at",
    "run_sim_gsd_multi",
    "calc_theo_power_multi",
    "run_scenario"
  )
)

results_list <- pblapply(
  1:nrow(param_grid),
  function(i) {
    row <- param_grid[i, ]
    run_scenario(
      row$hr1,
      row$hr2,
      row$t1,
      row$tau1,
      row$tau2,
      row$T_final,
      row$scenario,
      row$hr_var,
      row$cell,
      nsim = if (row$scenario == "S3_partial_null") Nsim_partial_null else Nsim
    )
  },
  cl = cl
)

results_df <- bind_rows(results_list)

print(results_df)

saveRDS(results_df, "res/results_gsd_multi_rmst_accrual.rds")
write.csv(
  results_df,
  "res/results_gsd_multi_rmst_accrual.csv",
  row.names = FALSE
)

stopCluster(cl)
