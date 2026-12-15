################################################################################
# Simulation: ACCRUAL MISSPECIFICATION in the GSD for multiple RMST
# (manuscript section "Non-uniform accrual"; answers the sensitivity finding of
# Li et al. 2025, Table 3, for the present design).
#
# The design-stage information fractions f_k are variance ratios computed under
# UNIFORM accrual (eq. Gaccrual). If the realized accrual is not uniform, the
# design f_k are wrong, the O'Brien-Fleming boundaries derived from them spend
# alpha at the wrong information times, and the type I error drifts -- the
# mechanism behind the empirical alpha inflation Li et al. report for GS-RMST
# monitored on planned information under gradually increasing accrual.
#
# This study generates trials under three accrual patterns on (0, accrual),
#
#   uniform     F_e(s) = s/A                  (the design assumption),
#   increasing  F_e(s) = (s/A)^2              (ramp-up, late-heavy; Li et al.'s
#                                              "gradually increasing" pattern),
#   decreasing  F_e(s) = 1 - (1 - s/A)^2      (front-loaded),
#
# and analyzes every replicate TWICE, holding data, Z statistics (Greenwood
# plug-in), interim calendar time and spending family fixed:
#
#   1. DESIGN-f analysis: boundaries fixed at the design stage from the
#      uniform-accrual f_k -- the trial is monitored on planned information.
#   2. ESTIMATED-f analysis: the analysis-stage procedure of
#      sim_gsd_estimation_accrual.R. The interim boundary is the OF boundary at
#      the projected fstar_k = V2*_kk / Vhat1_kk (Vhat1 the Greenwood plug-in on
#      the interim snapshot, V2* the projected final covariance), and the final
#      boundary exhausts alpha with the OBSERVED fobs_k = Vhat2_kk / Vhat1_kk.
#
# V2* and the design f_k are projected from the DESIGN alternative
# (S1: hr1 = 0.7, t1 = 12; S2: hr2 = 0.7, t1 = 6) under uniform accrual, not
# from the true hazards of each cell. At T_final = accrual + tau2 the
# administrative factor is 1 on [0, tau2] for every pattern on (0, A), so the
# final censoring is dropout only, whatever the accrual pattern.
#
# Two theoretical references per cell, both under the TRUE f_k of the realized
# accrual (computed analytically from the accrual-induced censoring survival
# G_T(t) = F_e(T - t), eq. Gaccrual generalized to the pattern's CDF):
#
#   theo_true_*   : boundaries recalibrated from the true f_k -- what a
#                   correctly monitored trial achieves; the estimated-f
#                   simulation should match this.
#   theo_design_* : the DESIGN-f boundaries evaluated under the true joint
#                   distribution -- the predicted operating characteristics of
#                   the misspecified analysis; the design-f simulation should
#                   match this, so the alpha drift is itself analytic.
#
# Design (as in sim_gsd_estimation_accrual.R): exponential control with median
# 12; two-piece exponential active arm; na = nc = 350; accrual = 72 months;
# interim at T_int = 54; final at T_final = accrual + tau2; one-sided
# alpha = 0.025; hierarchical strategies A and B for H02. One changepoint per
# scenario (the middle of the usual grid): S1 t1 = 12, tau = (12, 24), hr1
# varies; S2 t1 = 6, tau = (24, 36), hr2 varies. hr in {0.4, 0.6, 0.8, 1.0},
# with hr = 1 giving the empirical type I error.
#
# Independent dropout 10% per year (data and analytic quantities). Theory uses
# the interim cross-tau rho under each pattern; per-cell seeds.
#
# One-rho simplification: theo_true_H02_{A,B}_1rho use rho_int := rho_fin (the
# pattern-free final correlation) in all four cross-tau entries. Boundaries do
# not involve rho, so the simulated columns are unchanged.
#
# NOTE: check the number of threads on your device and adjust n_cores.
################################################################################
rm(list = ls())

library(tidyverse)
library(gsDesign)
library(pbapply)
library(mvtnorm)
library(PWEXP)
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
Nsim <- 100000 # 10x the other GSD studies: the predicted alpha drift is only
               # ~0.2 percentage points at the null (SE ~ 0.05pp at this Nsim)

seed_base <- 20261007

alpha <- 0.025 # one-sided

# Independent dropout, 10% per year, in both arms.
lmdc <- -log(0.9) / 12

accrual <- 72 # months of staggered enrollment (design assumes uniform)
T_int <- 54 # interim calendar time, inside (tau2, accrual + tau1)

# Accrual patterns: CDF of the enrollment time on (0, accrual), and the
# corresponding sampler. "uniform" is the design assumption.
accrual_cdf <- list(
  uniform = function(x) pmin(pmax(x / accrual, 0), 1),
  increasing = function(x) pmin(pmax(x / accrual, 0), 1)^2,
  decreasing = function(x) 1 - (1 - pmin(pmax(x / accrual, 0), 1))^2
)
accrual_sampler <- list(
  uniform = function(n) runif(n, 0, accrual),
  increasing = function(n) accrual * sqrt(runif(n)),
  decreasing = function(n) accrual * (1 - sqrt(runif(n)))
)
shapes <- names(accrual_cdf)

# Scenario grid: one changepoint per scenario (middle of the grids used in
# sim_gsd_multi_rmst_accrual.R), hr sweep ending at the null.
vhr <- c(0.4, 0.6, 0.8, 1.0)

param_grid <- bind_rows(
  expand.grid(
    hr1 = vhr, hr2 = 1, shape = shapes, stringsAsFactors = FALSE
  ) %>%
    mutate(
      t1 = 12, tau1 = 12, tau2 = 24,
      T_final = accrual + 24,
      scenario = "S1_hr1_varies", hr_var = "hr1"
    ),
  expand.grid(
    hr1 = 1, hr2 = vhr, shape = shapes, stringsAsFactors = FALSE
  ) %>%
    mutate(
      t1 = 6, tau1 = 24, tau2 = 36,
      T_final = accrual + 36,
      scenario = "S2_hr2_varies", hr_var = "hr2"
    )
) %>%
  mutate(cell = row_number())

# Design alternative per family (the protocol's assumptions).
design_alt <- list(
  S1_hr1_varies = list(hr1 = 0.7, hr2 = 1, t1 = 12),
  S2_hr2_varies = list(hr1 = 1, hr2 = 0.7, t1 = 6)
)

# tau2 < T_int < accrual + tau1 in every scenario.
stopifnot(
  all(T_int > param_grid$tau2),
  all(T_int < accrual + param_grid$tau1)
)

################################################################################
# Greenwood-type plug-in estimator (identical to sim_gsd_estimation_accrual.R)
################################################################################
rmst_arm_greenwood <- function(time, status, taus) {
  n <- length(time)
  ts <- sort(time)
  evt <- sort(unique(time[status == 1]))
  K <- length(taus)
  estimable <- taus <= ts[n]
  if (length(evt) == 0) { # no events: KM == 1, zero variance
    est <- ifelse(estimable, taus, NA)
    covm <- matrix(0, K, K)
    covm[!estimable, ] <- NA
    covm[, !estimable] <- NA
    return(list(est = est, cov = covm))
  }
  d <- tabulate(match(time[status == 1], evt), nbins = length(evt))
  r <- n - findInterval(evt, ts, left.open = TRUE) # at risk just before evt_j
  surv <- cumprod(1 - d / r) # KM just after evt_j
  E <- length(evt)
  A_evt <- cumsum(c(evt[1], diff(evt) * surv[-E]))
  area_to <- function(x) { # int_0^x Shat(u) du, vectorized
    j <- findInterval(x, evt)
    jj <- pmax(j, 1)
    ifelse(j == 0, x, A_evt[jj] + surv[jj] * (x - evt[jj]))
  }
  est <- ifelse(estimable, area_to(taus), NA)
  w <- ifelse(r > d, d / (r * (r - d)), 0) # Greenwood weight (0 if KM hits 0)
  qhat <- matrix(0, E, K)
  for (k in seq_len(K)) {
    if (!estimable[k]) next
    qhat[, k] <- pmax(area_to(taus[k]) - A_evt, 0) * (evt < taus[k])
  }
  covm <- t(qhat) %*% (w * qhat)
  covm[!estimable, ] <- NA
  covm[, !estimable] <- NA
  list(est = est, cov = covm)
}

rmst_diff_greenwood <- function(snap, taus) {
  ra <- rmst_arm_greenwood(
    snap$eventT[snap$group == 1], snap$event[snap$group == 1], taus
  )
  rc <- rmst_arm_greenwood(
    snap$eventT[snap$group == 0], snap$event[snap$group == 0], taus
  )
  list(delta = ra$est - rc$est, cov = ra$cov + rc$cov)
}

################################################################################
# Analytic PWE cross-tau covariance under a general censoring survival G(t)
# (identical to sim_gsd_estimation_accrual.R)
################################################################################
pwe_S <- function(t, lmd1, lmd2, t1) {
  ifelse(t <= t1, exp(-lmd1 * t), exp(-lmd1 * t1 - lmd2 * (t - t1)))
}

pwe_lambda <- function(t, lmd1, lmd2, t1) ifelse(t <= t1, lmd1, lmd2)

q_pwe <- function(t, tau, lmd1, lmd2, t1) {
  te <- min(t1, tau)
  piece1 <- (exp(-lmd1 * t) - exp(-lmd1 * te)) / lmd1
  piece2 <- if (tau > t1) {
    exp(-lmd1 * t1) * (1 - exp(-lmd2 * (tau - t1))) / lmd2
  } else {
    0
  }
  q_low <- piece1 + piece2
  q_high <- if (tau > t1) {
    exp(-lmd1 * t1 - lmd2 * (t - t1)) * (1 - exp(-lmd2 * (tau - t))) / lmd2
  } else {
    0
  }
  ifelse(t <= t1, pmax(q_low, 0), q_high)
}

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
  K <- length(taus)
  V <- matrix(0, K, K)
  for (a in 1:K) {
    for (b in a:K) {
      va <- rmst_cov_arm_G(
        lmd0 * hr1, lmd0 * hr2, t1, taus[a], taus[b], na, Gfun, extra_bp
      )
      vc <- rmst_cov_arm_G(
        lmd0, lmd0, t1, taus[a], taus[b], nc, Gfun, extra_bp
      )
      V[a, b] <- V[b, a] <- va + vc
    }
  }
  V
}

# Accrual-induced censoring survival at a calendar-time snapshot, for a general
# enrollment CDF F_e: G_T(t) = P(T - e > t) = F_e(T - t) (no dropout here).
G_accrual_shape <- function(T_cal, Fe) {
  force(T_cal)
  force(Fe)
  function(t) Fe(T_cal - t) * exp(-lmdc * t)
}

################################################################################
# True-OF boundary family (identical to sim_gsd_estimation_accrual.R):
# u1 = C(f)/sqrt(f), u2 = C(f), the family gsDesign(k = 2, test.type = 1,
# sfu = "OF") produces. C(f) precomputed on a grid and interpolated.
################################################################################
of_C <- function(f, alpha) {
  uniroot(
    function(C) {
      1 - pmvnorm(
        upper = c(C / sqrt(f), C),
        corr = matrix(c(1, sqrt(f), sqrt(f), 1), 2),
        algorithm = GenzBretz(abseps = 1e-8, maxpts = 100000)
      )[1] - alpha
    },
    interval = c(qnorm(1 - alpha), 5), tol = 1e-8
  )$root
}
f_lo <- 0.30
f_hi <- 0.9995
f_grid <- seq(f_lo, f_hi, length.out = 400)
C_of_f <- approxfun(f_grid, vapply(f_grid, of_C, numeric(1), alpha = alpha),
                    rule = 2)

of_bounds <- function(f1, f2) {
  C1 <- C_of_f(f1)
  C2 <- C_of_f(f2)
  list(u_11 = C1 / sqrt(f1), u_21 = C1, u_12 = C2 / sqrt(f2), u_22 = C2)
}

# Final boundary given the interim boundary u1 and the observed fraction fobs
# (identical to sim_gsd_estimation_accrual.R).
final_bound <- function(u1, fobs) {
  alpha1 <- 1 - pnorm(u1)
  r <- sqrt(fobs)
  R <- matrix(c(1, r, r, 1), 2)
  g <- function(u2) {
    pnorm(u1) - pmvnorm(upper = c(u1, u2), corr = R,
                        algorithm = TVPACK(abseps = 1e-10))[1] -
      (alpha - alpha1)
  }
  uniroot(g, c(qnorm(1 - alpha) - 1, 6), tol = 1e-7)$root
}

################################################################################
# Data generation under an accrual pattern, and calendar-time snapshots
################################################################################
dataGen <- function(lmd0, hr1, hr2, t1, na, nc, sampler) {
  treat <- rep(c(0, 1), c(nc, na))
  ti_trt <- rpwexp(na, rate = lmd0 * c(hr1, hr2), breakpoint = t1)
  ti_con <- rexp(nc, lmd0)
  ti <- c(ti_con, ti_trt)
  enroll <- sampler(na + nc)
  dropout <- rexp(na + nc, lmdc) # independent dropout, study time
  data.frame(group = treat, eventT = ti, enroll = enroll, dropout = dropout)
}

snapshot_at <- function(dat, T_cal) {
  d <- dat[dat$enroll <= T_cal, ]
  cens <- pmin(T_cal - d$enroll, d$dropout)
  data.frame(
    group = d$group,
    event = as.integer(d$eventT <= cens),
    eventT = pmin(d$eventT, cens)
  )
}

################################################################################
# Single replicate: the SAME data and Z statistics analyzed with (1) the fixed
# design-f boundaries and (2) per-replicate boundaries from estimated fhat_k
################################################################################
run_sim_one <- function(hr1, hr2, t1, taus, T_final, sampler, V2_star,
                        bounds_design, f1_design, f2_design) {
  dat <- dataGen(lmd0, hr1, hr2, t1, na, nc, sampler)
  g1 <- rmst_diff_greenwood(snapshot_at(dat, T_int), taus)
  g2 <- rmst_diff_greenwood(snapshot_at(dat, T_final), taus)
  V1 <- g1$cov
  V2 <- g2$cov

  # Plug-in Z statistics (delta_hat / Greenwood SE); -Inf if not estimable.
  zval <- function(delta, v) {
    ifelse(is.na(delta) | is.na(v) | v <= 0, -Inf, delta / sqrt(v))
  }
  Z_11 <- zval(g1$delta[1], V1[1, 1])
  Z_12 <- zval(g1$delta[2], V1[2, 2])
  Z_21 <- zval(g2$delta[1], V2[1, 1])
  Z_22 <- zval(g2$delta[2], V2[2, 2])

  # Both hierarchical strategies for one boundary set.
  decide <- function(b) {
    H01_interim <- Z_11 > b$u_11
    H01_final <- (!H01_interim) && (Z_21 > b$u_21)
    reject_H01 <- H01_interim || H01_final
    H02_interim_A <- H01_interim && (Z_12 > b$u_12)
    H02_final_A <- (!H01_interim) && (Z_21 > b$u_21) && (Z_22 > b$u_22)
    reject_H02_A <- H02_interim_A || H02_final_A
    H02_additional_B <- H01_interim && (!H02_interim_A) && (Z_22 > b$u_22)
    c(
      H01 = as.integer(reject_H01),
      H02_A = as.integer(reject_H02_A),
      H02_B = as.integer(reject_H02_A || H02_additional_B)
    )
  }

  # (1) Design-f analysis: fixed uniform-accrual boundaries.
  dec_design <- decide(bounds_design)

  # (2) Estimated-f analysis (as in sim_gsd_estimation_accrual.R): interim
  # boundary = OF boundary at the projected fstar_k = V2*_kk / Vhat1_kk; final
  # boundary exhausts alpha with the observed fobs_k = Vhat2_kk / Vhat1_kk.
  f1_raw <- V2_star[1, 1] / V1[1, 1]
  f2_raw <- V2_star[2, 2] / V1[2, 2]
  f1_star <- if (is.na(f1_raw)) f1_design else min(max(f1_raw, f_lo), f_hi)
  f2_star <- if (is.na(f2_raw)) f2_design else min(max(f2_raw, f_lo), f_hi)
  M <- V1 - V2
  psd_ok <- !anyNA(M) && M[1, 1] >= 0 && M[2, 2] >= 0 &&
    (M[1, 1] * M[2, 2] - M[1, 2]^2) >= -1e-12
  f1_obs <- V2[1, 1] / V1[1, 1]
  f2_obs <- V2[2, 2] / V1[2, 2]
  f1_use <- if (is.na(f1_obs)) f1_star else min(max(f1_obs, f_lo), f_hi)
  f2_use <- if (is.na(f2_obs)) f2_star else min(max(f2_obs, f_lo), f_hi)
  b_est <- list(u_11 = C_of_f(f1_star) / sqrt(f1_star),
                u_12 = C_of_f(f2_star) / sqrt(f2_star))
  b_est$u_21 <- final_bound(b_est$u_11, f1_use)
  b_est$u_22 <- final_bound(b_est$u_12, f2_use)
  dec_est <- decide(b_est)

  c(
    design_H01 = dec_design[["H01"]],
    design_H02_A = dec_design[["H02_A"]],
    design_H02_B = dec_design[["H02_B"]],
    est_H01 = dec_est[["H01"]],
    est_H02_A = dec_est[["H02_A"]],
    est_H02_B = dec_est[["H02_B"]],
    f1_raw = f1_raw,
    f2_raw = f2_raw,
    f1_obs = f1_obs,
    f2_obs = f2_obs,
    psd_viol = as.integer(!psd_ok)
  )
}

################################################################################
# Theoretical rejection probabilities for GIVEN boundaries under the joint
# distribution with the TRUE f1, f2 (mean vector and correlation from
# gsd_multi_rmst_stagewise, which computes the saturated final variances)
################################################################################
calc_theo_power_bounds <- function(lmd0, hr1, hr2, t1, tau1, tau2, na, nc,
                                   f1, f2, alpha, rho_int, bounds = NULL) {
  res <- gsd_multi_rmst_stagewise(
    lmd0 = lmd0,
    lmd1 = lmd0 * hr1,
    lmd2 = lmd0 * hr2,
    # Final analysis at saturation: censoring is dropout only on [0, tau2].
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

  # Default: the boundaries calibrated from (f1, f2) themselves; a design-f
  # boundary set evaluated under the true (f1, f2) is passed explicitly.
  if (is.null(bounds)) bounds <- res$bounds
  corr <- res$corr_matrix
  mean_vec <- res$mean_vector

  p_H01_interim <- 1 - pnorm(bounds$u_11 - mean_vec[1])
  p_H01_final <- pmvnorm(
    lower = c(-Inf, bounds$u_21),
    upper = c(bounds$u_11, Inf),
    mean = mean_vec[1:2],
    sigma = corr[1:2, 1:2]
  )[1]
  power_H01 <- p_H01_interim + p_H01_final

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

  p3 <- pmvnorm(
    lower = c(bounds$u_11, -Inf, bounds$u_22),
    upper = c(Inf, bounds$u_12, Inf),
    mean = mean_vec[c(1, 3, 4)],
    sigma = corr[c(1, 3, 4), c(1, 3, 4)]
  )[1]
  power_H02_B <- power_H02_A + p3

  list(
    power_H01 = power_H01,
    power_H02_A = power_H02_A,
    power_H02_B = power_H02_B,
    rho = res$rho
  )
}

################################################################################
# One scenario cell: accrual pattern x (hr, t1, taus)
################################################################################
run_scenario <- function(hr1, hr2, t1, tau1, tau2, T_final, shape,
                         scenario, hr_var, cell) {
  set.seed(seed_base + cell)
  taus <- c(tau1, tau2)
  Fe_true <- accrual_cdf[[shape]]
  Fe_unif <- accrual_cdf[["uniform"]]
  sampler <- accrual_sampler[[shape]]

  # TRUTH of the cell: interim covariance under the realized accrual pattern
  # and the (saturated, pattern-free) final covariance.
  V1_true <- cov_delta_G(
    lmd0, hr1, hr2, t1, taus, na, nc,
    G_accrual_shape(T_int, Fe_true), extra_bp = T_int - accrual
  )
  V2 <- cov_delta_G(
    lmd0, hr1, hr2, t1, taus, na, nc,
    G_accrual_shape(T_final, Fe_true), extra_bp = T_final - accrual
  )

  # DESIGN: projected V2* and design f_k under the design alternative and
  # uniform accrual -- what the protocol would state.
  da <- design_alt[[scenario]]
  V1_design <- cov_delta_G(
    lmd0, da$hr1, da$hr2, da$t1, taus, na, nc,
    G_accrual_shape(T_int, Fe_unif), extra_bp = T_int - accrual
  )
  V2_star <- cov_delta_G(
    lmd0, da$hr1, da$hr2, da$t1, taus, na, nc,
    G_accrual_shape(T_final, Fe_unif), extra_bp = T_final - accrual
  )

  clampf <- function(f) min(max(f, 0.01), 0.99)
  f1_design <- clampf(V2_star[1, 1] / V1_design[1, 1])
  f2_design <- clampf(V2_star[2, 2] / V1_design[2, 2])
  f1_true <- clampf(V2[1, 1] / V1_true[1, 1])
  f2_true <- clampf(V2[2, 2] / V1_true[2, 2])
  rho_int_true <- V1_true[1, 2] / sqrt(V1_true[1, 1] * V1_true[2, 2])

  bounds_design <- of_bounds(f1_design, f2_design)

  res <- vapply(
    1:Nsim,
    function(i) {
      run_sim_one(
        hr1, hr2, t1, taus, T_final, sampler, V2_star,
        bounds_design, f1_design, f2_design
      )
    },
    numeric(11)
  )
  res <- t(res)

  # Correctly monitored trial (boundaries from the true f) and the design-f
  # boundaries under the true joint distribution (predicted misspecification).
  theo_true <- calc_theo_power_bounds(
    lmd0, hr1, hr2, t1, tau1, tau2, na, nc, f1_true, f2_true, alpha,
    rho_int = rho_int_true
  )
  rho_fin <- V2[1, 2] / sqrt(V2[1, 1] * V2[2, 2])
  theo_true_1rho <- calc_theo_power_bounds(
    lmd0, hr1, hr2, t1, tau1, tau2, na, nc, f1_true, f2_true, alpha,
    rho_int = rho_fin
  )
  theo_design <- calc_theo_power_bounds(
    lmd0, hr1, hr2, t1, tau1, tau2, na, nc, f1_true, f2_true, alpha,
    rho_int = rho_int_true, bounds = bounds_design
  )

  data.frame(
    hr1 = hr1,
    hr2 = hr2,
    hr = if (hr_var == "hr1") hr1 else hr2,
    t1 = t1,
    tau1 = tau1,
    tau2 = tau2,
    T_final = T_final,
    shape = shape,
    scenario = scenario,
    enrolled_frac_int = Fe_true(T_int),
    f1_design = f1_design,
    f2_design = f2_design,
    f1_true = f1_true,
    f2_true = f2_true,
    sim_design_H01 = mean(res[, "design_H01"]),
    sim_design_H02_A = mean(res[, "design_H02_A"]),
    sim_design_H02_B = mean(res[, "design_H02_B"]),
    sim_est_H01 = mean(res[, "est_H01"]),
    sim_est_H02_A = mean(res[, "est_H02_A"]),
    sim_est_H02_B = mean(res[, "est_H02_B"]),
    theo_true_H01 = theo_true$power_H01,
    theo_true_H02_A = theo_true$power_H02_A,
    theo_true_H02_B = theo_true$power_H02_B,
    theo_true_H02_A_1rho = theo_true_1rho$power_H02_A,
    theo_true_H02_B_1rho = theo_true_1rho$power_H02_B,
    rho_int = rho_int_true,
    rho_fin = rho_fin,
    theo_design_H01 = theo_design$power_H01,
    theo_design_H02_A = theo_design$power_H02_A,
    theo_design_H02_B = theo_design$power_H02_B,
    mean_f1_hat = mean(res[, "f1_raw"], na.rm = TRUE),
    mean_f2_hat = mean(res[, "f2_raw"], na.rm = TRUE),
    mean_f1_obs = mean(res[, "f1_obs"], na.rm = TRUE),
    mean_f2_obs = mean(res[, "f2_obs"], na.rm = TRUE),
    sd_f1_hat = sd(res[, "f1_raw"], na.rm = TRUE),
    sd_f2_hat = sd(res[, "f2_raw"], na.rm = TRUE),
    psd_viol_rate = mean(res[, "psd_viol"]),
    na_f2_rate = mean(is.na(res[, "f2_raw"]))
  )
}

################################################################################
# Parallel execution over the scenario grid
################################################################################
n_cores <- 8
cl <- makePSOCKcluster(n_cores, setup_strategy = "sequential")
clusterEvalQ(cl, {
  library(gsDesign)
  library(mvtnorm)
  library(PWEXP)
  source("gsdTheoretical.R")
})

clusterExport(cl, ls())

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
      row$shape,
      row$scenario,
      row$hr_var,
      row$cell
    )
  },
  cl = cl
)
stopCluster(cl)

results_df <- bind_rows(results_list)

print(results_df, digits = 4)

# Empirical type I error of H01 at the null (nominal alpha)
null_df <- results_df %>% filter(hr == 1)
print(
  null_df %>%
    select(scenario, shape, f1_design, f1_true,
           sim_design_H01, theo_design_H01, sim_est_H01, theo_true_H01),
  digits = 3
)

saveRDS(results_df, "res/results_gsd_accrual_misspec.rds")
write.csv(
  results_df,
  "res/results_gsd_accrual_misspec.csv",
  row.names = FALSE
)
