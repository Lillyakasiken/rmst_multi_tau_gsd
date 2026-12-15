################################################################################
# Simulation study: ANALYSIS-STAGE estimation of the joint RMST distribution
# (manuscript Section sec:gsdest).
#
# Re-runs the staggered-accrual GSD study of sim_gsd_multi_rmst_accrual.R with every
# DESIGN-STAGE ingredient replaced by its ANALYSIS-STAGE estimate, i.e., the
# trial is analyzed the way it would be in practice, without knowledge of the
# true f_k:
#
#   1. Z statistics are delta_hat / sqrt(Vhat) with the Greenwood-type plug-in
#      variance (eq. greenwood) instead of design variances.
#   2. The final covariance Vhat2* is projected ONCE per scenario family from
#      the design alternative (S1: hr1 = 0.7, t1 = 12; S2: hr2 = 0.7, t1 = 6),
#      under the design accrual and dropout, and is the same in every cell of
#      the family.
#   3. Interim: the projected fraction fstar_k = Vhat2*_kk / Vhat1_kk fixes the
#      alpha spent at the interim, alpha1 = 1 - Phi(C(fstar)/sqrt(fstar)), i.e.
#      the classical OF boundary u1 = C(fstar)/sqrt(fstar).
#   4. Final: the boundary u2 solves P(Z1 <= u1, Z2 > u2) = alpha - alpha1 with
#      the OBSERVED fraction fobs_k = Vhat2_kk / Vhat1_kk (eq. finalbound), so
#      the projection error moves alpha between the looks but cannot change the
#      total (information-based monitoring, Lan and DeMets).
#   5. PSD safeguard (eq. blockV): if Vhat1 - Vhat2 is not positive
#      semidefinite, the observed fraction is clamped to f_hi; the violation
#      frequency is recorded.
#
# The theoretical curves are computed with the TRUE variance-ratio f_k exactly
# as in sim_gsd_multi_rmst_accrual.R, so agreement demonstrates that
# analysis-stage estimation of the joint distribution reproduces the design
# operating characteristics. Per scenario the study also records the mean and
# SD of fhat_k and of the cross-tau correlation estimates rhohat (interim and
# final) for comparison with their analytic values.
#
# Design (identical to sim_gsd_multi_rmst_accrual.R): exponential control with
# median 12; two-piece exponential active arm; na = nc = 350; uniform accrual
# over 72 months; interim at 75% of accrual, T_int = 54, and final at
# T_final = 72 + tau2; one-sided alpha = 0.025; hierarchical strategies A and B
# for H02. Two scenario families are run: lambda1 differs
# (t1 = 4, 12, 20; tau = 12, 24) and lambda2 differs (t1 = 1, 6, 11;
# tau = 24, 36).
#
# Independent dropout 10% per year in the data and in all analytic
# quantities; theory curves use the interim cross-tau rho (rho_int). Per-cell
# RNG seeds.
#
# One-rho simplification: theo_proc_H02_{A,B}_1rho are the calculated OC of
# the same procedure with rho1 := rho2 in all four cross-tau entries. The
# boundaries of A and B do not involve rho, so the simulated columns are
# unchanged.
#
# Additional outputs:
#   * Each cell also reports theo_proc_*: the analytic operating
#     characteristics of the procedure ACTUALLY USED, i.e. the interim boundary
#     at the plug-in limit fstar_k = V2*_kk / V1_kk (V1 the true interim
#     covariance) and the final boundary from finalbound with the true f_k.
#     sim - theo_proc isolates the estimation error; theo_proc - theo (true-f
#     OF) is the alpha reallocation caused by the projection.
#   * A partial-null family S3 (crossing curves, delta(tau2) = 0, as in
#     sim_gsd_multi_rmst_accrual.R) checks the type I error of H02 when H01 is
#     false under the analysis-stage procedure; projection from the S1 design
#     alternative, 4e4 replicates per cell.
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
Nsim <- 10000
Nsim_partial_null <- 40000 # S3 estimates a type I error: SE ~ 0.0008 at 0.025
seed_base <- 20261007

alpha <- 0.025 # one-sided

# Independent dropout, 10% per year, in both arms.
lmdc <- -log(0.9) / 12

accrual <- 72 # months of uniform staggered enrollment
T_int <- 54 # interim at 75% of accrual (inside (tau2, accrual + tau1))

# Scenario grids (identical to sim_gsd_multi_rmst_accrual.R), each family with
# its own (tau1, tau2) and hence its own T_final = accrual + tau2.
vhr <- seq(0.1, 1, 0.1)

vt1_s1 <- c(4, 12, 20)
tau1_s1 <- 12
tau2_s1 <- 24

vt1_s2 <- c(1, 6, 11)
tau1_s2 <- 24
tau2_s2 <- 36

# 3. Partial null (crossing curves), identical to sim_gsd_multi_rmst_accrual.R:
#    hr1 < 1 on (0, 6], hr2 > 1 afterwards, hr2 solved so that delta(24) = 0.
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

# Design alternative per family: the assumptions from which the final
# information is projected at the interim (not the truth of each cell).
design_alt <- list(
  S1_hr1_varies = list(hr1 = 0.7, hr2 = 1, t1 = 12),
  S2_hr2_varies = list(hr1 = 1, hr2 = 0.7, t1 = 6),
  # S3 shares tau = (12, 24) with S1; the protocol assumed S1's alternative.
  S3_partial_null = list(hr1 = 0.7, hr2 = 1, t1 = 12)
)

# tau2 < T_int < accrual + tau1 in every scenario (see the accrual study).
stopifnot(
  all(T_int > param_grid$tau2),
  all(T_int < accrual + param_grid$tau1)
)

################################################################################
# Greenwood-type plug-in estimator (O(#events); validated against
# survRM2::rmst2)
################################################################################

# One arm: RMST estimates over taus and their plug-in covariance matrix
#   Vhat(tau_a, tau_b) = sum_{t_j < tau_a} qhat(t_j,tau_a) qhat(t_j,tau_b)
#                        d_j / (r_j (r_j - d_j)),
# with qhat(t_j, tau) = int_{t_j}^{tau} Shat(u) du computed from the running
# area under the KM curve. Entries with tau beyond the maximum observed time
# are NA (RMST not estimable there).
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
  # Running area A(evt_j) = int_0^{evt_j} Shat(u) du (S == 1 before evt_1).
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

# RMST differences (active - control) and covariance; arms are independent.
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
# Analytic PWE machinery under a general censoring survival G(t): cross-tau
# covariance of delta_hat, used for the
# projected final covariance Vhat2* and the true f_k / rho of the theory.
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

G_accrual <- function(T_cal, accrual, lmdc = 0) {
  force(T_cal)
  force(accrual)
  force(lmdc)
  function(t) {
    admin <- pmin(pmax((T_cal - t) / accrual, 0), 1)
    admin * exp(-lmdc * t)
  }
}

################################################################################
# True-OF boundary family: u1 = C(f)/sqrt(f), u2 = C(f), with C(f) solving
#   P(Z1 > C/sqrt(f) or Z2 > C) = alpha, corr(Z1, Z2) = sqrt(f).
# This is the family gsDesign(k = 2, test.type = 1, sfu = "OF") produces, so
# the per-replicate boundaries live in the same family as the design-stage
# ones. C(f) is precomputed on a fine grid and interpolated (rule = 2 clamps
# fhat to [f_lo, f_hi], covering noisy interim variance estimates).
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

# Final boundary given the interim boundary u1 (which spent alpha1) and the
# observed information fraction fobs: P(Z1 <= u1, Z2 > u2) = alpha - alpha1
# with corr(Z1, Z2) = sqrt(fobs). At fobs = fstar this is the classical OF u2.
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
# Data generation and calendar-time snapshots (as in
# sim_gsd_multi_rmst_accrual.R)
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
# Single replicate: everything the analyst can compute is estimated from data
################################################################################
run_sim_one <- function(hr1, hr2, t1, taus, T_final, V2_star,
                       f1_design, f2_design) {
  dat <- dataGen(lmd0, hr1, hr2, t1, na, nc, accrual)
  g1 <- rmst_diff_greenwood(snapshot_at(dat, T_int), taus)
  g2 <- rmst_diff_greenwood(snapshot_at(dat, T_final), taus)
  V1 <- g1$cov
  V2 <- g2$cov

  # Cross-tau correlation estimates at each analysis.
  rho1_hat <- V1[1, 2] / sqrt(V1[1, 1] * V1[2, 2])
  rho2_hat <- V2[1, 2] / sqrt(V2[1, 1] * V2[2, 2])

  # Interim: projected fractions fstar_k = V2*_kk / Vhat1_kk fix the alpha
  # spent at the interim (classical OF boundary at fstar). If the interim KM
  # does not reach tau_k, fstar_k is undefined and the design f_k is used.
  f1_raw <- V2_star[1, 1] / V1[1, 1]
  f2_raw <- V2_star[2, 2] / V1[2, 2]
  f1_star <- if (is.na(f1_raw)) f1_design else min(max(f1_raw, f_lo), f_hi)
  f2_star <- if (is.na(f2_raw)) f2_design else min(max(f2_raw, f_lo), f_hi)
  u_11 <- C_of_f(f1_star) / sqrt(f1_star)
  u_12 <- C_of_f(f2_star) / sqrt(f2_star)

  # Final: observed fractions fobs_k = Vhat2_kk / Vhat1_kk set the correlation
  # used to exhaust the remaining alpha. Safeguard: if Vhat1 - Vhat2 is not
  # PSD (fobs >= 1 or invalid), the observed fraction is clamped to f_hi.
  M <- V1 - V2
  psd_ok <- !anyNA(M) && M[1, 1] >= 0 && M[2, 2] >= 0 &&
    (M[1, 1] * M[2, 2] - M[1, 2]^2) >= -1e-12
  f1_obs <- V2[1, 1] / V1[1, 1]
  f2_obs <- V2[2, 2] / V1[2, 2]
  f1_use <- if (is.na(f1_obs)) f1_star else min(max(f1_obs, f_lo), f_hi)
  f2_use <- if (is.na(f2_obs)) f2_star else min(max(f2_obs, f_lo), f_hi)
  u_21 <- final_bound(u_11, f1_use)
  u_22 <- final_bound(u_12, f2_use)

  # Plug-in Z statistics (delta_hat / Greenwood SE); -Inf if not estimable.
  zval <- function(delta, v) {
    ifelse(is.na(delta) | is.na(v) | v <= 0, -Inf, delta / sqrt(v))
  }
  Z_11 <- zval(g1$delta[1], V1[1, 1])
  Z_12 <- zval(g1$delta[2], V1[2, 2])
  Z_21 <- zval(g2$delta[1], V2[1, 1])
  Z_22 <- zval(g2$delta[2], V2[2, 2])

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

  c(
    reject_H01 = as.integer(reject_H01),
    H01_interim = as.integer(H01_interim),
    H01_final = as.integer(H01_final),
    reject_H02_A = as.integer(reject_H02_A),
    reject_H02_B = as.integer(reject_H02_B),
    f1_raw = f1_raw,
    f2_raw = f2_raw,
    f1_obs = f1_obs,
    f2_obs = f2_obs,
    rho1_hat = rho1_hat,
    rho2_hat = rho2_hat,
    psd_viol = as.integer(!psd_ok)
  )
}

################################################################################
# Theoretical power with the TRUE f1, f2 (identical to
# sim_gsd_multi_rmst_accrual.R)
################################################################################
# `bounds` (optional) evaluates a given boundary set under the true joint
# distribution; by default the classical OF boundaries at the true f_k.
calc_theo_power_multi <- function(lmd0, hr1, hr2, t1, tau1, tau2, na, nc,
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
    power_H01_interim = p_H01_interim,
    power_H01_final = p_H01_final,
    power_H02_A = power_H02_A,
    power_H02_B = power_H02_B,
    rho = res$rho
  )
}

################################################################################
# One scenario
################################################################################
run_scenario <- function(hr1, hr2, t1, tau1, tau2, T_final, scenario, hr_var,
                         cell, nsim = Nsim) {
  set.seed(seed_base + cell)
  taus <- c(tau1, tau2)
  # Analytic interim/final covariance matrices of (delta(tau1), delta(tau2))
  # under the accrual-induced censoring (the TRUTH of this cell; used only for
  # the theoretical curves and to assess the estimates).
  G_int <- G_accrual(T_int, accrual, lmdc)
  G_fin <- G_accrual(T_final, accrual, lmdc)
  V1_theo <- cov_delta_G(
    lmd0, hr1, hr2, t1, taus, na, nc, G_int, extra_bp = T_int - accrual
  )
  V2_theo <- cov_delta_G(
    lmd0, hr1, hr2, t1, taus, na, nc, G_fin, extra_bp = T_final - accrual
  )
  f1 <- min(max(V2_theo[1, 1] / V1_theo[1, 1], 0.01), 0.99)
  f2 <- min(max(V2_theo[2, 2] / V1_theo[2, 2], 0.01), 0.99)
  rho1 <- V1_theo[1, 2] / sqrt(V1_theo[1, 1] * V1_theo[2, 2])
  rho2 <- V2_theo[1, 2] / sqrt(V2_theo[1, 1] * V2_theo[2, 2])

  # What the analyst projects: V2* and the design f_k under the design
  # alternative of the family (uniform accrual, design dropout).
  da <- design_alt[[scenario]]
  V2_star <- cov_delta_G(
    lmd0, da$hr1, da$hr2, da$t1, taus, na, nc, G_fin,
    extra_bp = T_final - accrual
  )
  V1_design <- cov_delta_G(
    lmd0, da$hr1, da$hr2, da$t1, taus, na, nc, G_int,
    extra_bp = T_int - accrual
  )
  f1_design <- V2_star[1, 1] / V1_design[1, 1]
  f2_design <- V2_star[2, 2] / V1_design[2, 2]

  res <- vapply(
    seq_len(nsim),
    function(i) {
      run_sim_one(hr1, hr2, t1, taus, T_final, V2_star, f1_design, f2_design)
    },
    numeric(12)
  )
  res <- t(res)

  theo <- calc_theo_power_multi(
    lmd0, hr1, hr2, t1, tau1, tau2, na, nc, f1, f2, alpha, rho1
  )

  # Analytic OC of the procedure actually used: interim boundary at the
  # plug-in limit of fstar_k, final boundary exhausting alpha at the true f_k
  # (the limit of fobs_k), both clamped exactly as in run_sim_one.
  clamp_proc <- function(f) min(max(f, f_lo), f_hi)
  f1_star_lim <- clamp_proc(V2_star[1, 1] / V1_theo[1, 1])
  f2_star_lim <- clamp_proc(V2_star[2, 2] / V1_theo[2, 2])
  u11_p <- C_of_f(f1_star_lim) / sqrt(f1_star_lim)
  u12_p <- C_of_f(f2_star_lim) / sqrt(f2_star_lim)
  bounds_proc <- list(
    u_11 = u11_p, u_21 = final_bound(u11_p, clamp_proc(f1)),
    u_12 = u12_p, u_22 = final_bound(u12_p, clamp_proc(f2))
  )
  theo_proc <- calc_theo_power_multi(
    lmd0, hr1, hr2, t1, tau1, tau2, na, nc, f1, f2, alpha, rho1,
    bounds = bounds_proc
  )
  theo_proc_1rho <- calc_theo_power_multi(
    lmd0, hr1, hr2, t1, tau1, tau2, na, nc, f1, f2, alpha, rho2,
    bounds = bounds_proc
  )

  data.frame(
    hr1 = hr1,
    hr2 = hr2,
    # `hr` is the HR that varies within the scenario (plotting x-axis)
    hr = if (hr_var == "hr1") hr1 else hr2,
    t1 = t1,
    tau1 = tau1,
    tau2 = tau2,
    T_final = T_final,
    scenario = scenario,
    f1 = f1,
    f2 = f2,
    f1_design = f1_design,
    f2_design = f2_design,
    rho1 = rho1,
    rho2 = rho2,
    sim_H01 = mean(res[, "reject_H01"]),
    sim_H01_interim = mean(res[, "H01_interim"]),
    sim_H01_final = mean(res[, "H01_final"]),
    sim_H02_A = mean(res[, "reject_H02_A"]),
    sim_H02_B = mean(res[, "reject_H02_B"]),
    theo_H01 = theo$power_H01,
    theo_H01_interim = theo$power_H01_interim,
    theo_H01_final = theo$power_H01_final,
    theo_H02_A = theo$power_H02_A,
    theo_H02_B = theo$power_H02_B,
    f1_star_lim = f1_star_lim,
    f2_star_lim = f2_star_lim,
    theo_proc_H01 = theo_proc$power_H01,
    theo_proc_H02_A = theo_proc$power_H02_A,
    theo_proc_H02_B = theo_proc$power_H02_B,
    theo_proc_H02_A_1rho = theo_proc_1rho$power_H02_A,
    theo_proc_H02_B_1rho = theo_proc_1rho$power_H02_B,
    nsim = nsim,
    # na.rm: in rare replicates the interim KM does not reach tau2 and
    # fhat/rhohat are undefined (the manuscript's estimability caveat); the
    # test handles these via Z = -Inf and the design-f fallback, and their
    # frequency is recorded as na_f2_rate.
    mean_f1_hat = mean(res[, "f1_raw"], na.rm = TRUE),
    sd_f1_hat = sd(res[, "f1_raw"], na.rm = TRUE),
    mean_f2_hat = mean(res[, "f2_raw"], na.rm = TRUE),
    sd_f2_hat = sd(res[, "f2_raw"], na.rm = TRUE),
    mean_f1_obs = mean(res[, "f1_obs"], na.rm = TRUE),
    mean_f2_obs = mean(res[, "f2_obs"], na.rm = TRUE),
    mean_rho1_hat = mean(res[, "rho1_hat"], na.rm = TRUE),
    mean_rho2_hat = mean(res[, "rho2_hat"], na.rm = TRUE),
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
      row$scenario,
      row$hr_var,
      row$cell,
      nsim = if (row$scenario == "S3_partial_null") Nsim_partial_null else Nsim
    )
  },
  cl = cl
)
stopCluster(cl)

results_df <- bind_rows(results_list)

print(results_df, digits = 4)

saveRDS(results_df, "res/results_gsd_estimation_accrual.rds")
write.csv(
  results_df,
  "res/results_gsd_estimation_accrual.csv",
  row.names = FALSE
)
