################################################################################
# Dunnett Test for Multiple RMST at Fixed Timepoints -- Multi-piece version.
#
# Multi-piece analogue of dunnettTheoretical.R. Replaces the two-piece
# machinery (rmstpow / Qf1 / Qf2) with the K-piece machinery in
# multiPiecePowerCalculation.R, and provides the cross-tau covariance
# Cov(RMST(tau_a), RMST(tau_b)) for one arm under a piecewise-exponential
# survival model with K pieces.
#
# Assumptions (per arm) match multiPiecePowerCalculation.R:
#   - hazards lmds = (lambda_1, ..., lambda_K) on intervals
#     (0, t_1], (t_1, t_2], ..., (t_{K-1}, tm].
#   - censoring is exponential with hazard lmdc (>= 0).
#
# Cross-tau covariance derivation:
#   Cov(RMST(tau_a), RMST(tau_b)) =
#     (1/n) * integral_0^{min(tau_a,tau_b)}
#         q(t, tau_a) * q(t, tau_b) * lambda(t) / (S(t) * G(t)) dt,
#   where q(t, tau) = integral_t^tau S(u) du.
#
# Implementation note: when tau_a <= tau_b, the two setups produced by
# .rmst_pieces_setup share their break-points and hazards on [0, tau_a].
# That means setup_a$t_lower[k] = setup_b$t_lower[k], lmd[k] and M_prev[k]
# match for k = 1..K_a, and only setup$t_upper[k] / setup$C[k] differ at the
# last piece (k = K_a). The integrand uses both setups simultaneously.
################################################################################
library(mvtnorm)

source("multiPiecePowerCalculation.R")

################################################################################
# Cross-tau covariance integrand for piece k of setup_a.
# h_k(u; tau_a) * h_k(u; tau_b) * lambda_k / [ S(u) * G(u) ].
################################################################################
.CovQk_multi <- function(u, k, setup_a, setup_b, lmdc) {
  lmd_k <- setup_a$lmd[k]
  t_km1 <- setup_a$t_lower[k]
  M_km1 <- setup_a$M_prev[k]

  # q(u, tau_a)
  t_k_a <- setup_a$t_upper[k]
  C_k_a <- setup_a$C[k]
  A_a <- M_km1 *
    exp(-lmd_k * (u - t_km1)) *
    (1 - exp(-lmd_k * (t_k_a - u))) /
    lmd_k
  h_a <- A_a + C_k_a

  # q(u, tau_b) -- same piece index k by construction (see header note).
  t_k_b <- setup_b$t_upper[k]
  C_k_b <- setup_b$C[k]
  A_b <- M_km1 *
    exp(-lmd_k * (u - t_km1)) *
    (1 - exp(-lmd_k * (t_k_b - u))) /
    lmd_k
  h_b <- A_b + C_k_b

  num <- h_a * h_b * lmd_k
  den <- M_km1 * exp(-lmd_k * (u - t_km1)) * exp(-lmdc * u)
  num / den
}

################################################################################
# Cov(RMST(tau_a), RMST(tau_b)) for one arm (before dividing by n).
# Caller must ensure tau_a <= tau_b.
################################################################################
.cov_arm_multi <- function(lmds, t_breaks, lmdc, tm_a, tm_b) {
  if (tm_a > tm_b) {
    tmp <- tm_a
    tm_a <- tm_b
    tm_b <- tmp
  }
  setup_a <- .rmst_pieces_setup(lmds, t_breaks, tm_a)
  setup_b <- .rmst_pieces_setup(lmds, t_breaks, tm_b)

  total <- 0
  for (k in seq_len(setup_a$K)) {
    val <- integrate(
      f = .CovQk_multi,
      lower = setup_a$t_lower[k],
      upper = setup_a$t_upper[k],
      k = k,
      setup_a = setup_a,
      setup_b = setup_b,
      lmdc = lmdc,
      rel.tol = 1e-10
    )$value
    total <- total + val
  }
  total
}

#' Covariance of RMST estimator at two truncation times, per arm.
rmst_cov_arm_multi <- function(lmds, t_breaks, lmdc, tm_a, tm_b, n) {
  .cov_arm_multi(lmds, t_breaks, lmdc, tm_a, tm_b) / n
}

################################################################################
# Build correlation matrix for Dunnett test (multi-piece arms).
#
# @param lmd_a    Active arm hazards, length K.
# @param lmd_c    Control arm hazards, length K.
# @param t_breaks Interior break-points (length K-1; NULL or numeric(0) when K=1).
# @param lmdc     Censoring hazard.
# @param tau_vec  Vector of restriction times.
# @param na, nc   Per-arm sample sizes.
################################################################################
build_dunnett_corr_multi <- function(
  lmd_a,
  lmd_c,
  t_breaks,
  lmdc,
  tau_vec,
  na,
  nc
) {
  if (is.null(t_breaks)) {
    t_breaks <- numeric(0)
  }
  K <- length(tau_vec)
  cov_mat <- matrix(0, K, K)

  for (i in seq_len(K)) {
    for (j in i:K) {
      if (i == j) {
        res <- rmstpow_multi(
          lmd_a = lmd_a,
          lmd_c = lmd_c,
          t_breaks = t_breaks,
          tm = tau_vec[i],
          lmdc = lmdc,
          na = na,
          nc = nc
        )
        cov_mat[i, j] <- res$var
      } else {
        cov_a <- rmst_cov_arm_multi(
          lmds = lmd_a,
          t_breaks = t_breaks,
          lmdc = lmdc,
          tm_a = tau_vec[i],
          tm_b = tau_vec[j],
          n = na
        )
        cov_c <- rmst_cov_arm_multi(
          lmds = lmd_c,
          t_breaks = t_breaks,
          lmdc = lmdc,
          tm_a = tau_vec[i],
          tm_b = tau_vec[j],
          n = nc
        )
        cov_mat[i, j] <- cov_a + cov_c
        cov_mat[j, i] <- cov_mat[i, j]
      }
    }
  }

  sds <- sqrt(diag(cov_mat))
  cov_mat / outer(sds, sds)
}

################################################################################
# Single-step Dunnett test power for multiple RMST -- multi-piece version.
#
# Critical value is computed under H0 (lmd_a treated as the control hazards
# repeated piecewise, so the active arm matches the control in every piece).
# Power is computed under Ha with the Ha correlation structure.
################################################################################
dunnett_rmst_power_multi <- function(
  lmd_a,
  lmd_c,
  t_breaks = NULL,
  lmdc = 0,
  tau_vec,
  na,
  nc,
  alpha = 0.025
) {
  if (is.null(t_breaks)) {
    t_breaks <- numeric(0)
  }
  K <- length(tau_vec)

  # H0: active hazards == control hazards, piecewise.
  lmd_a_H0 <- lmd_c

  corr_H0 <- build_dunnett_corr_multi(
    lmd_a_H0,
    lmd_c,
    t_breaks,
    lmdc,
    tau_vec,
    na,
    nc
  )
  crit <- qmvnorm(1 - alpha, corr = corr_H0, tail = "lower.tail")$quantile

  stats_Ha <- numeric(K)
  vars_H0 <- numeric(K)
  vars_Ha <- numeric(K)
  powers <- numeric(K)

  z_a <- qnorm(1 - alpha)
  for (k in seq_len(K)) {
    res_Ha <- rmstpow_multi(
      lmd_a = lmd_a,
      lmd_c = lmd_c,
      t_breaks = t_breaks,
      tm = tau_vec[k],
      lmdc = lmdc,
      na = na,
      nc = nc
    )
    stats_Ha[k] <- res_Ha$statistics
    vars_Ha[k] <- res_Ha$var
    powers[k] <- 1 - pnorm(z_a - res_Ha$statistics)

    res_H0 <- rmstpow_multi(
      lmd_a = lmd_a_H0,
      lmd_c = lmd_c,
      t_breaks = t_breaks,
      tm = tau_vec[k],
      lmdc = lmdc,
      na = na,
      nc = nc
    )
    vars_H0[k] <- res_H0$var
  }

  corr_Ha <- build_dunnett_corr_multi(
    lmd_a,
    lmd_c,
    t_breaks,
    lmdc,
    tau_vec,
    na,
    nc
  )

  power_dunnett <- 1 -
    pmvnorm(
      lower = rep(-Inf, K),
      upper = rep(crit, K),
      mean = stats_Ha,
      corr = corr_Ha
    )[1]

  list(
    power = power_dunnett,
    critical_value = crit,
    statistics = stats_Ha,
    variances_H0 = vars_H0,
    variances_Ha = vars_Ha,
    marginal_powers = powers,
    corr_H0 = corr_H0,
    corr_Ha = corr_Ha
  )
}

################################################################################
# Sanity checks: in the K = 2 two-piece case this file must reproduce
# dunnettTheoretical.R. Guarded by `if (FALSE)` so sourcing has no side effects.
################################################################################
if (FALSE) {
  source("dunnettTheoretical.R")

  lmd0 <- log(2) / 12
  tau_vec <- c(24, 36)
  na <- nc <- 345

  for (t1 in c(1, 6, 11, 16)) {
    for (hr1 in c(0.5, 1.0)) {
      lmd_a <- c(lmd0 * hr1, lmd0)
      lmd_c <- c(lmd0, lmd0)

      r_two <- dunnett_rmst_power(
        lmd0 = lmd0,
        lmd1 = lmd0 * hr1,
        lmd2 = lmd0,
        lmdc = 0,
        t1 = t1,
        tau_vec = tau_vec,
        na = na,
        nc = nc,
        alpha = 0.025
      )
      r_mp <- dunnett_rmst_power_multi(
        lmd_a = lmd_a,
        lmd_c = lmd_c,
        t_breaks = t1,
        lmdc = 0,
        tau_vec = tau_vec,
        na = na,
        nc = nc,
        alpha = 0.025
      )

      d_pow <- abs(r_two$power - r_mp$power)
      d_crit <- abs(r_two$critical_value - r_mp$critical_value)
      d_corr <- max(abs(r_two$corr_Ha - r_mp$corr_Ha))
      stopifnot(d_pow < 1e-8, d_crit < 1e-8, d_corr < 1e-8)
    }
  }
}
