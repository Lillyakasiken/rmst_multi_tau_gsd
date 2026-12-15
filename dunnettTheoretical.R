################################################################################
# Dunnett Test for Multiple RMST at Fixed Timepoints
# Based on Piecewise Exponential (PE) Distribution
#
# This code implements testing RMST at multiple times (Section sec:multitau)
# using the asymptotic joint multivariate normal distribution of Z(tau_1),...,Z(tau_K)
#
# NOTE: Dunnett test uses ONE-SIDED test (Ha: delta > 0) because we test
# max_k Z(tau_k) > critical value. Alpha = 0.025 one-sided.
################################################################################
library(mvtnorm)

source("updatedPowerCalculation.R")

################################################################################
# Covariance Functions for RMST at Two Truncation Times
################################################################################

#' Covariance integrand for period 1 (t <= min(t1, tau_a))
#' Computes q(t, tau_a) * q(t, tau_b) * lambda(t) / (S(t) * G(t))
CovQf1 <- function(t, lmd1, lmd2, lmdc, t1, tm_a, tm_b) {
  # q(t, tau_a) = integral of S(u) from t to tau_a
  t1_eff_a <- min(t1, tm_a)
  piece1_a <- (exp(-lmd1 * t) - exp(-lmd1 * t1_eff_a)) / lmd1
  piece2_a <- if (tm_a > t1) {
    exp(-lmd1 * t1) * (1 - exp(-lmd2 * (tm_a - t1))) / lmd2
  } else {
    0
  }
  q_a <- piece1_a + piece2_a

  # q(t, tau_b) = integral of S(u) from t to tau_b
  t1_eff_b <- min(t1, tm_b)
  piece1_b <- (exp(-lmd1 * t) - exp(-lmd1 * t1_eff_b)) / lmd1
  piece2_b <- if (tm_b > t1) {
    exp(-lmd1 * t1) * (1 - exp(-lmd2 * (tm_b - t1))) / lmd2
  } else {
    0
  }
  q_b <- piece1_b + piece2_b

  q_a * q_b * lmd1 / exp(-(lmd1 + lmdc) * t)
}

#' Covariance integrand for period 2 (t1 < t <= tau_a)
CovQf2 <- function(t, lmd1, lmd2, lmdc, t1, tm_a, tm_b) {
  q_a <- exp(-lmd1 * t1 - lmd2 * (t - t1)) *
    (1 - exp(-lmd2 * (tm_a - t))) / lmd2
  q_b <- exp(-lmd1 * t1 - lmd2 * (t - t1)) *
    (1 - exp(-lmd2 * (tm_b - t))) / lmd2
  q_a * q_b * lmd2 /
    exp(-lmd1 * t1 - lmd2 * (t - t1) - lmdc * t)
}

#' Compute covariance of RMST estimator at two truncation times for one arm
#'
#' Cov(RMST(tau_a), RMST(tau_b)) = (1/n) * int_0^{min(tau_a,tau_b)}
#'   q(t,tau_a) * q(t,tau_b) * lambda(t) / (S(t)*G(t)) dt
#'
#' This is NOT equal to Var(RMST(min(tau_a,tau_b))) because the second
#' factor q(t, tau_b) extends beyond min(tau_a, tau_b).
rmst_cov_arm <- function(lmd1, lmd2, lmdc, t1, tm_a, tm_b, n) {
  if (tm_a > tm_b) { tmp <- tm_a; tm_a <- tm_b; tm_b <- tmp }

  cov1 <- integrate(
    CovQf1, lower = 0, upper = min(t1, tm_a),
    lmd1 = lmd1, lmd2 = lmd2, lmdc = lmdc,
    t1 = t1, tm_a = tm_a, tm_b = tm_b,
    rel.tol = 1e-10
  )$value

  cov2 <- if (t1 < tm_a) {
    integrate(
      CovQf2, lower = t1, upper = tm_a,
      lmd1 = lmd1, lmd2 = lmd2, lmdc = lmdc,
      t1 = t1, tm_a = tm_a, tm_b = tm_b,
      rel.tol = 1e-10
    )$value
  } else {
    0
  }

  (cov1 + cov2) / n
}

################################################################################
# Dunnett Test Functions
################################################################################

#' Build correlation matrix for Dunnett test on multiple taus
#'
#' Computes the exact covariance matrix of RMST differences at multiple
#' truncation times, then converts to correlation matrix. The covariance
#' arises from the shared martingale structure of the survival estimator.
#'
#' @param lmd0 Control arm hazard rate
#' @param lmd1 Active arm hazard rate (period 1)
#' @param lmd2 Active arm hazard rate (period 2)
#' @param lmdc Censoring hazard rate
#' @param t1 Changepoint for PE distribution
#' @param tau_vec Vector of restriction times
#' @param na Sample size active arm
#' @param nc Sample size control arm
#' @return Correlation matrix (K x K)
build_dunnett_corr <- function(lmd0, lmd1, lmd2, lmdc, t1, tau_vec, na, nc) {
  K <- length(tau_vec)
  cov_mat <- matrix(0, K, K)

  for (i in 1:K) {
    for (j in i:K) {
      if (i == j) {
        res <- rmstpow(
          lmd0 = lmd0, lmd1 = lmd1, lmd2 = lmd2, lmdc = lmdc,
          t1 = t1, tm = tau_vec[i], na = na, nc = nc
        )
        cov_mat[i, j] <- res$var
      } else {
        cov_a <- rmst_cov_arm(lmd1, lmd2, lmdc, t1,
                              tau_vec[i], tau_vec[j], na)
        cov_c <- rmst_cov_arm(lmd0, lmd0, lmdc, t1,
                              tau_vec[i], tau_vec[j], nc)
        cov_mat[i, j] <- cov_a + cov_c
        cov_mat[j, i] <- cov_mat[i, j]
      }
    }
  }

  sds <- sqrt(diag(cov_mat))
  cov_mat / outer(sds, sds)
}

#' Single-step Dunnett test power for multiple RMST
#'
#' Tests H_0: cap_k delta(tau_k) = 0 using Z* = max_k Z(tau_k)
#'
#' Critical value is computed under H0 (where lmd1 = lmd2 = lmd0)
#' Power is computed under Ha with the Ha correlation structure
#'
#' @param lmd0 Control arm hazard rate
#' @param lmd1 Active arm hazard rate (period 1)
#' @param lmd2 Active arm hazard rate (period 2)
#' @param lmdc Censoring hazard rate
#' @param t1 Changepoint for PE distribution
#' @param tau_vec Vector of restriction times
#' @param na Sample size active arm
#' @param nc Sample size control arm
#' @param alpha Significance level (one-sided)
#' @return List with power, critical value, test statistics, correlation matrices
dunnett_rmst_power <- function(lmd0, lmd1, lmd2, lmdc = 0, t1,
                               tau_vec, na, nc, alpha = 0.025) {
  K <- length(tau_vec)

  corr_H0 <- build_dunnett_corr(lmd0, lmd0, lmd0, lmdc, t1, tau_vec, na, nc)

  # One-sided: P(max Z > crit | H0) = alpha
  crit <- qmvnorm(1 - alpha, corr = corr_H0, tail = "lower.tail")$quantile

  stats_Ha <- numeric(K) # non-centrality parameters under Ha
  vars_H0 <- numeric(K)
  vars_Ha <- numeric(K)
  powers <- numeric(K) # marginal one-sided powers

  for (k in 1:K) {
    res_Ha <- rmstpow(
      lmd0 = lmd0, lmd1 = lmd1, lmd2 = lmd2, lmdc = lmdc,
      t1 = t1, tm = tau_vec[k], na = na, nc = nc
    )
    stats_Ha[k] <- res_Ha$statistics
    vars_Ha[k] <- res_Ha$var
    powers[k] <- 1 - pnorm(qnorm(1 - alpha) - res_Ha$statistics)

    res_H0 <- rmstpow(
      lmd0 = lmd0, lmd1 = lmd0, lmd2 = lmd0, lmdc = lmdc,
      t1 = t1, tm = tau_vec[k], na = na, nc = nc
    )
    vars_H0[k] <- res_H0$var
  }

  corr_Ha <- build_dunnett_corr(lmd0, lmd1, lmd2, lmdc, t1, tau_vec, na, nc)

  # P(max_k Z_k > crit | Ha) = 1 - P(all Z_k <= crit | Ha)
  power_dunnett <- 1 - pmvnorm(
    lower = rep(-Inf, K),
    upper = rep(crit, K),
    mean = stats_Ha,
    corr = corr_Ha
  )[1]

  return(list(
    power = power_dunnett,
    critical_value = crit,
    statistics = stats_Ha,
    variances_H0 = vars_H0,
    variances_Ha = vars_Ha,
    marginal_powers = powers,
    corr_H0 = corr_H0,
    corr_Ha = corr_Ha
  ))
}
