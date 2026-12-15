################################################################################
# Group Sequential Design (GSD) for RMST (Restricted Mean Survival Time) Testing
# Based on Piecewise Exponential (PE) Distribution
# Using gsDesign package for O'Brien-Fleming boundaries
#
# This code implements the methods described for:
# 1. Group sequential tests for one RMST (single tau)
# 2. Group sequential tests for multiple RMST (multiple taus)
#
# NOTE: GSD uses ONE-SIDED test (Ha: delta > 0) because we compare
# Z statistic with upper boundary only. Alpha = 0.025 one-sided.
################################################################################
library(gsDesign)
library(mvtnorm)

source("updatedPowerCalculation.R")
# Brings in rmst_cov_arm() for the cross-tau covariance.
source("dunnettTheoretical.R")

################################################################################
# PART 1: Single RMST Group Sequential Test with PE Distribution
################################################################################

#' GSD Power Calculation for Single RMST using PE Distribution and gsDesign
#'
#' Uses gsDesign for O'Brien-Fleming boundaries and PE variance formulas.
#'
#' @param lmd0 Control arm hazard rate
#' @param lmd1 Active arm hazard rate (period 1)
#' @param lmd2 Active arm hazard rate (period 2)
#' @param lmdc Censoring hazard rate
#' @param t1 Changepoint for PE distribution
#' @param tau Restriction time
#' @param n_final Total sample size at final analysis (both arms combined)
#' @param r Allocation ratio (n_active / n_control), default 1
#' @param timing Information fractions at interim analyses (not including final)
#' @param alpha Overall type I error (one-sided)
#' @param beta Type II error (1 - power), used for gsDesign
#' @return List with power, boundaries, and details
gsd_rmstpow <- function(lmd0, lmd1, lmd2, lmdc = 0, t1, tau,
                        n_final, r = 1, timing = 0.5,
                        alpha = 0.025, beta = 0.2) {
  k <- length(timing) + 1
  info_fractions <- c(timing, 1)

  nc_final <- n_final / (1 + r)
  na_final <- n_final - nc_final

  components <- rmstpow(
    lmd0 = lmd0, lmd1 = lmd1, lmd2 = lmd2, lmdc = lmdc,
    t1 = t1, tm = tau, na = na_final, nc = nc_final
  )

  delta <- components$delta
  var_final <- components$var
  se_final <- sqrt(var_final)

  gs <- gsDesign(
    k = k,
    test.type = 1,
    alpha = alpha,
    beta = beta,
    timing = info_fractions,
    sfu = "OF"
  )
  bounds <- gs$upper$bound

  # Variance at each analysis: Var(delta_l) = Var(delta_final) / f_l
  vars <- var_final / info_fractions
  ses <- sqrt(vars)
  ncp <- delta / ses

  # corr(Z_i, Z_j) = sqrt(f_i / f_j) for i <= j (independent increments)
  corr_matrix <- matrix(0, k, k)
  for (i in 1:k) {
    for (j in 1:k) {
      corr_matrix[i, j] <- sqrt(min(info_fractions[i], info_fractions[j]) /
        max(info_fractions[i], info_fractions[j]))
    }
  }

  power_by_stage <- numeric(k)

  for (l in 1:k) {
    if (l == 1) {
      # Stage 1: P(Z_1 > u_1)
      power_by_stage[l] <- 1 - pnorm(bounds[1] - ncp[1])
    } else {
      # Stage l: P(Z_1 < u_1, ..., Z_{l-1} < u_{l-1}, Z_l > u_l)
      lower <- c(rep(-Inf, l - 1), bounds[l])
      upper <- c(bounds[1:(l - 1)], Inf)

      power_by_stage[l] <- pmvnorm(
        lower = lower,
        upper = upper,
        mean = ncp[1:l],
        sigma = corr_matrix[1:l, 1:l]
      )[1]
    }
  }

  power <- sum(power_by_stage)

  return(list(
    power = power,
    power_by_stage = power_by_stage,
    bounds = bounds,
    info_fractions = info_fractions,
    ncp = ncp,
    correlation_matrix = corr_matrix,
    delta = delta,
    vars = vars
  ))
}

################################################################################
# PART 2: Multiple RMST Group Sequential Test with PE Distribution
################################################################################

#' Calculate correlation rho between RMST difference estimates at different taus
#'
#' Computes the exact cross-tau covariance using rmst_cov_arm() from
#' dunnettTheoretical.R, then forms the correlation.
#'
#' Cov(delta(tau_1), delta(tau_2)) = Cov(theta_a(tau_1), theta_a(tau_2))
#'                                 + Cov(theta_c(tau_1), theta_c(tau_2))
#' Each arm covariance is computed by rmst_cov_arm().
#'
#' rho = Cov(delta(tau_1), delta(tau_2)) /
#'         sqrt(Var(delta(tau_1)) * Var(delta(tau_2)))
#'
#' @param lmd0 Control arm hazard rate
#' @param lmd1 Active arm hazard rate (period 1)
#' @param lmd2 Active arm hazard rate (period 2)
#' @param lmdc Censoring hazard rate
#' @param t1 Changepoint for PE distribution
#' @param tau1 First restriction time
#' @param tau2 Second restriction time
#' @param na Sample size active arm
#' @param nc Sample size control arm
#' @param var_delta_tau1 Var(delta(tau_1)) from rmstpow
#' @param var_delta_tau2 Var(delta(tau_2)) from rmstpow
#' @return Correlation coefficient
calc_rho_rmst <- function(lmd0, lmd1, lmd2, lmdc, t1, tau1, tau2,
                          na, nc, var_delta_tau1, var_delta_tau2) {
  cov_a <- rmst_cov_arm(lmd1, lmd2, lmdc, t1, tau1, tau2, na)
  cov_c <- rmst_cov_arm(lmd0, lmd0, lmdc, t1, tau1, tau2, nc)
  cov_delta <- cov_a + cov_c

  rho <- cov_delta / sqrt(var_delta_tau1 * var_delta_tau2)

  return(rho)
}

#' Build correlation matrix for multiple RMST GSD
#'
#' For Z = (Z_1(tau_1), Z_2(tau_1), Z_1(tau_2), Z_2(tau_2))
#' Based on equation (Zdist) from the manuscript.
#'
#' Ordering: Z_1(tau_1), Z_2(tau_1), Z_1(tau_2), Z_2(tau_2)
#' Index:         1          2           3           4
#'
#' (1,2) = sqrt(f1): Same endpoint tau_1, GSD correlation between interim and final
#' (3,4) = sqrt(f2): Same endpoint tau_2, GSD correlation between interim and final
#' (1,3) = rho_int: Both at interim, different endpoints. This is the cross-tau
#'         correlation under the INTERIM censoring distribution, which differs
#'         from the final one under staggered accrual (Appendix app:rho).
#' (2,4) = rho_fin: Both at final, different endpoints
#' (1,4) = sqrt(f1)*rho_fin: Z_1(tau_1) interim, Z_2(tau_2) final
#' (2,3) = sqrt(f2)*rho_fin: Z_2(tau_1) final, Z_1(tau_2) interim
#' The mixed entries carry rho_fin because, by independent increments,
#' cov(delta_1(tau_a), delta_2(tau_b)) = cov(delta_2(tau_a), delta_2(tau_b)).
#'
#' @param f1 Information fraction for tau_1 at interim
#' @param f2 Information fraction for tau_2 at interim
#' @param rho_fin Cross-tau correlation at the final analysis
#' @param rho_int Cross-tau correlation at the interim analysis
#' @return 4x4 correlation matrix
build_corr_matrix_multi_rmst <- function(f1, f2, rho_fin, rho_int) {
  corr <- matrix(c(
    1,                   sqrt(f1),            rho_int,             sqrt(f1) * rho_fin,
    sqrt(f1),            1,                   sqrt(f2) * rho_fin,  rho_fin,
    rho_int,             sqrt(f2) * rho_fin,  1,                   sqrt(f2),
    sqrt(f1) * rho_fin,  rho_fin,             sqrt(f2),            1
  ), nrow = 4, byrow = TRUE)

  return(corr)
}

#' Get RMST components for both arms at a given tau
#'
#' @param lmd0 Control arm hazard rate
#' @param lmd1 Active arm hazard rate (period 1)
#' @param lmd2 Active arm hazard rate (period 2)
#' @param lmdc Censoring hazard rate
#' @param t1 Changepoint for PE distribution
#' @param tau Restriction time
#' @param na Sample size active arm
#' @param nc Sample size control arm
#' @return List with delta, var_delta, var_a, var_c
get_rmst_components <- function(lmd0, lmd1, lmd2, lmdc, t1, tau, na, nc) {
  res <- rmstpow(
    lmd0 = lmd0, lmd1 = lmd1, lmd2 = lmd2, lmdc = lmdc,
    t1 = t1, tm = tau, na = na, nc = nc
  )

  list(
    delta = res$delta,
    var_delta = res$var,
    var_a = res$var_active,
    var_c = res$var_control,
    se = sqrt(res$var)
  )
}

#' Multiple RMST GSD with PE Distribution - Stage-wise Hierarchical (Strategy A)
#'
#' Uses gsDesign for O'Brien-Fleming boundaries.
#'
#' Information fractions f1 and f2:
#' - f_k must be the TRUE information fraction for endpoint tau_k at the
#'   interim, i.e. Var(delta_hat(tau_k))_final / Var(delta_hat(tau_k))_interim
#'   under the actual interim censoring/accrual distribution. The sqrt(f)
#'   correlation and interim mean shrinkage below are only valid with that
#'   definition. See sim_gsd_multi_rmst_accrual.R for the analytic
#'   variance-ratio computation under staggered accrual.
#'
#' @param lmd0 Control arm hazard rate
#' @param lmd1 Active arm hazard rate (period 1)
#' @param lmd2 Active arm hazard rate (period 2)
#' @param lmdc Censoring hazard rate
#' @param t1 Changepoint for PE distribution
#' @param tau1 Primary restriction time (typically shorter)
#' @param tau2 Secondary restriction time (typically longer)
#' @param n_final Total sample size at final analysis
#' @param r Allocation ratio
#' @param f1 Information fraction for tau_1 at interim (default 0.5)
#' @param f2 Information fraction for tau_2 at interim (default 0.5)
#' @param alpha Overall type I error (one-sided)
#' @param rho_int Cross-tau correlation at the interim, computed by the caller
#'   under the interim (accrual-induced) censoring distribution. Required: the
#'   final-analysis rho is NOT a valid substitute (see build_corr_matrix_multi_rmst).
#' @return Bounds, correlation matrix, mean vector, and parameters
gsd_multi_rmst_stagewise <- function(lmd0, lmd1, lmd2, lmdc = 0, t1,
                                     tau1, tau2, n_final, r = 1,
                                     f1 = 0.5, f2 = 0.5, alpha = 0.025,
                                     rho_int) {
  nc_final <- n_final / (1 + r)
  na_final <- n_final - nc_final

  comp1 <- get_rmst_components(
    lmd0 = lmd0, lmd1 = lmd1, lmd2 = lmd2, lmdc = lmdc,
    t1 = t1, tau = tau1, na = na_final, nc = nc_final
  )

  comp2 <- get_rmst_components(
    lmd0 = lmd0, lmd1 = lmd1, lmd2 = lmd2, lmdc = lmdc,
    t1 = t1, tau = tau2, na = na_final, nc = nc_final
  )

  delta1 <- comp1$delta
  delta2 <- comp2$delta
  se1_final <- comp1$se
  se2_final <- comp2$se

  # Final-analysis correlation between RMST at tau_1 and tau_2 (exact
  # cross-tau covariance, final censoring = dropout only at saturation).
  rho <- calc_rho_rmst(
    lmd0 = lmd0, lmd1 = lmd1, lmd2 = lmd2, lmdc = lmdc, t1 = t1,
    tau1 = tau1, tau2 = tau2, na = na_final, nc = nc_final,
    var_delta_tau1 = comp1$var_delta, var_delta_tau2 = comp2$var_delta
  )

  # O'Brien-Fleming boundaries, one pair per hypothesis
  gs1 <- gsDesign(k = 2, test.type = 1, alpha = alpha, timing = c(f1, 1), sfu = "OF")
  gs2 <- gsDesign(k = 2, test.type = 1, alpha = alpha, timing = c(f2, 1), sfu = "OF")

  u_11 <- gs1$upper$bound[1] # H01 interim
  u_21 <- gs1$upper$bound[2] # H01 final
  u_12 <- gs2$upper$bound[1] # H02 interim
  u_22 <- gs2$upper$bound[2] # H02 final

  corr <- build_corr_matrix_multi_rmst(f1, f2, rho_fin = rho, rho_int = rho_int)

  # Mean of Z_l(tau_k) under the alternative: delta_k / se_k at analysis l,
  # with interim variance = final variance / f
  mean_vec <- c(
    delta1 / (se1_final / sqrt(f1)), # Z_1(tau_1) interim
    delta1 / se1_final, # Z_2(tau_1) final
    delta2 / (se2_final / sqrt(f2)), # Z_1(tau_2) interim
    delta2 / se2_final # Z_2(tau_2) final
  )

  return(list(
    bounds = list(u_11 = u_11, u_21 = u_21, u_12 = u_12, u_22 = u_22),
    corr_matrix = corr,
    mean_vector = mean_vec,
    rho = rho,
    rho_int = rho_int,
    delta1 = delta1,
    delta2 = delta2,
    var1_final = comp1$var_delta,
    var2_final = comp2$var_delta,
    f1 = f1,
    f2 = f2
  ))
}

#' Multiple RMST GSD with PE Distribution - Overall Hierarchical (Strategy B)
#'
#' Strategies A and B share the same boundaries, means, and correlation
#' structure; they differ only in which rejection events are counted.
#'
#' @param ... Same parameters as gsd_multi_rmst_stagewise
#' @return Bounds, correlation matrix, mean vector, and parameters
gsd_multi_rmst_overall <- function(lmd0, lmd1, lmd2, lmdc = 0, t1,
                                   tau1, tau2, n_final, r = 1,
                                   f1 = 0.5, f2 = 0.5, alpha = 0.025,
                                   rho_int) {
  gsd_multi_rmst_stagewise(
    lmd0, lmd1, lmd2, lmdc, t1, tau1, tau2, n_final, r, f1, f2, alpha,
    rho_int = rho_int
  )
}
