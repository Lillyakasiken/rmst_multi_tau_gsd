# ===============================================================================
# updatedPowerCalculation.R
#
# Purpose:
#   Analytic power calculation for a two-sample RMST test under a two-piece
#   piecewise-exponential survival model with exponential independent censoring.
#   Implements the two-piece formulae of the manuscript (Appendix app:two).
#
# Model (per arm):
#   Survival time T follows a piecewise-exponential distribution with hazard
#     lambda_1  on (0, t_1]
#     lambda_2  on (t_1, tau]
#   Censoring time C ~ Exp(lambda_c), independent of T.
#   The estimand is the restricted mean survival time (RMST):
#     theta(tau) = integral_0^tau S(u) du.
#
# Test and power:
#   For active (a) vs control (c) arms with equal size n, the standardized
#   statistic is
#     Z(tau) = (theta_a - theta_c) / sqrt(sigma_a^2(tau)/n + sigma_c^2(tau)/n),
#   where sigma^2(tau) is the asymptotic variance from Hattori (2022) /
#   Tian (2020):
#     sigma^2(tau) = integral_0^tau h(t)^2 / (S(t) G(t)) dLambda(t),
#     h(t) = integral_t^tau S(u) du.
#   With sides = 1 the one-sided power at level alpha is
#     Pow = 1 - Phi(z_{1-alpha} - del),
#   the formula in eq. (power) of the manuscript.  With sides = 2 the
#   two-sided power is
#     Pow = 1 - Phi(z_{1-alpha/2} - del) + Phi(-z_{1-alpha/2} - del);
#   the extra lower-tail term is numerically negligible for realistic
#   positive effects.  del = delta(tau) / sqrt(V(tau)).
#
# Functions:
#   rmst_1(tm, lmd1)               : RMST when tau <= t_1 (single piece).
#   rmst_2(t1, tm, lmd1, lmd2)     : RMST when tau >  t_1 (two pieces).
#   Qf1(t, lmd1, lmd2, lmdc, t1, tm)
#                                  : variance integrand on (0, t_1].
#   Qf2(t, lmd1, lmd2, lmdc, t1, tm)
#                                  : variance integrand on (t_1, tau].
#   rmstpow(lmd0, lmd1, lmd2, lmdc, t1, tm, na, nc, alpha, sides)
#                                  : returns a one-row data.frame with the test
#                                    statistic, power, delta = RMST
#                                    difference, its variance, and per-arm RMST
#                                    and variance components.
#
# Arguments (rmstpow):
#   lmd0  hazard of control arm (constant on (0, tau]).
#   lmd1  hazard of active arm on (0, t_1].
#   lmd2  hazard of active arm on (t_1, tau].
#   lmdc  hazard of the exponential censoring distribution (shared).
#   t1    change point of the active-arm hazard.
#   tm    restriction time tau used to define the RMST.
#   na,nc per-arm sample sizes.
#   alpha significance level (default 0.05).
#   sides 1 for a one-sided test at level alpha, 2 (default) for two-sided.
#
# Notes:
#   - The control arm uses a single hazard lmd0 on (0, tau], so Qf1/Qf2 are
#     invoked with lmd1 = lmd2 = lmd0 for that arm.
#   - When tau <= t_1 the second-piece integral is skipped and rmst_1 is used.
#   - Based on powerCalculation.R originally written by Jixian Wang;
#     incorporates suggestions from Ekkehard Glimm.
# ===============================================================================

rmst_2 <- function(t1, tm, lmd1, lmd2) {
  (1 - exp(-lmd1 * t1)) /
    lmd1 +
    exp(-lmd1 * t1) * (1 - exp(-lmd2 * (tm - t1))) / lmd2
}
rmst_1 <- function(tm, lmd1) (1 - exp(-lmd1 * tm)) / lmd1 # when tau < t_1
## variance integrand of period 1, t <= t_1
Qf1 <- function(
  t,
  lmd1,
  lmd2,
  lmdc,
  t1,
  tm,
  ...
) {
  t1_eff <- min(t1, tm)
  piece1 <- (exp(-lmd1 * t) - exp(-lmd1 * t1_eff)) / lmd1
  piece2 <- if (tm > t1) {
    exp(-lmd1 * t1) * (1 - exp(-lmd2 * (tm - t1))) / lmd2
  } else {
    0
  }
  (piece1 + piece2)^2 * lmd1 / exp(-(lmd1 + lmdc) * t)
}
## variance integrand of period 2, t > t_1
Qf2 <- function(t, lmd1, lmd2, lmdc, t1, tm, ...) {
  (exp(-lmd1 * t1 - lmd2 * (t - t1)) * (1 - exp(-lmd2 * (tm - t))) / lmd2)^2 *
    lmd2 /
    exp(-lmd1 * t1 - lmd2 * (t - t1) - lmdc * t)
}
rmstpow <- function(
  lmd0 = 1,
  lmd1 = lmd0 * 1,
  lmd2 = lmd0 * 0.6,
  lmdc = 0,
  t1 = 1,
  tm = 1.3,
  na = 150,
  nc = 150,
  alpha = 0.05,
  sides = 2
) {
  # active arm
  sig1 <- integrate(
    f = Qf1,
    lower = 0,
    upper = min(tm, t1),
    lmd1 = lmd1,
    lmd2 = lmd2,
    t1 = t1,
    tm = tm,
    lmdc = lmdc,
    rel.tol = 1e-10
  )$value
  sig2 <- ifelse(
    t1 < tm,
    integrate(
      f = Qf2,
      lower = t1,
      upper = tm,
      lmd1 = lmd1,
      lmd2 = lmd2,
      t1 = t1,
      tm = tm,
      lmdc = lmdc,
      rel.tol = 1e-10
    )$value,
    0
  )
  siga <- (sig1 + sig2) / (na)
  rmsta <- ifelse(
    tm < t1,
    rmst_1(tm = tm, lmd1 = lmd1),
    rmst_2(t1 = t1, tm = tm, lmd1 = lmd1, lmd2 = lmd2)
  )
  # control arm
  sig1 <- integrate(
    f = Qf1,
    lower = 0,
    upper = min(tm, t1),
    lmd1 = lmd0,
    lmd2 = lmd0,
    t1 = t1,
    tm = tm,
    lmdc = lmdc,
    rel.tol = 1e-10
  )$value
  sig2 <- ifelse(
    t1 < tm,
    integrate(
      f = Qf2,
      lower = t1,
      upper = tm,
      lmd1 = lmd0,
      lmd2 = lmd0,
      t1 = t1,
      tm = tm,
      lmdc = lmdc,
      rel.tol = 1e-10
    )$value,
    0
  )
  sigc <- (sig1 + sig2) / (nc)
  rmstc <- ifelse(
    tm < t1,
    rmst_1(tm = tm, lmd1 = lmd0),
    rmst_2(t1 = t1, tm = tm, lmd1 = lmd0, lmd2 = lmd0)
  )

  del <- (rmsta - rmstc) / sqrt(siga + sigc)
  z_alpha <- qnorm(1 - alpha / sides)
  power <- if (sides == 1) {
    1 - pnorm(z_alpha - del) # one-sided at level alpha
  } else {
    1 - pnorm(z_alpha - del) + pnorm(-z_alpha - del)
  }
  delta <- rmsta - rmstc
  varDelta <- sigc + siga
  res <- data.frame(
    statistics = del,
    power = power,
    delta = delta,
    var = varDelta,
    rmst_active = rmsta,
    rmst_control = rmstc,
    var_active = siga,
    var_control = sigc
  )
  return(res)
}
