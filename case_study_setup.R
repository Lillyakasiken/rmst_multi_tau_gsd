################################################################################
# Case study: trial parameters and design calculations, shared by
#   example_trial_designs.R   theory (table and figures of the case study)
#   sim_case_study.R          simulation check of the same designs
#   gsd_interim_tradeoff.R    sweep of the interim calendar time
#
# The design is defined HERE and nowhere else, so the three scripts cannot
# drift apart: tau = (18, 30), A = 30, T_final = 48, one interim at
# T_int = 24 months that tests tau1 only.
#
# Joint distribution of (Z1(tau1), Z2(tau1), Z2(tau2)):
#   corr(Z1(tau1), Z2(tau1)) = sqrt(f1),  corr(Z2(tau1), Z2(tau2)) = rho2,
#   corr(Z1(tau1), Z2(tau2)) = sqrt(f1) * rho2.
# Boundaries are calibrated under H0 (active = control); operating
# characteristics are evaluated under the design alternative.
################################################################################
source("rmstSampleSize.R")

################################################################################
# Trial parameters
################################################################################
med0 <- 12
lmd0 <- log(2) / med0
t_breaks <- c(6, 12)

scenarios <- list(
  sustained = c(0.73, 0.67, 0.62),
  waning = c(0.60, 0.90, 1.10)
)

taus <- c(18, 30)
accrual <- 30
T_final <- 48
T_int <- 24 # tau1 < T_int < tau2: the interim tests tau1 only
lmdc <- -log(0.9) / 12 # dropout, 10% per year
alpha <- 0.025
N_design <- 700

################################################################################
# Design quantities, boundaries and power
#
# `Ti` is the interim calendar time; it defaults to the design value T_int and
# is varied only by gsd_interim_tradeoff.R.
################################################################################
# Per-patient covariance factors: both truncation times at the final analysis,
# tau1 alone at the interim.
case_quantities <- function(hr, tb = t_breaks, Ti = T_int) {
  lmd_a <- lmd0 * hr
  lmd_c <- rep(lmd0, 3)
  G2 <- G_stagger(T_final, accrual, lmdc)
  G1 <- G_stagger(Ti, accrual, lmdc)
  list(
    delta = vapply(taus, function(tt) {
      rmst_theta(lmd_a, tb, tt) - rmst_theta(lmd_c, tb, tt)
    }, numeric(1)),
    Sa2 = .cov_factor(lmd_a, tb, taus, G2, T_final - accrual),
    Sc2 = .cov_factor(lmd_c, tb, taus, G2, T_final - accrual),
    sa1 = sigma2_arm_G(lmd_a, tb, taus[1], G1, Ti - accrual),
    sc1 = sigma2_arm_G(lmd_c, tb, taus[1], G1, Ti - accrual)
  )
}

# Drifts and correlations at (na, nc); order Z1(tau1), Z2(tau1), Z2(tau2).
case_at_n <- function(q, na, nc) {
  V2 <- q$Sa2 / na + q$Sc2 / nc
  V1 <- q$sa1 / na + q$sc1 / nc
  f1 <- V2[1, 1] / V1
  rho2 <- cov2cor(V2)[1, 2]
  r <- sqrt(f1)
  list(
    f1 = f1, rho2 = rho2,
    mean = c(q$delta[1] / sqrt(V1), q$delta / sqrt(diag(V2))),
    corr = matrix(c(1, r, r * rho2, r, 1, rho2, r * rho2, rho2, 1), 3)
  )
}

# Boundaries under H0; free of n for a fixed allocation ratio.
case_bounds <- function(tb = t_breaks, Ti = T_int) {
  s0 <- case_at_n(case_quantities(c(1, 1, 1), tb, Ti), 1, 1)
  of <- .of_bounds(s0$f1, alpha)
  fwer <- function(c2) {
    1 - .pmv(upper = c(of$u[1], c2, c2), corr = s0$corr) - alpha
  }
  list(
    z = qnorm(1 - alpha),
    dunnett = .qmv_max(1 - alpha, s0$corr[2:3, 2:3]),
    u = of$u, spend1 = of$spend1,
    c2 = uniroot(fwer, c(1, 6), tol = 1e-10)$root,
    f1_H0 = s0$f1, rho2_H0 = s0$rho2
  )
}

case_power <- function(hr, N, b = bounds, tb = t_breaks, Ti = T_int) {
  s <- case_at_n(case_quantities(hr, tb, Ti), N / 2, N / 2)
  m <- s$mean
  C <- s$corr
  # H01 rejected at the final only, and H02 rejected at the final
  p_fin <- .pmv(lower = c(-Inf, b$u[2], b$z), upper = c(b$u[1], Inf, Inf),
                mean = m, corr = C)
  # H01 rejected at the interim, and H02 rejected at the final
  p_int <- .pmv(lower = c(b$u[1], b$z), mean = m[c(1, 3)],
                corr = C[c(1, 3), c(1, 3)])
  c(
    D1_tau1 = 1 - pnorm(b$z - m[2]),
    D1_tau2 = 1 - pnorm(b$z - m[3]),
    D2 = 1 - .pmv(upper = rep(b$dunnett, 2), mean = m[2:3], corr = C[2:3, 2:3]),
    D3 = 1 - .pmv(upper = b$u, mean = m[1:2], corr = C[1:2, 1:2]),
    D4 = 1 - .pmv(upper = c(b$u[1], b$c2, b$c2), mean = m, corr = C),
    stop_int = 1 - pnorm(b$u[1] - m[1]), # D3 and D4 share the interim test
    Ra = p_fin,
    Rb = p_fin + p_int
  )
}

bounds <- case_bounds()
