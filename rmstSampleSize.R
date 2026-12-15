################################################################################
# Sample size and interim timing for RMST designs (Sections sec:ssize and
# sec:gsdssize).
#
# Three things are computed here that the rest of the code base does not do.
#
# (1) Sample size. Every design in this project has a variance of the form
#     var(delta_hat) = sigma_a^2(tau;T)/na + sigma_c^2(tau;T)/nc, where the
#     sigma^2 are per-patient quantities free of n. Consequently the
#     information fractions f_k, the cross-tau correlation rho, and hence the
#     whole correlation matrix of the group sequential Dunnett vector, are all
#     free of n, and so are the boundaries. Power therefore depends on n only
#     through the scalar sqrt(n) multiplying a fixed drift direction, and the
#     sample size is a one-dimensional root-find. For the fixed design it is a
#     closed form.
#
# (2) Interim timing. For RMST the interim design parameter is a CALENDAR time
#     T_int, not a patient or event count (Remark rem:events of the manuscript).
#     rmst_interim_time() inverts f(tau; T_int) = f_target over the admissible
#     window; rmst_enrolled() and rmst_events() then map T_int to the
#     operational quantities a protocol has to state. rmst_interim_time_risk()
#     gives the earliest interim with an adequate risk set at the longest tau.
#
# (3) Power of all candidate designs (fixed, Dunnett, GSD, GSD-Dunnett and the
#     hierarchical strategies) from one set of per-patient covariance factors,
#     with the interim cross-tau correlation rho_1 computed under the interim
#     censoring distribution (Appendix app:rho).
#
# Sourcing this file has no side effects. The case study (Section sec:case)
# is in example_trial_designs.R and gsd_interim_tradeoff.R.
################################################################################

suppressMessages({
  library(gsDesign)
  library(mvtnorm)
})

# Brings rmstpow_multi(), rmst_cov_arm_multi(), .rmst_pieces_setup(), .Qk().
source("dunnettTheoreticalMultiPiece.R")

################################################################################
# Part 1: multi-piece variance and cross-tau covariance under a general
# censoring survival G.
#
# multiPiecePowerCalculation.R hard-wires G(u) = exp(-lmdc u). Under staggered
# accrual the censoring survival at a calendar-time snapshot is not
# exponential, so the integrands are repeated here with G supplied as a
# function. The piece setup itself is reused unchanged.
################################################################################

#' Exponential censoring survival (the case covered by the existing code).
G_exp <- function(lmdc = 0) {
  force(lmdc)
  function(t) exp(-lmdc * t)
}

#' Accrual-induced censoring survival at calendar time T_cal, eq. (Gaccrual):
#' G_T(t) = A_T(t) exp(-lmdc t) with A_T(t) = min(max((T_cal - t)/A, 0), 1),
#' for uniform enrolment over (0, A).
G_stagger <- function(T_cal, accrual, lmdc = 0) {
  force(T_cal); force(accrual); force(lmdc)
  function(t) pmin(pmax((T_cal - t) / accrual, 0), 1) * exp(-lmdc * t)
}

# Integrand q(u,tau_a) q(u,tau_b) lambda(u) / [S(u) G(u)] on piece k.
# setup_a and setup_b share hazards and break-points on [0, tau_a] when
# tau_a <= tau_b, so a single piece index serves both (see the header of
# dunnettTheoreticalMultiPiece.R).
.CovQk_G <- function(u, k, setup_a, setup_b, Gfun) {
  lmd_k <- setup_a$lmd[k]
  t_km1 <- setup_a$t_lower[k]
  M_km1 <- setup_a$M_prev[k]

  A_a <- M_km1 * exp(-lmd_k * (u - t_km1)) *
    (1 - exp(-lmd_k * (setup_a$t_upper[k] - u))) / lmd_k
  A_b <- M_km1 * exp(-lmd_k * (u - t_km1)) *
    (1 - exp(-lmd_k * (setup_b$t_upper[k] - u))) / lmd_k

  h_a <- A_a + setup_a$C[k]
  h_b <- A_b + setup_b$C[k]

  num <- h_a * h_b * lmd_k
  den <- M_km1 * exp(-lmd_k * (u - t_km1)) * Gfun(u)
  num / den
}

#' n * cov(theta_hat(tau_a), theta_hat(tau_b)) for one arm under Gfun.
#' tau_a = tau_b gives n * var, i.e. sigma^2(tau; T).
#' `extra_bp` adds integration knots; for G_stagger() pass T_cal - accrual,
#' where A_T(t) has its kink.
sigma2_cross_G <- function(lmds, t_breaks, tau_a, tau_b, Gfun, extra_bp = NULL) {
  if (tau_a > tau_b) {
    tmp <- tau_a; tau_a <- tau_b; tau_b <- tmp
  }
  if (is.null(t_breaks)) t_breaks <- numeric(0)
  setup_a <- .rmst_pieces_setup(lmds, t_breaks, tau_a)
  setup_b <- .rmst_pieces_setup(lmds, t_breaks, tau_b)

  total <- 0
  for (k in seq_len(setup_a$K)) {
    lo <- setup_a$t_lower[k]
    hi <- setup_a$t_upper[k]
    knots <- sort(unique(c(lo, extra_bp[extra_bp > lo & extra_bp < hi], hi)))
    for (i in seq_len(length(knots) - 1L)) {
      total <- total + integrate(
        f = .CovQk_G,
        lower = knots[i], upper = knots[i + 1L],
        k = k, setup_a = setup_a, setup_b = setup_b, Gfun = Gfun,
        rel.tol = 1e-9
      )$value
    }
  }
  total
}

#' sigma^2(tau; T) for one arm: the per-patient variance factor.
sigma2_arm_G <- function(lmds, t_breaks, tau, Gfun, extra_bp = NULL) {
  sigma2_cross_G(lmds, t_breaks, tau, tau, Gfun, extra_bp)
}

#' theta(tau) for one arm, eq. (thetaK). Free of the censoring distribution.
rmst_theta <- function(lmds, t_breaks, tau) {
  if (is.null(t_breaks)) t_breaks <- numeric(0)
  .rmst_pieces_setup(lmds, t_breaks, tau)$theta
}

################################################################################
# Part 2: fixed-design sample size in closed form (eq. (ssize))
#
#   n_c = (z_{1-alpha/sides} + z_{1-beta})^2 (sigma_a^2/r + sigma_c^2) / delta^2
#
# with r = na/nc. Under saturation (T_final >= A + tau, no dropout) the sigma^2
# are the dropout-only integrals and no calendar time enters at all.
################################################################################
rmst_ssize_fixed <- function(lmd_a, lmd_c, t_breaks = NULL, tau,
                             Gfun = G_exp(0), extra_bp = NULL,
                             alpha = 0.025, beta = 0.2, sides = 1L, r = 1) {
  stopifnot(sides %in% c(1L, 2L), r > 0)
  s2a <- sigma2_arm_G(lmd_a, t_breaks, tau, Gfun, extra_bp)
  s2c <- sigma2_arm_G(lmd_c, t_breaks, tau, Gfun, extra_bp)
  delta <- rmst_theta(lmd_a, t_breaks, tau) - rmst_theta(lmd_c, t_breaks, tau)
  if (delta <= 0) stop("delta(tau) <= 0: no sample size attains the target power.")

  z_a <- qnorm(1 - alpha / sides)
  z_b <- qnorm(1 - beta)
  nc <- (z_a + z_b)^2 * (s2a / r + s2c) / delta^2
  na <- r * nc

  list(
    nc = nc, na = na, n_total = na + nc,
    nc_ceiling = ceiling(nc), na_ceiling = ceiling(na),
    n_total_ceiling = ceiling(nc) + ceiling(na),
    delta = delta, sigma2_a = s2a, sigma2_c = s2c
  )
}

################################################################################
# Part 3: information fraction, interim calendar time, operational quantities
################################################################################

#' Information fraction f(tau) = var(delta_2(tau)) / var(delta_1(tau)),
#' eq. (finfo). Free of n, so no sample size is needed.
rmst_info_fraction <- function(lmd_a, lmd_c, t_breaks = NULL, tau,
                               accrual, T_int, T_final, lmdc = 0, r = 1) {
  var_at <- function(T_cal) {
    G <- G_stagger(T_cal, accrual, lmdc)
    bp <- T_cal - accrual
    sigma2_arm_G(lmd_a, t_breaks, tau, G, bp) / r +
      sigma2_arm_G(lmd_c, t_breaks, tau, G, bp)
  }
  if (T_int <= tau) return(0) # not estimable (Remark rem:followup)
  var_at(T_final) / var_at(T_int)
}

#' Solve f(tau; T_int) = f_target for the interim calendar time.
#' The search interval defaults to the admissible window
#' (tau_max, accrual + tau), where tau_max is the largest truncation time that
#' must be estimable at the interim.
rmst_interim_time <- function(lmd_a, lmd_c, t_breaks = NULL, tau,
                              accrual, T_final, f_target, lmdc = 0, r = 1,
                              tau_max = tau, tol = 1e-6) {
  lo <- tau_max * (1 + 1e-6)
  hi <- accrual + tau
  if (hi <= lo) {
    stop("Admissible window is empty: accrual + tau <= tau_max. ",
         "Eq. (window) requires accrual > tau_max - tau.")
  }
  g <- function(T_int) {
    rmst_info_fraction(lmd_a, lmd_c, t_breaks, tau, accrual,
                       T_int, T_final, lmdc, r) - f_target
  }
  if (g(lo) > 0) stop("f_target is below the value attainable at the lower ",
                      "edge of the admissible window.")
  if (g(hi) < 0) stop("f_target is not attainable below T_int = accrual + tau ",
                      "(f = 1 beyond that point, Remark rem:followup).")
  uniroot(g, c(lo, hi), tol = tol)$root
}

#' Expected number enrolled by calendar time T under uniform accrual.
rmst_enrolled <- function(n_total, accrual, T_cal) {
  n_total * min(max(T_cal / accrual, 0), 1)
}

#' Expected number of events by calendar time T.
rmst_events <- function(lmd_a, lmd_c, t_breaks = NULL, na, nc,
                        accrual, T_cal, lmdc = 0) {
  if (is.null(t_breaks)) t_breaks <- numeric(0)
  A_T <- function(u) pmin(pmax((T_cal - u) / accrual, 0), 1)
  one_arm <- function(lmds, n) {
    bps <- sort(unique(c(0, t_breaks[t_breaks < T_cal], T_cal - accrual, T_cal)))
    bps <- bps[bps >= 0 & bps <= T_cal]
    haz <- function(u) {
      idx <- findInterval(u, t_breaks) + 1L
      lmds[pmin(idx, length(lmds))]
    }
    Sfun <- function(u) {
      vapply(u, function(uu) {
        exp(-sum(vapply(seq_along(lmds), function(j) {
          lo <- if (j == 1L) 0 else t_breaks[j - 1L]
          hi <- if (j > length(t_breaks)) Inf else t_breaks[j]
          lmds[j] * max(min(uu, hi) - lo, 0)
        }, numeric(1))))
      }, numeric(1))
    }
    tot <- 0
    for (i in seq_len(length(bps) - 1L)) {
      tot <- tot + integrate(
        function(u) Sfun(u) * haz(u) * A_T(u) * exp(-lmdc * u),
        lower = bps[i], upper = bps[i + 1L], rel.tol = 1e-8
      )$value
    }
    n * tot
  }
  one_arm(lmd_a, na) + one_arm(lmd_c, nc)
}

#' Expected number of patients in one arm still at risk at study time tau at
#' calendar time T: n * S(tau) * exp(-lmdc tau) * A_T(tau). This is the risk
#' set the interim Kaplan-Meier curve rests on at its right end
#' (Remark rem:followup).
rmst_at_risk <- function(lmds, t_breaks = NULL, n, accrual, T_cal, tau,
                         lmdc = 0) {
  if (is.null(t_breaks)) t_breaks <- numeric(0)
  S_tau <- exp(-sum(vapply(seq_along(lmds), function(j) {
    lo <- if (j == 1L) 0 else t_breaks[j - 1L]
    hi <- if (j > length(t_breaks)) Inf else t_breaks[j]
    lmds[j] * max(min(tau, hi) - lo, 0)
  }, numeric(1))))
  n * S_tau * exp(-lmdc * tau) * min(max((T_cal - tau) / accrual, 0), 1)
}

#' Earliest interim calendar time at which at least m_min patients of the arm
#' with hazards `lmds` are expected to be at risk at tau. Under uniform accrual
#' A_T(tau) = (T - tau)/A is linear, so the solution is explicit.
rmst_interim_time_risk <- function(lmds, t_breaks = NULL, n, accrual, tau,
                                   lmdc = 0, m_min = 20) {
  full <- rmst_at_risk(lmds, t_breaks, n, accrual, accrual + tau, tau, lmdc)
  if (full < m_min) {
    stop("Even with the whole cohort followed to tau, fewer than m_min ",
         "patients are expected at risk; increase n or reduce tau.")
  }
  tau + accrual * m_min / full
}

################################################################################
# Part 4: design quantities and the power of the candidate designs
#
# All designs are evaluated from ONE set of per-patient covariance factors:
# for each arm, n * cov(theta_hat(tau_a), theta_hat(tau_b)) at the interim
# (censoring G_{T_int} of eq. Gaccrual) and at the final analysis. Every
# correlation -- f_k, the interim rho_1 and the final rho_2 -- is a ratio of
# these factors and does not depend on n, so a sample size search only
# rescales them.
#
# Correlation matrix of (Z1(tau1), Z1(tau2), Z2(tau1), Z2(tau2)), with
# subscript = analysis (1 interim, 2 final):
#   interim pair        rho_1   (interim censoring; NOT rho_2)
#   final pair          rho_2
#   same tau, 2 looks   sqrt(f_k)
#   mixed               sqrt(f_k) rho_2 (independent increments)
# See eq. (Zdist) and Appendix app:rho.
#
# One-rho simplification. A planner who sets rho_1 := rho_2 needs only the
# fixed-design correlation (elementary closed form, free of T_int). Every
# design is also evaluated this way, with suffixes
#   *_1rho_calc  the value the one-rho planner computes (one-rho matrix);
#   *_1rho       the TRUE operating characteristic of the one-rho boundaries
#                (only D4: its interim boundary c1 depends on the interim
#                correlation; the OF boundaries of D3/Ra/Rb do not).
# The one-rho matrix is a valid correlation matrix only if
#   rho_2 <= sqrt{(1 - f1)(1 - f2)} / (1 - sqrt(f1 f2))
# (V1 - V2 must be PSD). The bound is close to 1 when f1 ~ f2 but falls fast
# once f1 -> 1 with f2 < f1, i.e. for an interim after the end of accrual;
# there the one-rho quantities are NA.
#
# Multivariate normal probabilities use the deterministic Miwa algorithm, so
# every power and sample size is reproducible to the last digit (the default
# randomized Genz-Bretz made the D4 sample size vary between runs).
################################################################################
.mvn_alg <- Miwa(steps = 128)

.pmv <- function(lower = -Inf, upper = Inf, mean = 0, corr) {
  k <- nrow(corr)
  lower <- rep_len(lower, k); upper <- rep_len(upper, k)
  mean <- rep_len(mean, k)
  pmvnorm(lower = lower, upper = upper, mean = mean, corr = corr,
          algorithm = .mvn_alg)[1]
}

.qmv_max <- function(p, corr) {
  qmvnorm(p, corr = corr, tail = "lower.tail", algorithm = .mvn_alg)$quantile
}

# n * cov matrix of (theta_hat(tau_1), ..., theta_hat(tau_K)) for one arm.
.cov_factor <- function(lmds, t_breaks, taus, Gfun, extra_bp) {
  K <- length(taus)
  M <- matrix(0, K, K)
  for (a in seq_len(K)) {
    for (b in a:K) {
      M[a, b] <- M[b, a] <-
        sigma2_cross_G(lmds, t_breaks, taus[a], taus[b], Gfun, extra_bp)
    }
  }
  M
}

#' Per-patient design quantities for truncation times `taus`.
#' With accrual = NULL only the final analysis is set up, under the
#' dropout-only censoring G(t) = exp(-lmdc t) (fixed designs, or a final
#' analysis at the saturation point T_final >= accrual + max(taus)).
rmst_design_quantities <- function(lmd_a, lmd_c, t_breaks, taus,
                                   accrual = NULL, T_int = NULL,
                                   T_final = NULL, lmdc = 0) {
  if (is.null(t_breaks)) t_breaks <- numeric(0)
  delta <- vapply(taus, function(tt) {
    rmst_theta(lmd_a, t_breaks, tt) - rmst_theta(lmd_c, t_breaks, tt)
  }, numeric(1))
  if (is.null(accrual)) {
    G2 <- G_exp(lmdc); bp2 <- NULL
  } else {
    G2 <- G_stagger(T_final, accrual, lmdc); bp2 <- T_final - accrual
  }
  q <- list(
    taus = taus, delta = delta,
    Sa2 = .cov_factor(lmd_a, t_breaks, taus, G2, bp2),
    Sc2 = .cov_factor(lmd_c, t_breaks, taus, G2, bp2)
  )
  if (!is.null(accrual)) {
    if (T_int <= max(taus)) stop("T_int must exceed max(taus) (Remark rem:followup).")
    G1 <- G_stagger(T_int, accrual, lmdc); bp1 <- T_int - accrual
    q$Sa1 <- .cov_factor(lmd_a, t_breaks, taus, G1, bp1)
    q$Sc1 <- .cov_factor(lmd_c, t_breaks, taus, G1, bp1)
  }
  q
}

# Covariance matrices, information fractions, correlations and drifts at a
# given (na, nc).
.at_n <- function(q, na, nc) {
  V2 <- q$Sa2 / na + q$Sc2 / nc
  out <- list(V2 = V2, ncp2 = q$delta / sqrt(diag(V2)),
              rho2 = if (length(q$taus) > 1) cov2cor(V2)[1, 2] else NA)
  if (!is.null(q$Sa1)) {
    V1 <- q$Sa1 / na + q$Sc1 / nc
    out$V1 <- V1
    out$f <- diag(V2) / diag(V1)
    out$ncp1 <- q$delta / sqrt(diag(V1))
    out$rho1 <- if (length(q$taus) > 1) cov2cor(V1)[1, 2] else NA
  }
  out
}

.corr4 <- function(f, rho1, rho2) {
  C <- diag(4) # order: Z1(tau1), Z1(tau2), Z2(tau1), Z2(tau2)
  C[1, 2] <- C[2, 1] <- rho1
  C[3, 4] <- C[4, 3] <- rho2
  C[1, 3] <- C[3, 1] <- sqrt(f[1])
  C[2, 4] <- C[4, 2] <- sqrt(f[2])
  C[1, 4] <- C[4, 1] <- sqrt(f[1]) * rho2
  C[2, 3] <- C[3, 2] <- sqrt(f[2]) * rho2
  C
}

# Classical two-look O'Brien-Fleming boundaries u = (C/sqrt(f), C), with C
# solving P(Z1 > C/sqrt(f) or Z2 > C) = alpha; identical to gsDesign(k = 2,
# test.type = 1, sfu = "OF") but stable as f -> 1, where gsDesign's internal
# sample-size search fails.
.of_bounds <- function(f, alpha) {
  R <- matrix(c(1, sqrt(f), sqrt(f), 1), 2)
  g <- function(C) 1 - .pmv(upper = c(C / sqrt(f), C), corr = R) - alpha
  C <- uniroot(g, c(qnorm(1 - alpha), 6), tol = 1e-10)$root
  list(u = c(C / sqrt(f), C), spend1 = 1 - pnorm(C / sqrt(f)))
}

#' Boundaries of every design, calibrated under H0 (q0 = quantities with the
#' active arm equal to control). They depend on the allocation ratio only.
rmst_design_bounds <- function(q0, alpha = 0.025, r = 1) {
  s <- .at_n(q0, r, 1)
  b <- list(z = qnorm(1 - alpha))
  if (length(q0$taus) > 1) {
    b$dunnett <- .qmv_max(1 - alpha, matrix(c(1, s$rho2, s$rho2, 1), 2))
  }
  if (!is.null(s$f)) {
    b$gsd <- lapply(s$f, .of_bounds, alpha = alpha) # per truncation time
    if (length(q0$taus) > 1) {
      spend1 <- b$gsd[[1]]$spend1 # OF increment on the primary scale
      gs_dunnett <- function(C0) {
        # The one-rho matrix is not always a correlation matrix (see Part 4
        # header); its boundaries are then undefined.
        if (min(eigen(C0, symmetric = TRUE, only.values = TRUE)$values) < 0) {
          return(c(c1 = NA_real_, c2 = NA_real_))
        }
        c1 <- .qmv_max(1 - spend1, C0[1:2, 1:2])
        fwer <- function(c2) 1 - .pmv(upper = c(c1, c1, c2, c2), corr = C0) - alpha
        c(c1 = c1, c2 = uniroot(fwer, c(1, 6), tol = 1e-10)$root)
      }
      b$gsd_dunnett <- gs_dunnett(.corr4(s$f, s$rho1, s$rho2))
      b$gsd_dunnett_1rho <- gs_dunnett(.corr4(s$f, s$rho2, s$rho2))
    }
  }
  b
}

#' Operating characteristics of all designs under the quantities q (the
#' design alternative) at (na, nc), with boundaries b from rmst_design_bounds.
#'   D1_tau1, D1_tau2  fixed design, one truncation time
#'   D2                fixed design, single-step Dunnett over both
#'   D3                GSD at tau1 (OF)
#'   D4                GSD Dunnett: max_k Z_l(tau_k) against c_l
#'   H01, Ra, Rb       hierarchical strategies of Section sec:gsd2
#'   *_int             probability of rejecting (stopping) at the interim
#'   *_1rho, *_1rho_calc  one-rho simplification (see Part 4 header)
rmst_design_power <- function(q, b, na, nc) {
  s <- .at_n(q, na, nc)
  out <- c(D1_tau1 = 1 - pnorm(b$z - s$ncp2[1]))
  if (length(q$taus) > 1) {
    R2 <- matrix(c(1, s$rho2, s$rho2, 1), 2)
    out["D1_tau2"] <- 1 - pnorm(b$z - s$ncp2[2])
    out["D2"] <- 1 - .pmv(upper = rep(b$dunnett, 2), mean = s$ncp2, corr = R2)
  }
  if (!is.null(s$f)) {
    u <- b$gsd[[1]]$u
    R <- matrix(c(1, sqrt(s$f[1]), sqrt(s$f[1]), 1), 2)
    m <- c(s$ncp1[1], s$ncp2[1])
    out["D3_int"] <- 1 - pnorm(u[1] - m[1])
    out["D3"] <- 1 - .pmv(upper = u, mean = m, corr = R)
    if (length(q$taus) > 1) {
      C <- .corr4(s$f, s$rho1, s$rho2)
      C_1rho <- .corr4(s$f, s$rho2, s$rho2)
      m4 <- c(s$ncp1, s$ncp2)
      d4_int <- function(cc, C) {
        1 - .pmv(upper = rep(cc[1], 2), mean = m4[1:2], corr = C[1:2, 1:2])
      }
      d4 <- function(cc, C) {
        1 - .pmv(upper = c(cc[1], cc[1], cc[2], cc[2]), mean = m4, corr = C)
      }
      out["D4_int"] <- d4_int(b$gsd_dunnett, C)
      out["D4"] <- d4(b$gsd_dunnett, C)
      # Hierarchical strategies: OF boundaries u_lk per hypothesis.
      u1 <- b$gsd[[1]]$u; u2 <- b$gsd[[2]]$u
      # index: 1 Z1(tau1), 2 Z1(tau2), 3 Z2(tau1), 4 Z2(tau2)
      hier <- function(C) {
        p_a1 <- .pmv(lower = c(u1[1], u2[1]), mean = m4[1:2], corr = C[1:2, 1:2])
        p_a2 <- .pmv(lower = c(-Inf, u1[2], u2[2]), upper = c(u1[1], Inf, Inf),
                     mean = m4[c(1, 3, 4)], corr = C[c(1, 3, 4), c(1, 3, 4)])
        p_b3 <- .pmv(lower = c(u1[1], -Inf, u2[2]), upper = c(Inf, u2[1], Inf),
                     mean = m4[c(1, 2, 4)], corr = C[c(1, 2, 4), c(1, 2, 4)])
        c(Ra = p_a1 + p_a2, Rb = p_a1 + p_a2 + p_b3)
      }
      h <- hier(C)
      out["H01"] <- out[["D3"]]
      out["Ra"] <- h[["Ra"]]
      out["Rb"] <- h[["Rb"]]
      # One-rho simplification: true OC of the one-rho D4 boundaries, and the
      # values a one-rho planner computes.
      cc1 <- b$gsd_dunnett_1rho
      valid_1rho <- !anyNA(cc1) &&
        min(eigen(C_1rho, symmetric = TRUE, only.values = TRUE)$values) >= 0
      if (!valid_1rho) cc1 <- c(NA_real_, NA_real_)
      na_if <- function(fun, ...) if (valid_1rho) fun(...) else NA_real_
      out["D4_1rho_int"] <- na_if(d4_int, cc1, C)
      out["D4_1rho"] <- na_if(d4, cc1, C)
      out["D4_1rho_calc"] <- na_if(d4, cc1, C_1rho)
      h1 <- if (valid_1rho) hier(C_1rho) else c(Ra = NA_real_, Rb = NA_real_)
      out["Ra_1rho_calc"] <- h1[["Ra"]]
      out["Rb_1rho_calc"] <- h1[["Rb"]]
    }
  }
  out
}

################################################################################
# Part 5: sample size by root-finding
#
# For D1-D4 the boundaries are free of n and the drift is sqrt(n) times a fixed
# non-negative direction, so power is monotone in n and bisection applies. The
# hierarchical R_a(H02), R_b(H02) are reported at the chosen n, not solved for.
################################################################################

#' Total sample size (1:1) attaining `target_power`; pow_fun takes (na, nc).
rmst_ssize_root <- function(pow_fun, target_power = 0.8,
                            n_lo = 20, n_hi = 20000) {
  g <- function(N) pow_fun(N / 2, N / 2) - target_power
  if (g(n_hi) < 0) stop("Target power is not attainable at N = ", n_hi, ".")
  if (g(n_lo) > 0) return(n_lo)
  N <- uniroot(g, c(n_lo, n_hi), tol = 1e-6)$root
  2 * ceiling(N / 2)
}

################################################################################
# Part 6: calendar-time interim trade-off
#
# For an interim at calendar time T_int (inside the window tau_max < T_int <
# accrual + tau1), the early-stopping benefit is measured on the calendar, not
# in information time:
#   duration saved   p_int(T) * (T_final - T) / T_final
#   patients saved   p_int(T) * max(0, 1 - T / accrual)
# p_int is the interim rejection probability under the design alternative.
################################################################################
rmst_interim_sweep <- function(lmd_a, lmd_c, t_breaks, taus, accrual, T_final,
                               lmdc, na, nc, T_grid, alpha = 0.025) {
  do.call(rbind, lapply(T_grid, function(Ti) {
    qa <- rmst_design_quantities(lmd_a, lmd_c, t_breaks, taus, accrual, Ti,
                                 T_final, lmdc)
    q0 <- rmst_design_quantities(lmd_c, lmd_c, t_breaks, taus, accrual, Ti,
                                 T_final, lmdc)
    b <- rmst_design_bounds(q0, alpha)
    pw <- rmst_design_power(qa, b, na, nc)
    s <- .at_n(qa, na, nc)
    data.frame(
      T_int = Ti, f1 = s$f[1], f2 = s$f[2], rho1 = s$rho1, rho2 = s$rho2,
      at_risk_c = rmst_at_risk(lmd_c, t_breaks, nc, accrual, Ti, max(taus), lmdc),
      D3 = pw[["D3"]], D3_int = pw[["D3_int"]],
      D4 = pw[["D4"]], D4_int = pw[["D4_int"]],
      dur_saved_D3 = pw[["D3_int"]] * (T_final - Ti) / T_final,
      dur_saved_D4 = pw[["D4_int"]] * (T_final - Ti) / T_final,
      pat_saved_D3 = pw[["D3_int"]] * max(0, 1 - Ti / accrual),
      pat_saved_D4 = pw[["D4_int"]] * max(0, 1 - Ti / accrual)
    )
  }))
}
