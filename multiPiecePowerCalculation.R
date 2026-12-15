# Multi-piece exponential RMST power calculation.
#
# Generalization of `updatedPowerCalculation.R` (two-piece) to K-piece
# piecewise-exponential survival (eqs. (thetaK)-(sigmaK) of the manuscript)
#
# Notation (per arm, dropping the arm index):
#   - K pieces with hazards lambda_1, ..., lambda_K on intervals
#     (t_{k-1}, t_k], with t_0 = 0 and t_K = tau.
#   - d_k = t_k - t_{k-1}
#   - M_k = S(t_k) = exp(-sum_{l=1..k} lambda_l d_l), M_0 = 1.
#   - theta(tau) = sum_{k=1..K} M_{k-1} (1 - exp(-lambda_k d_k)) / lambda_k
#   - h_k(t) = int_t^{t_k} S(u) du + C_k for t in (t_{k-1}, t_k], where
#       C_k = sum_{j=k+1..K} M_{j-1} (1 - exp(-lambda_j d_j)) / lambda_j
#       (and C_K = 0), and
#       int_t^{t_k} S(u) du
#         = M_{k-1} exp(-lambda_k (t - t_{k-1}))
#           * (1 - exp(-lambda_k (t_k - t))) / lambda_k.
#   - sigma^2(tau) = sum_{k=1..K}
#       int_{t_{k-1}}^{t_k}
#         h_k(u)^2 * lambda_k /
#         [ M_{k-1} exp(-lambda_k (u - t_{k-1})) * exp(-lambda_c u) ] du.
#
# Edge cases handled:
#   * K = 1 (single exponential, no change-points).
#   * tau < t_1 (tau falls before any change-point -> effectively K_eff = 1).
#   * tau equal to a change-point (that break collapses and K_eff drops).
#   * tau falling inside an interior piece (that piece is truncated at tau).
#   * tau > t_{K-1} but no explicit t_K provided (the last supplied hazard
#     continues to tau).
#   * lmdc = 0 (no censoring) and lmdc > 0 (exponential censoring).

# -------------------------------------------------------------------------
# Arm-level setup: given K hazards and K-1 interior break-points, truncate
# at tau, and precompute everything needed for the RMST and variance.
# -------------------------------------------------------------------------
.rmst_pieces_setup <- function(lmds, t_breaks, tm) {
  stopifnot(length(tm) == 1, tm > 0)
  stopifnot(length(lmds) >= 1, all(lmds > 0))

  K_total <- length(lmds)
  if (K_total == 1) {
    t_breaks <- numeric(0)
  } else {
    stopifnot(length(t_breaks) == K_total - 1)
    if (is.unsorted(t_breaks, strictly = TRUE)) {
      stop("`t_breaks` must be strictly increasing.")
    }
    stopifnot(all(t_breaks > 0))
  }

  # Only keep break-points strictly inside (0, tm). Everything at or beyond
  # tm is irrelevant because the integration stops at tm.
  keep <- t_breaks < tm
  eff_breaks <- t_breaks[keep]
  K <- length(eff_breaks) + 1L
  lmd_eff <- lmds[seq_len(K)]

  t_lower <- c(0, eff_breaks)
  t_upper <- c(eff_breaks, tm)
  d <- t_upper - t_lower

  # M_{k-1} for k = 1,...,K, i.e. S at the left edge of each piece.
  cum <- cumsum(lmd_eff * d)
  M_prev <- c(1, exp(-cum[-K])) # length K: M_0, M_1, ..., M_{K-1}

  # Contribution of each piece to the RMST integral.
  piece_int <- M_prev * (1 - exp(-lmd_eff * d)) / lmd_eff # length K
  theta <- sum(piece_int)

  # C_k = sum over pieces strictly after k (C_K = 0).
  tail_sum <- rev(cumsum(rev(piece_int)))
  C <- tail_sum - piece_int

  list(
    K = K,
    lmd = lmd_eff,
    t_lower = t_lower,
    t_upper = t_upper,
    d = d,
    M_prev = M_prev,
    theta = theta,
    C = C
  )
}

# Integrand for piece k: h_k(u)^2 * lambda_k / [ S(u) G(u) ].
.Qk <- function(u, k, setup, lmdc) {
  lmd_k <- setup$lmd[k]
  t_km1 <- setup$t_lower[k]
  t_k <- setup$t_upper[k]
  M_km1 <- setup$M_prev[k]
  C_k <- setup$C[k]

  # First term of h_k(u): integral of S from u to t_k.
  A <- M_km1 * exp(-lmd_k * (u - t_km1)) *
    (1 - exp(-lmd_k * (t_k - u))) / lmd_k

  h <- A + C_k
  num <- h^2 * lmd_k
  den <- M_km1 * exp(-lmd_k * (u - t_km1)) * exp(-lmdc * u)
  num / den
}

# sigma^2(tau) for one arm (before dividing by n).
.sigma2_arm <- function(setup, lmdc) {
  total <- 0
  for (k in seq_len(setup$K)) {
    val <- integrate(
      f = .Qk,
      lower = setup$t_lower[k],
      upper = setup$t_upper[k],
      k = k,
      setup = setup,
      lmdc = lmdc,
      rel.tol = 1e-10
    )$value
    total <- total + val
  }
  total
}

# -------------------------------------------------------------------------
# Main user-facing function.
# -------------------------------------------------------------------------
# Arguments
#   lmd_a     : hazards for active arm, length K  (K >= 1)
#   lmd_c     : hazards for control arm, length K
#   t_breaks  : interior break-points, length K-1 (pass NULL or numeric(0)
#               when K = 1). Must be strictly increasing and positive.
#   tm        : truncation time tau (> 0).
#   lmdc      : censoring hazard (exponential). Use 0 for no censoring.
#   na, nc    : per-arm sample sizes.
#   alpha     : two-sided (or one-sided) significance level.
#   sides     : 1 or 2; matches updatedPowerCalculation.R defaults (2).
rmstpow_multi <- function(
  lmd_a,
  lmd_c,
  t_breaks = NULL,
  tm = 1.3,
  lmdc = 0,
  na = 150,
  nc = 150,
  alpha = 0.05,
  sides = 2L
) {
  K <- length(lmd_a)
  if (length(lmd_c) != K) {
    stop("`lmd_a` and `lmd_c` must have the same length (= number of pieces).")
  }
  if (is.null(t_breaks)) t_breaks <- numeric(0)
  stopifnot(sides %in% c(1L, 2L))
  stopifnot(lmdc >= 0, na > 0, nc > 0, alpha > 0, alpha < 1)

  setup_a <- .rmst_pieces_setup(lmd_a, t_breaks, tm)
  setup_c <- .rmst_pieces_setup(lmd_c, t_breaks, tm)

  sig_a <- .sigma2_arm(setup_a, lmdc) / na
  sig_c <- .sigma2_arm(setup_c, lmdc) / nc

  theta_a <- setup_a$theta
  theta_c <- setup_c$theta

  delta <- theta_a - theta_c
  var_delta <- sig_a + sig_c
  ncp <- delta / sqrt(var_delta)

  if (sides == 2L) {
    z_alpha <- qnorm(1 - alpha / 2)
    power <- 1 - pnorm(z_alpha - ncp) + pnorm(-z_alpha - ncp)
  } else {
    z_alpha <- qnorm(1 - alpha)
    power <- 1 - pnorm(z_alpha - ncp)
  }

  data.frame(
    statistics = ncp,
    power = power,
    delta = delta,
    var = var_delta,
    rmst_active = theta_a,
    rmst_control = theta_c,
    var_active = sig_a,
    var_control = sig_c,
    K_effective = setup_a$K
  )
}

# -------------------------------------------------------------------------
# Sanity checks: the multi-piece function must reproduce updatedPowerCalculation.R
# in the K = 2 case across all the edge cases the two-piece version supports.
# Guarded by `if (FALSE)` so sourcing this file has no side effects.
# -------------------------------------------------------------------------
if (FALSE) {
  source("updatedPowerCalculation.R")

  check <- function(label, two_piece, multi_piece, tol = 1e-8) {
    cols <- c(
      "statistics",
      "power",
      "delta",
      "var",
      "rmst_active",
      "rmst_control",
      "var_active",
      "var_control"
    )
    d <- max(abs(unlist(two_piece[cols]) - unlist(multi_piece[cols])))
    if (d >= tol) stop(label, ": max abs diff = ", signif(d, 3))
  }

  # 1. Standard case, tau > t1, different hazards in active arm.
  r1a <- rmstpow(
    lmd0 = 1,
    lmd1 = 1,
    lmd2 = 0.6,
    lmdc = 0,
    t1 = 1,
    tm = 1.3
  )
  r1b <- rmstpow_multi(
    lmd_a = c(1, 0.6),
    lmd_c = c(1, 1),
    t_breaks = 1,
    tm = 1.3,
    lmdc = 0
  )
  check("tau > t1, no censoring", r1a, r1b)

  # 2. tau < t1 -> effectively a single exponential piece.
  r2a <- rmstpow(
    lmd0 = 1,
    lmd1 = 0.8,
    lmd2 = 0.6,
    lmdc = 0,
    t1 = 1.5,
    tm = 1
  )
  r2b <- rmstpow_multi(
    lmd_a = c(0.8, 0.6),
    lmd_c = c(1, 1),
    t_breaks = 1.5,
    tm = 1,
    lmdc = 0
  )
  check("tau < t1", r2a, r2b)

  # 3. tau == t1 exactly.
  r3a <- rmstpow(
    lmd0 = 1,
    lmd1 = 0.9,
    lmd2 = 0.4,
    lmdc = 0,
    t1 = 1,
    tm = 1
  )
  r3b <- rmstpow_multi(
    lmd_a = c(0.9, 0.4),
    lmd_c = c(1, 1),
    t_breaks = 1,
    tm = 1,
    lmdc = 0
  )
  check("tau == t1", r3a, r3b)

  # 4. With exponential censoring.
  r4a <- rmstpow(
    lmd0 = 1,
    lmd1 = 1,
    lmd2 = 0.5,
    lmdc = 0.2,
    t1 = 1,
    tm = 2
  )
  r4b <- rmstpow_multi(
    lmd_a = c(1, 0.5),
    lmd_c = c(1, 1),
    t_breaks = 1,
    tm = 2,
    lmdc = 0.2
  )
  check("censoring, tau > t1", r4a, r4b)

  # 5. Unequal sample sizes.
  r5a <- rmstpow(
    lmd0 = 1,
    lmd1 = 1,
    lmd2 = 0.6,
    lmdc = 0,
    t1 = 1,
    tm = 1.5,
    na = 100,
    nc = 300
  )
  r5b <- rmstpow_multi(
    lmd_a = c(1, 0.6),
    lmd_c = c(1, 1),
    t_breaks = 1,
    tm = 1.5,
    lmdc = 0,
    na = 100,
    nc = 300
  )
  check("unequal na/nc", r5a, r5b)

  # 6. K = 1 (single exponential) -- should match a single-piece two-piece call.
  r6a <- rmstpow(
    lmd0 = 1,
    lmd1 = 0.5,
    lmd2 = 0.5,
    lmdc = 0,
    t1 = 5,
    tm = 1.3
  )
  r6b <- rmstpow_multi(
    lmd_a = 0.5,
    lmd_c = 1,
    t_breaks = NULL,
    tm = 1.3,
    lmdc = 0
  )
  check("K = 1 (single exponential)", r6a, r6b)

  # 7. Genuine multi-piece example (K = 4) -- no two-piece reference.
  r7 <- rmstpow_multi(
    lmd_a = c(1.0, 0.6, 0.4, 0.3),
    lmd_c = c(1.0, 1.0, 0.9, 0.8),
    t_breaks = c(0.5, 1.0, 1.5),
    tm = 2.0,
    lmdc = 0.1,
    na = 150,
    nc = 150
  )
  print(r7)

  # 8. tau lands inside an interior piece (truncates a middle interval).
  r8 <- rmstpow_multi(
    lmd_a = c(1.0, 0.6, 0.4),
    lmd_c = c(1.0, 1.0, 1.0),
    t_breaks = c(0.5, 1.0),
    tm = 0.8, # falls inside (0.5, 1.0)
    lmdc = 0
  )
  stopifnot(r8$K_effective == 2)
}
