################################################################################
# Simulation: why the interim and final cross-tau correlations differ
# (Appendix app:rho: closed form of rho_1 and rho_2; Appendix app:rhosim: this
# simulation).
#
# The 4x4 correlation matrix of eq. (Zdist) carries two cross-tau correlations:
#   rho_1 = corr(delta_hat_1(tau1), delta_hat_1(tau2))   at the interim,
#   rho_2 = corr(delta_hat_2(tau1), delta_hat_2(tau2))   at the final analysis.
# Both come from the same covariance integral (eq. (gamma)),
#   n cov(theta_hat(tau_a), theta_hat(tau_b))
#     = int_0^{tau_a} q(w,tau_a) q(w,tau_b) lambda(w) / {S(w) G_T(w)} dw,
# and differ only through the censoring survival G_T of eq. (Gaccrual):
#   final  (T_final >= A + tau2): G(w) = exp(-lmdc w),
#   interim (T_int):              G(w) = A_T(w) exp(-lmdc w),
# with A_T(w) = min{(T - w)_+ / A, 1}. The factor 1/A_T(w) grows with w, so it
# inflates var(delta_hat_1(tau2)), which integrates over (tau1, tau2], more
# than the covariance, which stops at tau1.
#
# This script
#   Part 1  implements the closed form of Appendix app:rho: under the PE model the
#           integrand is a sum of three exponentials divided by A_T(w), so each
#           piece integrates to exponentials (where A_T == 1) or to exponential
#           integrals Ei (where A_T(w) = (T - w)/A);
#   Part 2  checks it against the numerical integral of rmstSampleSize.R;
#   Part 3  simulates trials with staggered accrual and dropout, takes the
#           interim at a grid of calendar times T_int between tau2 and the
#           saturation point A + tau2, and compares the empirical correlation
#           of the KM-based RMST differences with the closed-form rho_1(T_int)
#           and rho_2. It also reports the empirical variance/covariance
#           inflation factors (interim / final), which show the mechanism:
#           var at tau2 inflates most, so rho_1 < rho_2;
#   Part 4  quantifies one consequence: the interim boundary of the group
#           sequential Dunnett test calibrated with rho_2 instead of rho_1;
#   Part 5  runs that test on the simulated trials with both calibrations:
#           two-rho (exact, rho_1 at the interim) and the one-rho
#           simplification rho_1 := rho_2, the fixed-design correlation that
#           needs no Ei terms and does not depend on T_int. Analytic FWER and
#           power of both, and the simulated rejection rates on the SAME
#           replicates (so their paired difference is precise).
#
# Design follows sim_gsd_multi_rmst_accrual.R: median 12 months in control,
# na = nc = 350, uniform accrual over A = 72 months, dropout 10% per year.
#   S1 diminishing: t1 = 12, tau = (12, 24), HR1 in {1, 0.5}
#   S2 delayed:     t1 = 6,  tau = (24, 36), HR2 in {1, 0.5}
# plus one moderate alternative per family for the power of Part 5 (hyp HA2,
# about 80% power at T_int = 54): HR1 = 0.7 (S1) and HR2 = 0.6 (S2).
#
# Output: res/results_cross_tau_rho.rds / .csv (per cell and T_int),
#         res/results_cross_tau_rho_dunnett.csv (Part 4),
#         res/results_cross_tau_rho_onerho.rds / .csv (Part 5).
# The figure is Block 10 of combinedPlots_all.R (res/plot_cross_tau_rho.png).
################################################################################
rm(list = ls())

suppressMessages({
  library(gsl) # expint_Ei
  library(PWEXP) # rpwexp
  library(parallel)
})

# Numerical reference integral (sigma2_cross_G, G_stagger) and the MVN helpers
# (.pmv, .qmv_max, .of_bounds) used in Part 4. Sourcing has no side effects.
source("rmstSampleSize.R")

################################################################################
# Parameters
################################################################################
med0 <- 12
lmd0 <- log(2) / med0
na <- 350
nc <- 350
lmdc <- -log(0.9) / 12 # dropout, 10% per year
accrual <- 72
alpha <- 0.025
Nsim <- 100000 # SE of an empirical corr near 0.9: (1 - rho^2)/sqrt(Nsim) ~ 0.0006
seed_base <- 20261019
n_cores <- max(1, detectCores() - 1)

# The HA2 cells come last so that cells 1-4 keep their seeds.
cells <- data.frame(
  scenario = c("S1_hr1_varies", "S1_hr1_varies", "S2_hr2_varies", "S2_hr2_varies",
               "S1_hr1_varies", "S2_hr2_varies"),
  hyp = c("H0", "HA", "H0", "HA", "HA2", "HA2"),
  hr1 = c(1, 0.5, 1, 1, 0.7, 1),
  hr2 = c(1, 1, 1, 0.5, 1, 0.6),
  t1 = c(12, 12, 6, 6, 12, 6),
  tau1 = c(12, 12, 24, 24, 12, 24),
  tau2 = c(24, 24, 36, 36, 24, 36)
)
# Interim grid: from just above tau2 to the saturation point A + tau2, where
# the interim duplicates the final analysis (Remark rem:followup).
T_grid <- list(
  S1_hr1_varies = seq(36, 96, by = 6),
  S2_hr2_varies = seq(54, 108, by = 6)
)

################################################################################
# Part 1: closed form of n cov(theta_hat(tau_a), theta_hat(tau_b)), App. app:rho
################################################################################

# RMST theta(t) of a PE model, eq. (thetaK).
theta_pe <- function(lmds, t_breaks, t) {
  lo <- c(0, t_breaks)
  hi <- c(t_breaks, Inf)
  len <- pmax(pmin(hi, t) - lo, 0)
  M <- exp(-cumsum(c(0, lmds * len)))[seq_along(lmds)] # S at piece start
  sum(M * (1 - exp(-lmds * len)) / lmds)
}

# J_T(beta; l, r) = int_l^r exp(beta w) / A_T(w) dw, eq. (Jclosed). A_T == 1 up to
# T - A and equals (T - w)/A after it; requires r < T (Remark rem:followup).
J_T <- function(beta, l, r, T_cal, accrual) {
  s <- min(max(l, T_cal - accrual), r) # kink of A_T inside [l, r]
  small <- abs(beta) < 1e-12
  out <- if (small) s - l else (exp(beta * s) - exp(beta * l)) / beta
  if (r > s) {
    out <- out + accrual * if (small) {
      log((T_cal - s) / (T_cal - r))
    } else {
      exp(beta * T_cal) *
        (expint_Ei(-beta * (T_cal - s)) - expint_Ei(-beta * (T_cal - r)))
    }
  }
  out
}

# n cov(theta_hat(tau_a), theta_hat(tau_b)) for one arm, eq. (gammasum), with the
# integral taken over [0, upper] (upper = tau_a gives the covariance itself;
# upper = tau1 with tau_a = tau_b = tau2 gives the part of var(tau2) that
# accrues on [0, tau1], used in the factorization eq. (rhofactor)).
kappa_pe <- function(lmds, t_breaks, tau_a, tau_b, lmdc, T_cal, accrual,
                     upper = min(tau_a, tau_b)) {
  th_a <- theta_pe(lmds, t_breaks, tau_a)
  th_b <- theta_pe(lmds, t_breaks, tau_b)
  lo <- c(0, t_breaks)
  hi <- c(t_breaks, Inf)
  total <- 0
  for (k in seq_along(lmds)) {
    if (lo[k] >= upper) break
    r <- min(hi[k], upper)
    lam <- lmds[k]
    M <- exp(-sum(lmds[seq_len(k - 1)] * (hi - lo)[seq_len(k - 1)])) # S(t_{k-1})
    th_lo <- theta_pe(lmds, t_breaks, lo[k])
    m <- M * exp(lam * lo[k]) # S(w) = m exp(-lam w) on piece k
    b_a <- th_a - th_lo - M / lam # q(w, tau) = S(w)/lam + b(tau), eq. (qaffine)
    b_b <- th_b - th_lo - M / lam
    coef <- c(m / lam, b_a + b_b, lam * b_a * b_b / m)
    beta <- lmdc + c(-lam, 0, lam)
    total <- total + sum(vapply(1:3, function(j) {
      coef[j] * J_T(beta[j], lo[k], r, T_cal, accrual)
    }, numeric(1)))
  }
  total
}

# Covariance matrix of (delta_hat(tau1), delta_hat(tau2)) at calendar time T,
# rho, and the factorization rho = psi * sqrt(nu) of eq. (rhofactor); the
# returned (and CSV) names gamma and pi stand for psi and nu.
cross_tau_pe <- function(lmd_a, lmd_c, t_breaks, taus, lmdc, T_cal, accrual,
                         na, nc) {
  V <- function(a, b, upper = min(taus[a], taus[b])) {
    kappa_pe(lmd_a, t_breaks, taus[a], taus[b], lmdc, T_cal, accrual, upper) / na +
      kappa_pe(lmd_c, t_breaks, taus[a], taus[b], lmdc, T_cal, accrual, upper) / nc
  }
  v11 <- V(1, 1)
  v12 <- V(1, 2)
  v22 <- V(2, 2)
  v22_head <- V(2, 2, upper = taus[1]) # part of var(tau2) on [0, tau1]
  c(
    v11 = v11, v12 = v12, v22 = v22,
    rho = v12 / sqrt(v11 * v22),
    gamma = v12 / sqrt(v11 * v22_head),
    pi = v22_head / v22
  )
}

################################################################################
# Part 2: closed form vs numerical integration (rmstSampleSize.R)
################################################################################
check_closed_form <- function() {
  worst <- 0
  for (i in seq_len(nrow(cells))) {
    cl <- cells[i, ]
    lmd_a <- lmd0 * c(cl$hr1, cl$hr2)
    taus <- c(cl$tau1, cl$tau2)
    for (T_cal in T_grid[[cl$scenario]]) {
      for (ab in list(c(1, 1), c(1, 2), c(2, 2))) {
        cf <- kappa_pe(lmd_a, cl$t1, taus[ab[1]], taus[ab[2]], lmdc, T_cal, accrual)
        num <- sigma2_cross_G(lmd_a, cl$t1, taus[ab[1]], taus[ab[2]],
          G_stagger(T_cal, accrual, lmdc),
          extra_bp = T_cal - accrual
        )
        worst <- max(worst, abs(cf - num) / num)
      }
    }
  }
  worst
}
rel_err <- check_closed_form()
stopifnot(rel_err < 1e-6)

################################################################################
# Part 3: simulation
################################################################################

# Greenwood-type plug-in (fast O(#events) version, identical to
# rmst_arm_greenwood() of sim_gsd_estimation_accrual.R).
rmst_arm_greenwood <- function(time, status, taus) {
  n <- length(time)
  ts <- sort(time)
  evt <- sort(unique(time[status == 1]))
  K <- length(taus)
  estimable <- taus <= ts[n]
  if (length(evt) == 0) {
    est <- ifelse(estimable, taus, NA)
    covm <- matrix(0, K, K)
    covm[!estimable, ] <- NA
    covm[, !estimable] <- NA
    return(list(est = est, cov = covm))
  }
  d <- tabulate(match(time[status == 1], evt), nbins = length(evt))
  r <- n - findInterval(evt, ts, left.open = TRUE)
  surv <- cumprod(1 - d / r)
  E <- length(evt)
  A_evt <- cumsum(c(evt[1], diff(evt) * surv[-E]))
  area_to <- function(x) {
    j <- findInterval(x, evt)
    jj <- pmax(j, 1)
    ifelse(j == 0, x, A_evt[jj] + surv[jj] * (x - evt[jj]))
  }
  est <- ifelse(estimable, area_to(taus), NA)
  w <- ifelse(r > d, d / (r * (r - d)), 0)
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

dataGen <- function(hr1, hr2, t1) {
  data.frame(
    group = rep(c(0, 1), c(nc, na)),
    eventT = c(rexp(nc, lmd0), rpwexp(na, rate = lmd0 * c(hr1, hr2), breakpoint = t1)),
    enroll = runif(na + nc, 0, accrual),
    dropout = rexp(na + nc, lmdc)
  )
}

# One replicate: the RMST differences at (tau1, tau2) and their plug-in
# covariance at every calendar time in T_all (one data set, many snapshots).
one_rep <- function(cl, T_all) {
  dat <- dataGen(cl$hr1, cl$hr2, cl$t1)
  taus <- c(cl$tau1, cl$tau2)
  t(vapply(T_all, function(T_cal) {
    d <- dat[dat$enroll <= T_cal, ]
    cens <- pmin(T_cal - d$enroll, d$dropout)
    time <- pmin(d$eventT, cens)
    status <- as.integer(d$eventT <= cens)
    ra <- rmst_arm_greenwood(time[d$group == 1], status[d$group == 1], taus)
    rc <- rmst_arm_greenwood(time[d$group == 0], status[d$group == 0], taus)
    V <- ra$cov + rc$cov
    c(d1 = ra$est[1] - rc$est[1], d2 = ra$est[2] - rc$est[2],
      g11 = V[1, 1], g12 = V[1, 2], g22 = V[2, 2])
  }, numeric(5)))
}

# GS Dunnett test of Section sec:gsd2: reject at look l if max_k Z_l(tau_k) >
# c_l. Boundaries are calibrated under H0 (both arms control): c1 spends the
# OF amount alpha_1(f1) at the primary truncation time under the interim
# block, c2 exhausts alpha under the 4x4 matrix eq. (Zdist). Two calibrations:
#   2rho  exact matrix, interim correlation rho_1(T_int);
#   1rho  rho_1 := rho_2 in all four cross-tau entries. This matrix is a valid
#         correlation matrix only if rho_2 <= sqrt{(1-f1)(1-f2)}/(1-sqrt(f1 f2))
#         (V1 - V2 PSD); otherwise its boundaries are NA.
# Returns both boundary pairs and their TRUE rejection probabilities (FWER
# under H0, disjunctive power otherwise) under the exact matrix of the cell.
gsd_dunnett_oc <- function(lmd_a, t1, taus, T_int) {
  lmd_c <- c(lmd0, lmd0)
  T_final <- accrual + taus[2]
  pe <- function(la, T_cal) {
    cross_tau_pe(la, lmd_c, t1, taus, lmdc, T_cal, accrual, na, nc)
  }
  h0_int <- pe(lmd_c, T_int)
  h0_fin <- pe(lmd_c, T_final)
  f0 <- c(h0_fin[["v11"]] / h0_int[["v11"]], h0_fin[["v22"]] / h0_int[["v22"]])
  spend1 <- .of_bounds(f0[1], alpha)$spend1
  rho_max <- sqrt((1 - f0[1]) * (1 - f0[2])) / (1 - sqrt(f0[1] * f0[2]))
  bounds <- function(rho1) {
    C0 <- .corr4(f0, rho1, h0_fin[["rho"]])
    if (min(eigen(C0, symmetric = TRUE, only.values = TRUE)$values) < 0) {
      return(c(NA_real_, NA_real_))
    }
    c1 <- .qmv_max(1 - spend1, C0[1:2, 1:2])
    fwer <- function(c2) 1 - .pmv(upper = c(c1, c1, c2, c2), corr = C0) - alpha
    c(c1, uniroot(fwer, c(1, 6), tol = 1e-10)$root)
  }
  b2 <- bounds(h0_int[["rho"]])
  b1 <- bounds(h0_fin[["rho"]])
  # truth of the cell
  ti <- pe(lmd_a, T_int)
  tf <- pe(lmd_a, T_final)
  delta <- vapply(taus, function(tt) {
    theta_pe(lmd_a, t1, tt) - theta_pe(lmd_c, t1, tt)
  }, numeric(1))
  m4 <- c(delta / sqrt(c(ti[["v11"]], ti[["v22"]])),
          delta / sqrt(c(tf[["v11"]], tf[["v22"]])))
  C <- .corr4(c(tf[["v11"]] / ti[["v11"]], tf[["v22"]] / ti[["v22"]]),
              ti[["rho"]], tf[["rho"]])
  rej <- function(cc) {
    if (anyNA(cc)) return(NA_real_)
    1 - .pmv(upper = c(cc[1], cc[1], cc[2], cc[2]), mean = m4, corr = C)
  }
  rej_int <- function(cc) {
    if (anyNA(cc)) return(NA_real_)
    1 - .pmv(upper = c(cc[1], cc[1]), mean = m4[1:2], corr = C[1:2, 1:2])
  }
  c(
    f1_H0 = f0[1], f2_H0 = f0[2], rho1_H0 = h0_int[["rho"]],
    rho2_H0 = h0_fin[["rho"]], rho_max_1rho = rho_max, alpha1_planned = spend1,
    c1_2rho = b2[1], c2_2rho = b2[2], c1_1rho = b1[1], c2_1rho = b1[2],
    rej_2rho_theo = rej(b2), rej_1rho_theo = rej(b1),
    rej_int_2rho_theo = rej_int(b2), rej_int_1rho_theo = rej_int(b1)
  )
}

run_cell <- function(i) {
  cl <- cells[i, ]
  T_final <- accrual + cl$tau2
  T_all <- c(T_grid[[cl$scenario]], T_final)
  set.seed(seed_base + i, kind = "L'Ecuyer-CMRG")
  reps <- mclapply(seq_len(Nsim), function(r) one_rep(cl, T_all),
    mc.cores = n_cores, mc.set.seed = TRUE
  )
  arr <- simplify2array(reps) # [T, stat, rep]
  fin <- arr[length(T_all), , ]
  lmd_a <- lmd0 * c(cl$hr1, cl$hr2)
  lmd_c <- c(lmd0, lmd0)
  taus <- c(cl$tau1, cl$tau2)
  th_fin <- cross_tau_pe(lmd_a, lmd_c, cl$t1, taus, lmdc, T_final, accrual, na, nc)

  rho_rows <- do.call(rbind, lapply(seq_along(T_grid[[cl$scenario]]), function(j) {
    x <- arr[j, , ]
    ok <- is.finite(x["d1", ]) & is.finite(x["d2", ]) & is.finite(fin["d2", ])
    r_emp <- cor(x["d1", ok], x["d2", ok])
    z_se <- 1 / sqrt(sum(ok) - 3)
    th <- cross_tau_pe(lmd_a, lmd_c, cl$t1, taus, lmdc, T_all[j], accrual, na, nc)
    data.frame(
      cl, T_int = T_all[j], T_final = T_final, n_ok = sum(ok),
      # correlations
      rho1_sim = r_emp,
      rho1_sim_lo = tanh(atanh(r_emp) - 1.96 * z_se),
      rho1_sim_hi = tanh(atanh(r_emp) + 1.96 * z_se),
      rho1_hat_mean = mean(x["g12", ok] / sqrt(x["g11", ok] * x["g22", ok])),
      rho1_theo = th[["rho"]],
      rho2_sim = cor(fin["d1", ok], fin["d2", ok]),
      rho2_theo = th_fin[["rho"]],
      # factorization rho = gamma * sqrt(pi)
      gamma1_theo = th[["gamma"]], pi1_theo = th[["pi"]],
      gamma2_theo = th_fin[["gamma"]], pi2_theo = th_fin[["pi"]],
      # inflation factors interim / final: var(tau1) = 1/f1, cov, var(tau2) = 1/f2
      infl11_sim = var(x["d1", ok]) / var(fin["d1", ok]),
      infl12_sim = cov(x["d1", ok], x["d2", ok]) / cov(fin["d1", ok], fin["d2", ok]),
      infl22_sim = var(x["d2", ok]) / var(fin["d2", ok]),
      infl11_theo = th[["v11"]] / th_fin[["v11"]],
      infl12_theo = th[["v12"]] / th_fin[["v12"]],
      infl22_theo = th[["v22"]] / th_fin[["v22"]]
    )
  }))

  # Part 5: GS Dunnett with both calibrations, inside the window
  # tau2 < T_int < A + tau1 (beyond it f1 = 1 and there is no interim).
  # Wald statistics with the Greenwood plug-in variance; a KM curve that ends
  # before tau gives Z = -Inf (cannot reject), as in the GSD studies.
  zstat <- function(x, d, g) {
    z <- x[d, ] / sqrt(x[g, ])
    z[!is.finite(z)] <- -Inf
    z
  }
  z2 <- pmax(zstat(fin, "d1", "g11"), zstat(fin, "d2", "g22"))
  T_win <- T_grid[[cl$scenario]]
  T_win <- T_win[T_win < accrual + cl$tau1]
  onerho_rows <- do.call(rbind, lapply(T_win, function(T_int) {
    j <- match(T_int, T_all)
    x <- arr[j, , ]
    z1 <- pmax(zstat(x, "d1", "g11"), zstat(x, "d2", "g22"))
    oc <- gsd_dunnett_oc(lmd_a, cl$t1, taus, T_int)
    rej <- function(c1, c2) {
      if (is.na(c1)) return(list(int = rep(NA, length(z1)), all = rep(NA, length(z1))))
      list(int = z1 > c1, all = z1 > c1 | z2 > c2)
    }
    r2 <- rej(oc[["c1_2rho"]], oc[["c2_2rho"]])
    r1 <- rej(oc[["c1_1rho"]], oc[["c2_1rho"]])
    dd <- r1$all - r2$all
    data.frame(
      cl, T_int = T_int, T_final = T_final, t(oc),
      rej_2rho_sim = mean(r2$all), rej_1rho_sim = mean(r1$all),
      rej_int_2rho_sim = mean(r2$int), rej_int_1rho_sim = mean(r1$int),
      diff_sim = mean(dd), diff_sim_se = sd(dd) / sqrt(length(dd)),
      se_sim = sqrt(mean(r2$all) * (1 - mean(r2$all)) / length(dd))
    )
  }))
  list(rho = rho_rows, onerho = onerho_rows)
}

out <- lapply(seq_len(nrow(cells)), run_cell)
res <- do.call(rbind, lapply(out, `[[`, "rho"))
res_onerho <- do.call(rbind, lapply(out, `[[`, "onerho"))

dir.create("res", showWarnings = FALSE)
saveRDS(res, "res/results_cross_tau_rho.rds")
write.csv(res, "res/results_cross_tau_rho.csv", row.names = FALSE)

print(res[, c("scenario", "hyp", "T_int", "n_ok", "rho1_theo", "rho1_sim",
              "rho1_hat_mean", "rho2_theo", "rho2_sim", "gamma1_theo",
              "gamma2_theo", "pi1_theo", "pi2_theo")], digits = 4, row.names = FALSE)

################################################################################
# Part 4: consequence for the group sequential Dunnett test
# The interim boundary c1 solves P0(max_k Z_1(tau_k) > c1) = alpha_1(f1). It
# depends on the interim correlation alone; calibrating it with rho_2 instead
# of rho_1 changes the alpha actually spent at the interim.
################################################################################
dunnett_c1 <- do.call(rbind, lapply(c("S1_hr1_varies", "S2_hr2_varies"), function(sc) {
  cl <- cells[cells$scenario == sc & cells$hyp == "H0", ]
  taus <- c(cl$tau1, cl$tau2)
  lmd_c <- c(lmd0, lmd0)
  T_final <- accrual + cl$tau2
  th_fin <- cross_tau_pe(lmd_c, lmd_c, cl$t1, taus, lmdc, T_final, accrual, na, nc)
  do.call(rbind, lapply(c(cl$tau2 + 12, 54), function(T_int) {
    th <- cross_tau_pe(lmd_c, lmd_c, cl$t1, taus, lmdc, T_int, accrual, na, nc)
    f1 <- th_fin[["v11"]] / th[["v11"]]
    spend1 <- .of_bounds(f1, alpha)$spend1
    R <- function(r) matrix(c(1, r, r, 1), 2)
    c1_right <- .qmv_max(1 - spend1, R(th[["rho"]]))
    c1_wrong <- .qmv_max(1 - spend1, R(th_fin[["rho"]]))
    data.frame(
      scenario = sc, T_int = T_int, f1 = f1,
      rho1 = th[["rho"]], rho2 = th_fin[["rho"]],
      alpha1_planned = spend1,
      c1_rho1 = c1_right, c1_rho2 = c1_wrong,
      alpha1_actual_with_rho2 = 1 - .pmv(upper = c(c1_wrong, c1_wrong), corr = R(th[["rho"]]))
    )
  }))
}))
write.csv(dunnett_c1, "res/results_cross_tau_rho_dunnett.csv", row.names = FALSE)
print(dunnett_c1, digits = 4, row.names = FALSE)

################################################################################
# Part 5: one-rho simplification of the GS Dunnett test (computed in run_cell)
################################################################################
saveRDS(res_onerho, "res/results_cross_tau_rho_onerho.rds")
write.csv(res_onerho, "res/results_cross_tau_rho_onerho.csv", row.names = FALSE)
print(res_onerho[, c("scenario", "hyp", "T_int", "f1_H0", "f2_H0", "rho1_H0",
                     "rho2_H0", "rho_max_1rho", "c1_2rho", "c1_1rho",
                     "c2_2rho", "c2_1rho", "rej_2rho_theo", "rej_1rho_theo",
                     "rej_2rho_sim", "rej_1rho_sim", "diff_sim", "diff_sim_se")],
      digits = 4, row.names = FALSE)
