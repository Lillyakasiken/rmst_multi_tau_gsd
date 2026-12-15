################################################################################
# Simulation check of the case study (example_trial_designs.R)
#
# The analytic powers of the case-study designs are checked against trials
# simulated as they would be run: 3-piece exponential PFS, uniform accrual over
# A = 30 months, independent dropout at 10% per year, an interim at calendar
# time T_int = 24 and a final analysis at T_final = 48, KM-based RMST
# differences with Greenwood-type variances, and the design boundaries of
# example_trial_designs.R (calibrated under H0).
#
# The design (tau = (18, 30), interim at 24 months testing tau1 ONLY) comes
# from case_study_setup.R, the same file example_trial_designs.R sources, so
# the simulation and the theory describe the same trial:
#   interim  Z1(tau1) against the O'Brien-Fleming boundary u1 (D3, D4, Ra, Rb);
#            tau2 is not looked at (no patient has 30 months of follow-up)
#   final    D3: Z2(tau1) > u2;  D4: max_k Z2(tau_k) > c2;
#            Ra, Rb: H02 at level alpha once H01 is rejected (Ra stops at an
#            interim rejection of H01, so H02 is then never tested)
#
# Settings (N = 700):
#   H0 (both arms control)  -> type I error / FWER of every design
#   sustained, waning       -> power, interim stopping, Ra, Rb
#
# Output: res/results_case_study_sim.csv/.rds
################################################################################
rm(list = ls())

suppressMessages(library(parallel))
source("case_study_setup.R")

lmd_c <- rep(lmd0, 3)
Nsim <- 20000
seed_base <- 20261007
hr_list <- c(list(H0 = c(1, 1, 1)), scenarios)

# Greenwood-type RMST estimate and covariance over taus (one arm); identical
# to sim_gsd_estimation_accrual.R.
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

# Piecewise exponential times by inversion of the cumulative hazard.
rpw3 <- function(n, lmds) {
  u <- rexp(n)
  H1 <- lmds[1] * t_breaks[1]
  H2 <- H1 + lmds[2] * (t_breaks[2] - t_breaks[1])
  ifelse(u <= H1, u / lmds[1],
         ifelse(u <= H2, t_breaks[1] + (u - H1) / lmds[2],
                t_breaks[2] + (u - H2) / lmds[3]))
}

# Z statistics of the RMST differences at `taus_use` (-Inf if not estimable).
analyse <- function(time, status, arm, taus_use) {
  ra <- rmst_arm_greenwood(time[arm == 1], status[arm == 1], taus_use)
  rc <- rmst_arm_greenwood(time[arm == 0], status[arm == 0], taus_use)
  z <- (ra$est - rc$est) / sqrt(diag(ra$cov + rc$cov))
  z[is.na(z) | !is.finite(z)] <- -Inf # not estimable: cannot reject
  z
}

one_rep <- function(lmd_a, N, b) {
  n <- N / 2
  t <- c(rpw3(n, lmd_c), rpw3(n, lmd_a))
  arm <- rep(0:1, each = n)
  e <- runif(N, 0, accrual)
  drop <- rexp(N, lmdc)
  snap <- function(Tc) {
    k <- e <= Tc
    cens <- pmin(Tc - e[k], drop[k])
    list(time = pmin(t[k], cens), status = as.integer(t[k] <= cens),
         arm = arm[k])
  }
  s1 <- snap(T_int); s2 <- snap(T_final)
  z1 <- analyse(s1$time, s1$status, s1$arm, taus[1]) # interim: tau1 only
  z2 <- analyse(s2$time, s2$status, s2$arm, taus)    # final: tau1 and tau2
  H01_int <- z1 > b$u[1]
  H01_fin <- z2[1] > b$u[2]
  H01 <- H01_int || H01_fin
  H02_fin <- z2[2] > b$z
  # Names as in case_power(), so theory and simulation line up.
  c(D1_tau1 = z2[1] > b$z, D1_tau2 = z2[2] > b$z, D2 = max(z2) > b$dunnett,
    D3 = H01, D4 = H01_int || max(z2) > b$c2,
    stop_int = H01_int,
    Ra = !H01_int && H01_fin && H02_fin,
    Rb = H01 && H02_fin,
    km_short_tau1_int = is.infinite(z1),
    km_short_tau2_fin = is.infinite(z2[2]),
    at_risk_c_tau1_int = sum(s1$time >= taus[1] & s1$arm == 0),
    at_risk_c_tau2_fin = sum(s2$time >= taus[2] & s2$arm == 0))
}

cl <- makePSOCKcluster(4, setup_strategy = "sequential")
clusterExport(cl, setdiff(ls(), "cl"))
res <- lapply(seq_along(hr_list), function(i) {
  hr <- names(hr_list)[i]
  lmd_a <- lmd0 * hr_list[[i]]
  theo <- case_power(hr_list[[i]], N_design)
  clusterExport(cl, "lmd_a", envir = environment())
  clusterSetRNGStream(cl, seed_base + i)
  sims <- do.call(rbind, parLapply(cl, seq_len(Nsim), function(j) {
    one_rep(lmd_a, N_design, bounds)
  }))
  m <- colMeans(sims)
  st <- data.frame(hr = hr, N = N_design, T_int = T_int, tau1 = taus[1],
                   tau2 = taus[2], stringsAsFactors = FALSE)
  rbind(
    data.frame(st, quantity = names(theo), type = "theory", value = theo,
               row.names = NULL),
    data.frame(st, quantity = names(m), type = "simulated", value = m,
               row.names = NULL)
  )
})
stopCluster(cl)
results <- do.call(rbind, res)

power_q <- c("D1_tau1", "D1_tau2", "D2", "D3", "D4", "stop_int", "Ra", "Rb")
wide <- reshape(results[results$quantity %in% power_q, ],
                idvar = c("hr", "N", "T_int", "tau1", "tau2", "quantity"),
                timevar = "type", direction = "wide")
wide$diff <- wide$value.simulated - wide$value.theory
wide$mc_se <- sqrt(wide$value.simulated * (1 - wide$value.simulated) / Nsim)
print(wide[, c("hr", "quantity", "value.theory", "value.simulated", "diff",
               "mc_se")], digits = 3, row.names = FALSE)

# Risk sets (control arm, mean over replicates) and the share of KM curves
# that do not reach tau.
print(results[grepl("^(km_short|at_risk)", results$quantity),
              c("hr", "quantity", "value")], digits = 4, row.names = FALSE)

saveRDS(results, "res/results_case_study_sim.rds")
write.csv(results, "res/results_case_study_sim.csv", row.names = FALSE)
