################################################################################
# Case study (Section sec:case): a PFS trial analysed with RMST-based designs
# (THEORETICAL; the companion simulation check is sim_case_study.R)
#
# Setting.
#   PFS in each arm follows a THREE-piece exponential distribution with
#   change-points at 6 and 12 months; the control arm has a constant hazard
#   (median 12 months). Patients enroll uniformly over A = 30 months and drop
#   out independently at 10% per year. The final analysis is at T_final = 48
#   months, so every patient has at least 18 months of potential follow-up:
#   tau1 = 18 equals the minimum follow-up (information at tau1 is complete),
#   and 60% of the patients can have been followed to tau2 = 30. Two
#   treatment-effect scenarios are compared:
#     sustained  HR = (0.73, 0.67, 0.62): the benefit persists and grows, so
#                the longer truncation time tau2 = 30 is the better choice;
#     waning     HR = (0.60, 0.90, 1.10): the benefit fades, so the shorter
#                truncation time tau1 = 18 is the better choice.
#   Which scenario holds is unknown at the design stage; that is the case for
#   testing both truncation times.
#
# Designs (one-sided alpha = 0.025, O'Brien-Fleming for the GSDs):
#   D1(18), D1(30)  fixed design, one truncation time
#   D2              fixed design, single-step Dunnett over tau = (18, 30)
#   D3              GSD at tau1 = 18
#   D4              GSD Dunnett
#   Ra, Rb          hierarchical strategies (H01: tau1 first)
#
# Interim. One interim at the calendar time T_int = 24 months. No patient has
# then been followed for 30 months, so the interim tests tau1 ONLY and no
# alpha is spent on tau2 there:
#   D4      interim: Z1(tau1) against the D3 interim boundary;
#           final:   max_k Z2(tau_k) against c2, calibrated so the FWER is alpha
#   Ra      stops when H01 is rejected at the interim (H02 is then never
#           tested); H02 is tested at the final at level alpha after a final
#           rejection of H01
#   Rb      always continues to the final analysis; H02 is tested there at
#           level alpha once H01 has been rejected at either analysis
#
# Output.
#   res/results_example_designs.csv/.rds  powers, interim quantities at N = 700
#   res/results_example_ssize.csv/.rds    sample sizes for 80% / 90% power
#   res/results_example_grid*.csv/.rds    sweeps over N, HR and t1
################################################################################
rm(list = ls())

# Trial parameters (tau, accrual, T_int, T_final, scenarios, ...) and the
# design calculations case_quantities / case_bounds / case_power live in
# case_study_setup.R, which sim_case_study.R and gsd_interim_tradeoff.R source
# too. Change the design there, not here.
source("case_study_setup.R")

################################################################################
# Headline results at N = 700
################################################################################
lmd_c <- rep(lmd0, 3)
results_designs <- do.call(rbind, lapply(names(scenarios), function(sc) {
  hr <- scenarios[[sc]]
  q <- case_quantities(hr)
  data.frame(
    scenario = sc,
    hr = paste(hr, collapse = "/"),
    delta1 = q$delta[1], delta2 = q$delta[2],
    T_int = T_int,
    enrolled_frac = min(T_int / accrual, 1),
    at_risk_c_tau1_int = rmst_at_risk(lmd_c, t_breaks, N_design / 2, accrual,
                                      T_int, taus[1], lmdc),
    at_risk_c_tau2_fin = rmst_at_risk(lmd_c, t_breaks, N_design / 2, accrual,
                                      T_final, taus[2], lmdc),
    f1_H0 = bounds$f1_H0, rho2_H0 = bounds$rho2_H0,
    u_dunnett = bounds$dunnett,
    u1_D3 = bounds$u[1], u2_D3 = bounds$u[2], spend1 = bounds$spend1,
    c2_D4 = bounds$c2,
    t(case_power(hr, N_design)),
    stringsAsFactors = FALSE
  )
}))
print(t(results_designs))

# Type I error under H0 (both arms control): alpha by construction for D1-D4.
results_h0 <- data.frame(t(case_power(c(1, 1, 1), N_design)))
print(results_h0, digits = 4)

################################################################################
# Sample sizes for 80% and 90% power
#
# The interim is at a fixed calendar time, so the boundaries and correlations
# do not depend on N and power is monotone in N for every design.
################################################################################
ssize_designs <- c("D1_tau1", "D1_tau2", "D2", "D3", "D4")
# D1 uses the closed form, eq. (ssize); D2-D4 use root-finding.
G_fin <- G_stagger(T_final, accrual, lmdc)
ssize_closed <- function(hr, tau, tg) {
  rmst_ssize_fixed(lmd0 * hr, lmd_c, t_breaks, tau, Gfun = G_fin,
                   extra_bp = T_final - accrual, alpha = alpha,
                   beta = 1 - tg)$n_total_ceiling
}
results_ssize <- do.call(rbind, lapply(names(scenarios), function(sc) {
  hr <- scenarios[[sc]]
  do.call(rbind, lapply(c(0.8, 0.9), function(tg) {
    n <- vapply(ssize_designs, function(d) {
      if (d == "D1_tau1") return(ssize_closed(hr, taus[1], tg))
      if (d == "D1_tau2") return(ssize_closed(hr, taus[2], tg))
      rmst_ssize_root(function(na, nc) case_power(hr, na + nc)[[d]], tg,
                      n_lo = 100)
    }, numeric(1))
    data.frame(scenario = sc, target = tg, t(setNames(n, paste0("N_", ssize_designs))),
               infl_D3 = n[["D3"]] / n[["D1_tau1"]],
               infl_D4 = n[["D4"]] / n[["D2"]])
  }))
}))
print(results_ssize, digits = 4)

################################################################################
# Sweeps for the figures (N = 700 unless N varies)
################################################################################
design_info <- data.frame(
  design = c("D1_tau1", "D1_tau2", "D2", "D3", "D4"),
  design_label = c("D1: fixed, \u03c4 = 18", "D1: fixed, \u03c4 = 30",
                   "D2: fixed, Dunnett", "D3: GSD, \u03c4 = 18",
                   "D4: GSD, Dunnett"),
  tau_set = c("\u03c4 = 18", "\u03c4 = 30", "\u03c4 = 18 and 30",
              "\u03c4 = 18", "\u03c4 = 18 and 30"),
  group_sequential = c(FALSE, FALSE, FALSE, TRUE, TRUE),
  stringsAsFactors = FALSE
)
long_power <- function(pw, extra) {
  pw <- pw[design_info$design]
  cbind(extra, design_info, power = as.numeric(pw), row.names = NULL)
}

n_grid <- seq(300, 1000, by = 50)
results_grid <- do.call(rbind, lapply(names(scenarios), function(sc) {
  do.call(rbind, lapply(n_grid, function(N) {
    long_power(case_power(scenarios[[sc]], N),
               data.frame(scenario = sc, n_total = N))
  }))
}))

# Constant hazard ratio (proportional hazards) at N = 700. At hr = 1 every
# design returns alpha by construction of its boundaries; the simulation check
# of the designs is sim_case_study.R.
hr_grid <- seq(0.50, 1.00, by = 0.05)
results_grid_hr <- do.call(rbind, lapply(hr_grid, function(h) {
  long_power(case_power(rep(h, 3), N_design),
             data.frame(scenario = "constant HR", hr = h))
}))

# First change-point t1 in {2, ..., 11}, sustained-scenario HRs, N = 700.
# The control hazard is constant, so the H0 boundaries do not depend on t1.
t1_grid <- 2:11
results_grid_t1 <- do.call(rbind, lapply(t1_grid, function(t1v) {
  tb <- c(t1v, t_breaks[2])
  long_power(case_power(scenarios$sustained, N_design, case_bounds(tb), tb),
             data.frame(scenario = "sustained", t1 = t1v))
}))

################################################################################
# Save outputs
################################################################################
for (nm in c("results_designs", "results_h0", "results_ssize", "results_grid",
             "results_grid_hr", "results_grid_t1")) {
  stem <- sub("results_", "res/results_example_", nm)
  obj <- get(nm)
  saveRDS(obj, paste0(stem, ".rds"))
  write.csv(obj, paste0(stem, ".csv"), row.names = FALSE)
}
