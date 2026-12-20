# rmst_multi_tau_gsd

Code accompanying the paper

> **From design to analysis: the joint distribution of restricted mean survival
> time statistics across truncation times and analysis stages**
> [![arXiv](https://img.shields.io/badge/arXiv-2612.25522-b31b1b?logo=arxiv&logoColor=white)](https://doi.org/10.48550/arXiv.2612.25522)
>
> Zhixuan Li<sup>1</sup> [![ORCID](https://img.shields.io/badge/ORCID-0009--0004--4194--4849-A6CE39?logo=orcid&logoColor=white)](https://orcid.org/0009-0004-4194-4849),
> Jixian Wang<sup>2</sup> [![ORCID](https://img.shields.io/badge/ORCID-0000--0001--9963--6022-A6CE39?logo=orcid&logoColor=white)](https://orcid.org/0000-0001-9963-6022),
> Anna Wiksten<sup>2</sup> [![ORCID](https://img.shields.io/badge/ORCID-0000--0002--3964--3324-A6CE39?logo=orcid&logoColor=white)](https://orcid.org/0000-0002-3964-3324),
> Ekkehard Glimm<sup>3</sup> [![ORCID](https://img.shields.io/badge/ORCID-0000--0003--3624--961X-A6CE39?logo=orcid&logoColor=white)](https://orcid.org/0000-0003-3624-961X)
>
> <sup>1</sup> Department of Mathematical Modeling and Machine Learning, University of Zurich, Zurich, Switzerland<br>
> <sup>2</sup> Bristol Myers Squibb, Boudry, Switzerland<br>
> <sup>3</sup> Novartis Pharma AG, Basel, Switzerland

R code for power and sample size of two-arm trials analysed with the
restricted mean survival time (RMST) under piecewise exponential survival:
fixed designs, Dunnett-type tests at two truncation times, and two-stage group
sequential designs with staggered accrual and dropout.

## Requirements

```r
install.packages(c(
  "mvtnorm", "gsDesign", "survRM2", "PWEXP", "gsl",
  "tidyverse", "pbapply", "doSNOW", "cowplot", "patchwork"
))
```

Run the scripts from the repository root. Output goes to `res/`
(`mkdir -p res` first).

## Files

| File | Content |
|------|---------|
| `updatedPowerCalculation.R` | RMST, variance and power at one truncation time, two-piece model (`rmstpow`) |
| `multiPiecePowerCalculation.R` | Same, K-piece model (`rmstpow_multi`) |
| `dunnettTheoretical.R` | Covariance across truncation times and Dunnett test, two-piece model (`dunnett_rmst_power`) |
| `dunnettTheoreticalMultiPiece.R` | Same, K-piece model (`dunnett_rmst_power_multi`) |
| `gsdTheoretical.R` | Group sequential boundaries and joint distribution of the interim and final statistics |
| `rmstSampleSize.R` | Variances under staggered accrual, sample size, information fraction, interim timing, power of the case-study designs |
| `case_study_setup.R` | Parameters and design functions of the case study |
| `example_trial_designs.R` | Case study: power, sample sizes and sensitivity grids |
| `sim_case_study.R` | Simulation check of the case study |
| `sim_onesided_vs_twosided.R` | Simulation: fixed design, one truncation time |
| `sim_dunnett_multi_tau.R` | Simulation: Dunnett test at two truncation times |
| `sim_gsd_multi_rmst_accrual.R` | Simulation: group sequential design, design-stage information fractions |
| `sim_gsd_estimation_accrual.R` | Simulation: same design, variances and information fractions estimated from the data |
| `sim_gsd_accrual_misspec.R` | Simulation: non-uniform accrual when the design assumes uniform accrual |
| `sim_cross_tau_rho.R` | Closed form and simulation of the interim and final correlations between truncation times |
| `combinedPlots_all.R` | Draws all figures from the results in `res/` |

## Usage

Run `example_trial_designs.R` and the `sim_*.R` scripts in any order, then

```sh
LC_ALL=en_US.UTF-8 Rscript combinedPlots_all.R
```

- The simulations run in parallel; set `n_cores` near the top of each script.
- Seeds are fixed. Except in the three `sim_gsd_*` scripts, the numbers change
  slightly with the number of workers.
- `sim_cross_tau_rho.R` uses `mclapply`; on Windows set `n_cores <- 1`.

## Example

Control median 12 months, hazard ratio 0.7 in the first 12 months and 1
afterwards, 10% dropout per year, 350 patients per arm, one-sided level 0.025.

```r
source("dunnettTheoretical.R")
lmd0 <- log(2) / 12
lmdc <- -log(0.9) / 12

rmstpow(lmd0 = lmd0, lmd1 = 0.7 * lmd0, lmd2 = lmd0, lmdc = lmdc,
        t1 = 12, tm = 24, na = 350, nc = 350, alpha = 0.025, sides = 1)$power
#> 0.8066747

dunnett_rmst_power(lmd0 = lmd0, lmd1 = 0.7 * lmd0, lmd2 = lmd0, lmdc = lmdc,
                   t1 = 12, tau_vec = c(12, 24), na = 350, nc = 350,
                   alpha = 0.025)$power
#> 0.8191156
```
