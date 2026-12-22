# Validation of bcmref

This folder records the checks run on the first version of the package, beyond
the unit tests in `tests/testthat/`. It is excluded from the built package
(see `.Rbuildignore`). Run the scripts from the package root with the package
installed.

The results below were obtained on 18 December 2026 with R 4.3.3,
rstan 2.32.5 and StanHeaders 2.32.5 on Ubuntu 24.04 (4 cores). The scripts use
the same seeds, but MCMC results can differ slightly across platforms and
Stan versions.

| Script | What it checks | Run time |
|---|---|---|
| `truth_check.R` | True effect returned by `simulate_bcm_data()` | ~1 min |
| `simstudy.R` | Bias, SEs and coverage of `bcm()` and `bcm_impute()` | ~40 min |
| `k0_consistency.R` | Large-sample recovery of `k0` | ~10 min |
| `k1_consistency.R` | Large-sample recovery of `k1`, alone and with `k0` | ~15 min |
| `sandwich.R` | Sandwich versus jackknife SEs for `bcm_impute()` (run 19 December 2026) | ~1.5 h |
| `postice_missing.R` | Precision of `bcm_impute()` as post-ICE missingness varies (run 20 December 2026) | ~45 min |
| `informative_prior.R` | Informative k0 priors with sparse post-ICE data (run 21 December 2026) | ~4 h |
| `informative_prior_sd.R` | As above, centred priors with SD 0.5 and 1 (run 22 December 2026) | ~15 min |
| `bias_aware.R` | Coverage of `bcm_bias_aware()` intervals at several true k0 (run 21 December 2026) | ~1.5 h |

## 1. Unit tests and R CMD check

The tests in `tests/testthat/` (93 expectations; the Stan-based ones are
skipped on CRAN, so set `NOT_CRAN=true` to run them all) check, among other
things, that:

* the per-subject log-likelihood of the observed outcomes from the Stan model
  equals an independent R calculation (multivariate normal densities of each
  subject's observed outcomes under the causal model) to about 1e-14, at
  several posterior draws. This verifies the Stan likelihood, including the
  handling of missing outcomes at arbitrary visits, the standardisation of the
  outcome and the ordering of subjects by observation pattern.
* the treatment policy effects computed in Stan's generated quantities match
  the formula implemented in R.
* with complete data, `bcm_impute()` reproduces the ANCOVA estimate exactly.
* conditional mean imputation equals the multivariate normal conditional
  mean, and random imputations have the right conditional variance.
* bootstrap and multiple imputation results can be reproduced with a seed and
  do not depend on the number of cores.

`R CMD check --no-manual` (with `NOT_CRAN=true`) gave no errors. It gave one
WARNING, caused by the check environment's locale settings, and three NOTEs
that are standard for rstantools packages: installed size, GNU make, and an
unused `LinkingTo: BH` with Ubuntu's system BH package.

## 2. True effect in the simulation (`truth_check.R`)

`simulate_bcm_data()` computes the true treatment policy effect from the
causal model formula, using ICE probabilities estimated from 10^6 simulated
active-arm subjects. In a complete dataset of 10^6 subjects per arm
(k0 = 0.5), the directly simulated difference in mean outcome at week 26
agreed with it:

| | Final-visit effect |
|---|---|
| Formula truth | -0.5076 |
| Direct mean difference | -0.5059 (MC SE 0.0018) |

## 3. Simulation study (`simstudy.R`)

**Design.** This uses the `simulate_bcm_data()` defaults, which follow the
papers' PIONEER 1-based design with the high-ICE scenario (about 47% of the
active arm and 61% of the control arm discontinue). There are 200 subjects
per arm, true k0 = 0.5, and 5% sporadic MCAR missingness at every visit. A
subject with an ICE has all post-ICE outcomes missing with probability 0.2 or
0.9, and otherwise all observed.

**Methods.**
* Full Bayesian model, `bcm()`: k0 ~ N(0, 10²), 2 chains × 500 post-warmup
  draws.
* Conditional mean imputation with jackknife SEs, `bcm_impute()`: same prior.
* ANCOVA of the complete data before any missingness, as a benchmark.

**Results.** 200 replicates per scenario. The true effect is -0.5076.
Intervals are 95%: Wald intervals for ANCOVA and the jackknife, posterior
quantiles for `bcm()`. Per-replicate results are in `results/`.

Probability post-ICE data missing = 0.2:

| Method | Mean | Bias | Emp. SE | Mean est. SE | Coverage |
|---|---|---|---|---|---|
| Full Bayes (`bcm`) | -0.481 | 0.026 | 0.114 | 0.106 | 92.0% |
| CM + jackknife (`bcm_impute`) | -0.488 | 0.019 | 0.131 | 0.122 | 91.5% |
| Complete-data ANCOVA | -0.488 | 0.020 | 0.131 | 0.121 | 91.5% |

Probability post-ICE data missing = 0.9:

| Method | Mean | Bias | Emp. SE | Mean est. SE | Coverage |
|---|---|---|---|---|---|
| Full Bayes (`bcm`) | -0.456 | 0.052 | 0.172 | 0.166 | 93.0% |
| CM + jackknife (`bcm_impute`) | -0.475 | 0.032 | 0.169 | 0.174 | 94.0% |
| Complete-data ANCOVA | -0.488 | 0.020 | 0.131 | 0.121 | 91.5% |

The Monte Carlo SE of the mean estimate is about 0.009 (0.012 at 90%
missingness), and of coverage about 1.6%.

**Interpretation.** The complete-data ANCOVA is unbiased by construction, so
its apparent bias of 0.020 and coverage of 91.5% reflect Monte Carlo error in
this particular set of 200 datasets, which all methods share. The fairer
comparison is the paired difference from the complete-data ANCOVA on the same
datasets:

| Missing post-ICE | `bcm` − complete | `bcm_impute` − complete |
|---|---|---|
| 0.2 | 0.006 (MC SE 0.005) | -0.001 (MC SE 0.003) |
| 0.9 | 0.032 (MC SE 0.010) | 0.012 (MC SE 0.009) |

* Conditional mean imputation with jackknife SEs showed no evidence of bias
  relative to the complete-data analysis. Its SE estimates were close to the
  empirical SEs, and its SEs increased with the amount of missing post-ICE
  data, as expected.
* The full Bayesian model had smaller SEs than the complete-data ANCOVA when
  post-ICE data were mostly observed, as in the paper. With 90% missing, only
  about 25 active-arm subjects per dataset have post-ICE data, and the
  estimates were biased slightly towards the null (0.03). This is a
  small-sample effect: k0 is estimated from few subjects and the effect is
  nonlinear in k0. The paper reports a bias in the same direction for the
  full BCM with a diffuse k0 prior in this scenario. Section 4 shows that the
  model recovers k0 in large samples.
* The simulated data are slightly missing not at random (see section 4), which
  may contribute a little to the biases of both methods.

## 4. Large-sample recovery of k0 (`k0_consistency.R`)

MAP estimates of k0 (true value 0.5, prior N(0, 10²)) from
`bcm_impute(..., se = "none")`, with 20,000 subjects per arm:

| Post-ICE missing | Sporadic missing | k0 estimates |
|---|---|---|
| 0 | 0 | 0.504, 0.505 |
| 0 | 0.05 | 0.483, 0.482 |
| 0.9 | 0 | 20 datasets: mean 0.515 (MC SE 0.009), SD 0.038 |

* With complete post-ICE data and no other missingness, k0 is recovered
  essentially exactly, which confirms the model and likelihood.
* With 5% sporadic missingness there is a small bias (about -0.02). This is a
  feature of the simulation, not the method: in `simulate_bcm_data()`,
  discontinuation depends on the outcome at the previous visit even when that
  outcome is missing, so the data are not exactly MAR. This is documented in
  `?simulate_bcm_data`.
* With 90% of post-ICE data missing, k0 is weakly identified, but estimates
  centre on the truth. Two datasets (seeds 1 and 2) gave 0.44 and 0.38. The
  script checks that this is not an optimiser problem: package defaults,
  rstan defaults, much tighter LBFGS tolerances and BFGS all give the same
  MAP (k0 = 0.375, same log posterior for seed 2).

## 5. Decay parameter k1 (`k1_consistency.R`)

Added with the `k1` extension (`k0 * k1^(t_u - t_j)`, times in weeks).
Unit tests check the Stan log-likelihood against R with `k1` estimated, the
effect formula with `k1`, that `k1 = 1` reproduces the constant-effect model
exactly, and that `k0 = 1, k1 = 0` gives the same effect as J2R.

MAP estimates from `bcm_impute(..., se = "none")`, 20,000 subjects per arm,
two datasets per scenario (uniform(0, 1) prior for `k1`, N(0, 10²) for `k0`
when estimated):

| Truth | Post-ICE missing | Estimated | k0 | k1 | Effect (truth) |
|---|---|---|---|---|---|
| k0 = 1, k1 = 0.9 | 0 | k1 | (1) | 0.902, 0.901 | -0.442, -0.449 (-0.440) |
| k0 = 1, k1 = 0.9 | 0.5 | k1 | (1) | 0.898, 0.900 | -0.443, -0.454 (-0.440) |
| k0 = 0.8, k1 = 0.95 | 0 | both | 0.831, 0.828 | 0.946, 0.946 | -0.478, -0.485 (-0.476) |
| k0 = 0.5, k1 = 1 | 0 | k0 | 0.504, 0.505 | (1) | -0.510, -0.518 (-0.509) |

`k1` is recovered closely. When both are estimated, the estimates are close
to the truth; they are strongly negatively correlated (a larger immediate
effect with faster decay fits similarly), so the small deviations in both
datasets offset each other in the treatment effect. No simulation study of
bias and coverage with `k1` has been done yet.

## 6. Sandwich standard errors (`sandwich.R`)

`bcm_impute(se = "sandwich")` was compared with the jackknife in 500
simulated datasets per scenario. It is conditional mean imputation, with 5%
sporadic MCAR missingness. "Patients with post-ICE data" is the average
number of active-arm patients with at least one post-ICE outcome (of about
96 in A, B and D, and 45 in C, who had an ICE). Results for the final visit,
where the SEs differ most (all visits are printed by the script; earlier
visits behave the same way or better):

| Scenario | Patients with post-ICE data | Bias | Empirical SE | Sandwich SE | Jackknife SE | Coverage sandwich | Coverage jackknife |
|---|---|---|---|---|---|---|---|
| A: 200/arm, k0 = 0.5, 20% post-ICE missing | 75 | 0.006 | 0.119 | 0.121 | 0.122 | 94.0% | 94.6% |
| B: 200/arm, k0 = 0.5, 90% post-ICE missing | 11 | 0.016 | 0.168 | 0.160 | 0.178 | 90.8% | 94.8% |
| C: 100/arm, k0 = 0.5, 90% post-ICE missing | 4 | 0.018 | 0.254 | 0.219 | 0.279 | 90.0% | 95.8% |
| D: 200/arm, k0 = 1, k1 = 0.9 (both estimated), 50% missing | 47 | 0.001 | 0.115 | 0.118 | 0.120 | 94.2% | 94.8% |

The Monte Carlo SE of a coverage near 95% is about 1%.

* With complete data the sandwich SE equals the robust (HC0) ANCOVA SE
  exactly (unit test).
* With a moderate amount of post-ICE data (A and D, including with k1
  estimated) the sandwich and jackknife SEs agree to about 1-2%, both are
  close to the empirical SE, and coverage is nominal. The sandwich takes
  about 1 second against several seconds (on 4 cores) for the jackknife at
  this sample size, and the gap grows with n.
* With sparse post-ICE data (B and C), the sandwich underestimates the SE at
  the later visits (by 5% in B and 14% in C), and coverage falls to 90-91%.
  The jackknife overestimates the SE somewhat and is slightly conservative.
  This is a small-sample failure: k0 is then estimated from a handful of
  patients, each of whom has large influence, and the asymptotic
  approximation behind the sandwich is poor (as for HC0 with high-leverage
  observations in regression). The jackknife behaves like a
  leverage-corrected sandwich.

Recommendation: use the sandwich SE when post-ICE data are reasonably
plentiful in the active arm (tens of patients), and the jackknife when they
are sparse.

## 7. Precision versus amount of post-ICE data (`postice_missing.R`)

Conditional mean imputation with sandwich SEs, 1000 datasets per value of
the probability that a subject's post-ICE outcomes are all missing (200/arm,
true k0 = 0.5, 5% sporadic MCAR missingness, k0 prior N(0, 10^2)). True
effect at the final visit: -0.508. "Relative efficiency" is the variance of
the complete-data ANCOVA estimate (same datasets, no missing outcomes)
divided by that of the imputation estimate. MC SE of the bias is about
0.004-0.007, and of coverage about 0.7%.

| P(post-ICE missing) | Patients with post-ICE data | Bias | Empirical SE | Mean sandwich SE | Coverage | Relative efficiency | Mean (SD) of k0 estimate |
|---|---|---|---|---|---|---|---|
| 0 | 93 | 0.000 | 0.122 | 0.121 | 94.4% | 1.01 | 0.46 (0.18) |
| 0.2 | 75 | 0.002 | 0.121 | 0.121 | 94.9% | 1.03 | 0.46 (0.19) |
| 0.4 | 56 | 0.006 | 0.122 | 0.122 | 94.6% | 1.01 | 0.45 (0.22) |
| 0.5 | 47 | 0.006 | 0.123 | 0.124 | 94.5% | 0.99 | 0.45 (0.24) |
| 0.6 | 37 | 0.009 | 0.124 | 0.126 | 95.0% | 0.98 | 0.45 (0.27) |
| 0.7 | 28 | 0.012 | 0.128 | 0.131 | 94.5% | 0.91 | 0.44 (0.31) |
| 0.8 | 19 | 0.015 | 0.136 | 0.139 | 94.9% | 0.81 | 0.43 (0.38) |
| 0.9 | 9 | 0.020 | 0.167 | 0.160 | 92.7% | 0.54 | 0.41 (0.57) |
| 0.95 | 5 | 0.014 | 0.230 | 0.181 | 86.7% | 0.28 | 0.44 (0.89) |

(0.1 and 0.3 omitted here; all values are in `results/postice_missing_summary.csv`,
and `results/postice_missing.png` plots the SEs.)

![SE against probability of missing post-ICE data](results/postice_missing.png)

* **The empirical SE hardly changes until most post-ICE data are missing.**
  Up to 60% missing (about 37 patients with post-ICE data) it is within 2% of
  the complete-data ANCOVA SE, even though k0 becomes much less precise
  (SD 0.18 to 0.27). The final-visit effect depends on k0 only through the
  patients with an ICE whose outcomes are missing, so moderate uncertainty
  in k0 costs little. Precision falls off steeply only beyond 80% missing
  (fewer than about 20 patients with post-ICE data): efficiency 0.81 at
  80%, 0.54 at 90% and 0.28 at 95%.
* With little missingness the imputation estimate is as efficient as the
  complete-data ANCOVA (relative efficiency about 1.0), because the causal
  model supplies information the ANCOVA does not use.
* **Sandwich SE:** matches the empirical SE closely up to 80% missing, with
  nominal coverage; it underestimates at 90% (coverage 92.7%) and badly at 95%
  (86.7%), consistent with section 6.
* **Bias** grows slowly with missingness, to about 0.02 (4% of the effect,
  towards the null) at 90%. It comes from a small-sample downward bias in
  the estimate of k0 (mean about 0.45 against 0.5 even with no post-ICE data
  missing; k0 is in effect a ratio of a post-ICE to an on-treatment effect),
  which matters more as more post-ICE outcomes have to be imputed.

## 8. Informative k0 priors with sparse post-ICE data (`informative_prior.R`)

Sections 6 and 7 used an essentially flat prior for k0. Here the same 400
datasets for each level of post-ICE missingness (80%, 90%, 95%; data as in
section 7, true k0 = 0.5, true effect -0.5076) were analysed by conditional
mean imputation under three priors for k0:

* flat: N(0, 10^2) (as in section 7);
* centred: N(0.5, 0.25^2), centred on the true k0;
* j2r: N(0, 0.25^2), centred on J2R, two prior SDs from the true k0.

Sandwich SEs for all three, jackknife SEs for the two informative priors.
No fits failed. Final-visit results (`results/informative_prior_summary.csv`;
per-dataset results in `results/informative_prior.csv`):

| Missing | Prior | Bias | Emp. SE | RMSE | Sandwich SE | Jackknife SE | Cov. sandwich | Cov. jackknife | k0 mean (SD) |
|---|---|---|---|---|---|---|---|---|---|
| 0.80 | flat | 0.003 | 0.142 | 0.142 | 0.139 | | 94.8% | | 0.48 (0.38) |
| 0.80 | centred | 0.001 | 0.110 | 0.109 | 0.112 | 0.113 | 95.5% | 95.8% | 0.50 (0.12) |
| 0.80 | j2r | 0.067 | 0.108 | 0.127 | 0.111 | 0.112 | 90.5% | 90.7% | 0.16 (0.13) |
| 0.90 | flat | 0.002 | 0.176 | 0.176 | 0.161 | | 92.5% | | 0.49 (0.58) |
| 0.90 | centred | 0.002 | 0.106 | 0.106 | 0.108 | 0.110 | 95.5% | 95.8% | 0.50 (0.11) |
| 0.90 | j2r | 0.089 | 0.103 | 0.136 | 0.106 | 0.108 | 86.3% | 86.8% | 0.10 (0.11) |
| 0.95 | flat | 0.024 | 0.243 | 0.244 | 0.180 | | 86.3% | | 0.39 (0.95) |
| 0.95 | centred | 0.004 | 0.104 | 0.104 | 0.105 | 0.107 | 94.0% | 94.0% | 0.49 (0.08) |
| 0.95 | j2r | 0.105 | 0.100 | 0.145 | 0.102 | 0.105 | 83.0% | 84.3% | 0.05 (0.09) |

Monte Carlo SE of coverage is about 1.1%.

* **With an informative prior both SEs are accurate.** The sandwich and the
  jackknife agree with the empirical SE to within about 5% in every setting:
  the under-estimation seen with a flat prior (sections 6 and 7) does not
  occur, because the prior keeps k0 well determined.
* **A correctly centred prior gives nominal coverage and much smaller
  RMSE** (0.104 against 0.244 with the flat prior at 95% missing).
* **An off-centre prior causes bias, not SE error.** With the J2R-centred
  prior the estimate of k0 is pulled towards 0, the effect is biased towards
  the null (0.07 to 0.11), and coverage falls (90% to 83%) as missingness
  increases. The jackknife does no better than the sandwich, since both
  estimate the variance correctly; the problem is the bias. Even so, its RMSE
  is below the flat prior's at every level, because the true k0 is within
  about sqrt(2 s^2 + 1/I) of the prior centre (s the prior SD, I the
  information about k0 from the data), the condition for the penalised
  estimate to have smaller mean squared error.
* **With an informative prior the empirical SE falls as missingness rises**
  (0.110, 0.106, 0.104 for the centred prior): as post-ICE data disappear
  the prior acts like the fixed k0 of reference-based imputation, and the
  information-anchoring paradox of reference-based methods returns. With the
  flat prior the SE rises steeply instead.
* **The results match a simple local approximation.** Writing the MAP of k0
  as w k0_ML + (1 - w) m, with m the prior mean and w = I/(I + 1/s^2), and
  estimating I from the flat-prior SD of k0 (w about 0.30, 0.16 and 0.07),
  predicts the j2r k0 means (0.15, 0.08, 0.03 against 0.16, 0.10, 0.05
  observed). With the observed bias-to-SE ratio eta, the predicted Wald
  coverage Phi(1.96 - eta) - Phi(-1.96 - eta) is 90.5%, 86.2% and 81.8%,
  against 90.5%, 86.3% and 83.0% observed.

### Less informative centred priors (`informative_prior_sd.R`)

To see how informative the prior must be before the empirical SE stops
increasing with missingness, the same datasets were analysed with priors
centred on the true k0 but with SD 0.5 and 1, between the centred N(0.5,
0.25^2) prior and the flat prior above (sandwich SEs only; no fits failed;
`results/informative_prior_sd_summary.csv`, per-dataset results in
`results/informative_prior_sd.csv`). Empirical SE of the final-visit effect,
with the earlier priors for comparison:

| Missing | N(0.5, 0.25^2) | N(0.5, 0.5^2) | N(0.5, 1^2) | Flat |
|---|---|---|---|---|
| 0.80 | 0.110 | 0.124 | 0.135 | 0.142 |
| 0.90 | 0.106 | 0.125 | 0.151 | 0.176 |
| 0.95 | 0.104 | 0.123 | 0.161 | 0.243 |

| Prior SD | Missing | Bias | Sandwich SE | Coverage | k0 mean (SD) |
|---|---|---|---|---|---|
| 0.5 | 0.80 | 0.001 | 0.124 | 95.0% | 0.49 (0.24) |
| 0.5 | 0.90 | 0.002 | 0.124 | 95.0% | 0.50 (0.26) |
| 0.5 | 0.95 | 0.007 | 0.119 | 92.5% | 0.48 (0.24) |
| 1 | 0.80 | 0.002 | 0.133 | 95.0% | 0.49 (0.33) |
| 1 | 0.90 | 0.001 | 0.144 | 93.5% | 0.50 (0.43) |
| 1 | 0.95 | 0.011 | 0.146 | 90.5% | 0.46 (0.48) |

The Monte Carlo SE of each empirical SE is about 3.5% of its value.

* With prior SD 1 the empirical SE increases with missingness (0.135, 0.151,
  0.161); with SD 0.5 it is flat (0.124, 0.125, 0.123); with SD 0.25 it
  decreases. As post-ICE data disappear the estimator moves from the ML
  imputation estimator, whose variance rises, towards reference-based
  imputation with k0 fixed at the prior mean, whose variance is lower, so
  with any proper prior the SE eventually falls. The extra variance from
  estimating k0 is roughly proportional to I / (I + 1/s^2)^2 (I the
  information about k0 from the data, s the prior SD), which is largest
  when I = 1/s^2. In an analytical two-visit version of the model the SE
  stops rising where I is 1 to 2 times 1/s^2. Here the flat-prior SD of the
  estimate of k0 (about 0.38, 0.58 and 0.95 at 80%, 90% and 95% missing)
  gives I s^2 of about 1.7, 0.7 and 0.3 for SD 0.5, so the SE has already
  stopped rising at 80% missing, and 6.9, 2.9 and 1.1 for SD 1, so it rises
  to about 95% missing, as observed. To keep the SE increasing up to a given
  amount of missingness, the prior SD should be at least about sqrt(2)
  times the SE of the ML estimate of k0 at that amount.
* Bias is negligible. As with the flat prior, the sandwich SE is accurate
  when post-ICE data are not too sparse and under-covers at 95% missing
  with the vaguer prior (90.5% for SD 1).

## 9. Bias-aware intervals (`bias_aware.R`)

`bcm_bias_aware()` widens and shifts the interval to allow for the bias an
informative k0 prior can cause when the true k0 is anywhere in a stated
range. Data as in section 8 but with true k0 = 0, 0.5 or 1 (true final-visit
effects -0.464, -0.508, -0.551), 500 datasets per setting. Each dataset was
analysed with a flat N(0, 10^2) prior (usual Wald interval, sandwich SE) and
with N(0, 0.25^2) ("j2r") and N(0.5, 0.25^2) ("centred") priors, giving both
the Wald and the bias-aware interval assuming k0 in [0, 1]. No fits failed.
Final visit (`results/bias_aware_summary.csv`; per-dataset results in
`results/bias_aware.csv`):

| True k0 | Missing | Prior | Bias | Emp. SE | RMSE | Cov. Wald | Width Wald | Cov. bias-aware | Width bias-aware |
|---|---|---|---|---|---|---|---|---|---|
| 0 | 0.80 | flat | 0.005 | 0.146 | 0.146 | 93.6% | 0.557 | | |
| 0 | 0.80 | j2r | 0.003 | 0.113 | 0.113 | 94.4% | 0.435 | 95.6% | 0.498 |
| 0 | 0.80 | centred | -0.062 | 0.114 | 0.129 | 91.2% | 0.438 | 95.6% | 0.503 |
| 0 | 0.90 | flat | 0.004 | 0.176 | 0.176 | 92.4% | 0.636 | | |
| 0 | 0.90 | j2r | 0.000 | 0.112 | 0.112 | 93.6% | 0.417 | 94.4% | 0.520 |
| 0 | 0.90 | centred | -0.086 | 0.114 | 0.143 | 86.8% | 0.423 | 94.8% | 0.530 |
| 0 | 0.95 | flat | -0.003 | 0.226 | 0.226 | 87.6% | 0.717 | | |
| 0 | 0.95 | j2r | 0.000 | 0.107 | 0.107 | 93.6% | 0.401 | 95.0% | 0.536 |
| 0 | 0.95 | centred | -0.100 | 0.110 | 0.148 | 84.0% | 0.411 | 95.2% | 0.547 |
| 0.5 | 0.80 | flat | 0.005 | 0.144 | 0.144 | 94.2% | 0.546 | | |
| 0.5 | 0.80 | j2r | 0.068 | 0.114 | 0.132 | 89.2% | 0.434 | 96.2% | 0.498 |
| 0.5 | 0.80 | centred | 0.003 | 0.114 | 0.114 | 94.4% | 0.437 | 96.6% | 0.502 |
| 0.5 | 0.90 | flat | 0.004 | 0.174 | 0.174 | 92.6% | 0.628 | | |
| 0.5 | 0.90 | j2r | 0.086 | 0.112 | 0.142 | 85.2% | 0.417 | 96.6% | 0.520 |
| 0.5 | 0.90 | centred | 0.001 | 0.114 | 0.114 | 93.0% | 0.424 | 97.2% | 0.529 |
| 0.5 | 0.95 | flat | -0.002 | 0.226 | 0.225 | 87.8% | 0.710 | | |
| 0.5 | 0.95 | j2r | 0.101 | 0.108 | 0.148 | 82.0% | 0.401 | 98.4% | 0.534 |
| 0.5 | 0.95 | centred | 0.001 | 0.110 | 0.110 | 93.6% | 0.412 | 98.4% | 0.547 |
| 1 | 0.80 | flat | 0.005 | 0.143 | 0.143 | 94.2% | 0.538 | | |
| 1 | 0.80 | j2r | 0.135 | 0.116 | 0.178 | 76.6% | 0.440 | 92.0% | 0.507 |
| 1 | 0.80 | centred | 0.068 | 0.117 | 0.135 | 89.0% | 0.444 | 93.0% | 0.510 |
| 1 | 0.90 | flat | 0.004 | 0.173 | 0.173 | 92.6% | 0.621 | | |
| 1 | 0.90 | j2r | 0.174 | 0.114 | 0.208 | 61.6% | 0.421 | 90.2% | 0.525 |
| 1 | 0.90 | centred | 0.088 | 0.116 | 0.146 | 85.6% | 0.429 | 92.0% | 0.535 |
| 1 | 0.95 | flat | -0.001 | 0.226 | 0.226 | 87.4% | 0.705 | | |
| 1 | 0.95 | j2r | 0.202 | 0.109 | 0.230 | 47.8% | 0.405 | 91.2% | 0.537 |
| 1 | 0.95 | centred | 0.103 | 0.112 | 0.152 | 81.8% | 0.416 | 92.4% | 0.551 |

Monte Carlo SE of coverage is about 1%.

* **The bias formula is accurate.** The largest bias over the range that
  `bcm_bias_aware()` computes, averaged over datasets, is 0.133, 0.170 and
  0.196 for the j2r prior at 80%, 90% and 95% missing; the actual bias when
  k0 = 1 (the end of the range furthest from the prior) is 0.135, 0.174 and
  0.202. For the centred prior the predicted bias at either end (about 0.066
  to 0.098) matches the actual -0.062 to -0.100 and 0.068 to 0.103.
* **Wald intervals with an informative prior fail when the prior is wrong**:
  coverage 48% to 89% when k0 is 0.5 or 1 under the j2r prior, or 0 or 1
  under the centred prior.
* **Bias-aware intervals restore coverage across the range**: 94.4% to
  98.4% for k0 = 0 and 0.5, conservative where the true bias is well inside
  its range, as expected of an interval guarding against the worst case.
  At the far end of the range (k0 = 1), where the worst case is attained
  and there is no slack, coverage is 90% to 93%. The average bias is
  predicted correctly there, and the shortfall is not mainly the SE: a
  separate check with jackknife SEs (first 250 datasets at 90% and 95%
  missing, j2r prior, k0 = 1; script not kept) gave SEs 3% below the
  empirical SE but the same coverage, 90.8% and 91.6% (Monte Carlo SE
  1.8%). Almost all misses are on one side, in datasets whose estimate of
  k0 is lowest: there the error is largest but the SE, which depends on
  the estimate of k0, is smallest, so the studentised error has a heavier
  tail than a normal one. Possible remedies, not yet tried, are to use
  the largest SE over the range of k0, or to invert tests at each k0 in the
  range.
* **They are narrower than the flat-prior intervals at 90% and 95% missing**
  (0.52 to 0.55 against 0.62 to 0.72), with better coverage, so an
  informative prior with a stated range buys precision honestly. At 80%
  missing they are about 9% narrower. (The flat prior's own Wald coverage
  falls to 87% at 95% missing, as in section 7; with a flat prior the
  bias-aware interval equals the Wald interval, which is checked in the unit
  tests rather than here.)

## Not yet validated

* Bias, SEs and coverage when `k1` is estimated with the full Bayesian
  model, and with sparse post-ICE data (scenario D of section 6 covers
  conditional mean imputation with plentiful post-ICE data only).
* A small-sample correction for the sandwich SE when post-ICE data are
  sparse.
* Bias-aware intervals with k1 free, with non-normal priors, and with
  jackknife or bootstrap SEs in a full simulation study.
* Priors other than normal for k0 (beta, truncated normal, triangular,
  uniform) in a simulation study. They are covered by unit tests only.
* `method = "mi"` with bootstrap SEs, beyond reproducibility and agreement
  with conditional mean imputation in the unit tests.
* Missingness that depends on observed outcomes (MAR but not MCAR), and ICEs
  before the first post-baseline visit, in a simulation study.
* Smaller sample sizes and the low-ICE scenario.
* Comparison with the papers' own code or published results (e.g. the
  antidepressant trial analyses).
