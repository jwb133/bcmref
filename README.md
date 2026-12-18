# bcmref

Reference-based Bayesian causal models for treatment policy estimands in
randomised trials with intercurrent events (ICEs), such as treatment
discontinuation.

The package implements:

* **`bcm()`**: the fully Bayesian causal model (BCM) of Nansereko et al.
  (2026a), fitted with Stan. It uses the single-parameter causal model of
  White, Royes and Best (2020) with a prior on the maintained effect
  parameter `k0`, and is extended to use post-ICE outcomes when they are
  observed (Nansereko et al., 2026b). Optionally, a decay parameter `k1`
  lets the maintained effect wear off over time after the ICE (White et
  al.'s two-parameter form, `k0 * k1^(time since ICE)`).
* **`bcm_impute()`**: imputation-based estimators that use the causal model
  only to impute missing data. The model is fitted by MAP estimation, missing
  outcomes are imputed by conditional mean or multiple imputation, and the
  completed data are analysed by ANCOVA. Inference uses the jackknife or the
  bootstrap.
* **Priors for `k0` and `k1`**: `prior_normal()` (optionally truncated), `prior_beta()`,
  `prior_uniform()`, `prior_triangular()` and `prior_fixed()` (with `k1` fixed at its
  default of 1, `k0_prior = prior_fixed(0)` gives J2R and `prior_fixed(1)`
  gives CIR).
* **`bcm_prior_sensitivity()`**: exact, refit-free sensitivity analysis over
  `k0` and `k1` priors when no post-ICE data are observed.
* **`simulate_bcm_data()`**: simulation from the causal model.

Unlike the papers, which assume that post-ICE outcomes are either all
observed or all missing for each patient, `bcmref` allows missing outcomes at
any post-baseline visit, before or after the ICE. These are handled under
missing at random.

## Installation

```r
# install.packages("remotes")
remotes::install_github("jwb133/bcmref")
```

Installation compiles the Stan model, which takes a few minutes.

## Example

```r
library(bcmref)
sim <- simulate_bcm_data(n_per_arm = 200, k0 = 0.5, p_post_ice_missing = 0.5,
                         p_missing = 0.05, seed = 1)
vars <- bcm_vars(id = "id", visit = "visit", outcome = "outcome",
                 group = "group", covariates = "baseline")

# Fully Bayesian
fit <- bcm(sim$data, vars, sim$data_ice, k0_prior = prior_normal(0, 1), seed = 1)
summary(fit)

# Conditional mean imputation with jackknife standard errors
imp <- bcm_impute(sim$data, vars, sim$data_ice, k0_prior = prior_normal(0, 1))
imp
```

See `vignette("bcmref")` for more, and [`validation/`](validation/README.md)
for the simulation checks run on this version.

## References

* Nansereko B, Wolbers M, Carpenter J, Bartlett JW (2026). Bayesian analysis
  of the causal reference-based model for missing data in clinical trials.
  *Journal of Biopharmaceutical Statistics*.
  [doi:10.1080/10543406.2026.2654639](https://doi.org/10.1080/10543406.2026.2654639)
* Nansereko B, Wolbers M, Carpenter JR, Bartlett JW (2026). Bayesian analysis
  of the causal reference-based model for missing data in clinical trials
  accommodating partially observed post-intercurrent event data.
  [arXiv:2603.27010](https://arxiv.org/abs/2603.27010)
* White IR, Royes J, Best N (2020). A causal modelling framework for
  reference-based imputation and tipping point analysis in clinical trials
  with quantitative outcome. *Journal of Biopharmaceutical Statistics*
  30(2):334-350.
