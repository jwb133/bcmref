# Large-sample checks of the MAP estimators of k1 (and k0 with k1) via
# bcm_impute(), with 20,000 subjects per arm and visit times in weeks.
#
# Run from the package root:  Rscript validation/k1_consistency.R

library(bcmref)
fit <- function(k0, k1, pmiss, k0_prior, k1_prior, seed) {
  s <- simulate_bcm_data(n_per_arm = 20000, k0 = k0, k1 = k1, p_post_ice_missing = pmiss,
                         seed = seed, n_truth = 1e6)
  imp <- suppressMessages(bcm_impute(s$data, s$vars, s$data_ice, k0_prior = k0_prior,
                                     k1_prior = k1_prior, se = "none"))
  c(k0 = imp$map$k0, k1 = imp$map$k1, estimate = imp$estimates$estimate[5],
    truth = s$true_effect[[5]])
}
scenarios <- list(
  "k0 = 1 fixed, k1 = 0.9 estimated, all post-ICE observed" =
    list(1, 0.9, 0, prior_fixed(1), prior_uniform(0, 1)),
  "k0 = 1 fixed, k1 = 0.9 estimated, 50% post-ICE missing" =
    list(1, 0.9, 0.5, prior_fixed(1), prior_uniform(0, 1)),
  "k0 = 0.8, k1 = 0.95 both estimated, all post-ICE observed" =
    list(0.8, 0.95, 0, prior_normal(0, 10), prior_uniform(0, 1)),
  "k0 = 0.5 estimated, k1 = 1 fixed (constant effect model)" =
    list(0.5, 1, 0, prior_normal(0, 10), prior_fixed(1))
)
for (nm in names(scenarios)) {
  sc <- scenarios[[nm]]
  res <- t(vapply(1:2, function(seed) fit(sc[[1]], sc[[2]], sc[[3]], sc[[4]], sc[[5]], seed),
                  numeric(4)))
  cat("\n", nm, "\n", sep = "")
  print(round(res, 3))
}
