# Large-sample checks of the MAP estimator of k0 (via bcm_impute()).
#
# 1. With all post-ICE data observed and no sporadic missingness, k0 should be
#    recovered almost exactly.
# 2. With 5% sporadic missingness the simulated data are slightly MNAR
#    (discontinuation depends on possibly unobserved outcomes), so a small bias
#    is expected.
# 3. With 90% of post-ICE data missing, k0 is weakly identified: across many
#    large datasets the estimates should centre on the truth.
# 4. Optimiser settings: the MAP is the same with much tighter tolerances or
#    BFGS, so it is not an artefact of early stopping.
#
# Run from the package root:  Rscript validation/k0_consistency.R

library(bcmref)
fit_k0 <- function(pmiss, pspor, seed) {
  s <- simulate_bcm_data(n_per_arm = 20000, k0 = 0.5, p_post_ice_missing = pmiss,
                         p_missing = pspor, seed = seed, n_truth = 0)
  suppressMessages(bcm_impute(s$data, s$vars, s$data_ice,
                              k0_prior = prior_normal(0, 10), se = "none"))$map$k0
}

cat("1/2. Single large datasets (true k0 = 0.5)\n")
for (cfg in list(c(0, 0), c(0, 0.05))) for (seed in 1:2) {
  cat(sprintf("  post-ICE missing %.1f, sporadic %.2f, seed %d: k0 = %.3f\n",
              cfg[1], cfg[2], seed, fit_k0(cfg[1], cfg[2], seed)))
}

cat("\n3. 90% post-ICE missing, 20 datasets\n")
k <- unlist(parallel::mclapply(11:30, function(seed) fit_k0(0.9, 0, seed), mc.cores = 4))
print(round(k, 3))
cat(sprintf("  mean %.3f, MC SE %.3f, SD %.3f\n", mean(k), sd(k) / sqrt(length(k)), sd(k)))

cat("\n4. Optimiser settings (90% post-ICE missing, seed 2)\n")
s <- simulate_bcm_data(n_per_arm = 20000, k0 = 0.5, p_post_ice_missing = 0.9,
                       p_missing = 0, seed = 2, n_truth = 0)
dat <- bcm_data(s$data, s$vars, s$data_ice)
sd <- bcmref:::make_stan_data(dat, priors = bcm_priors(), k0_prior = prior_normal(0, 10))
run <- function(...) {
  o <- suppressWarnings(rstan::optimizing(bcmref:::stanmodels$bcm, data = sd,
                                          as_vector = FALSE, init = "0", ...))
  c(k0 = o$par$k0, log_posterior = o$value)
}
print(rbind(
  package_default = run(tol_rel_obj = 10, tol_rel_grad = 1e3, iter = 5000),
  rstan_default = run(),
  tight_lbfgs = run(tol_rel_obj = 1e-2, tol_rel_grad = 1e-1, tol_obj = 1e-14,
                    tol_grad = 1e-12, tol_param = 1e-12, iter = 20000),
  tight_bfgs = run(algorithm = "BFGS", tol_rel_obj = 1e-2, tol_rel_grad = 1e-1,
                   iter = 20000)))
