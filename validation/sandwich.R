# Validation of the analytical (sandwich) standard errors for conditional mean
# imputation (bcm_impute(se = "sandwich")), compared with the jackknife.
#
# Scenarios (simulate_bcm_data() defaults otherwise, 5% sporadic MCAR
# missingness; p = probability that a subject with an ICE has all post-ICE
# outcomes missing):
#   A: 200/arm, k0 = 0.5, p = 0.2, k0 ~ N(0, 10^2)
#   B: 200/arm, k0 = 0.5, p = 0.9, k0 ~ N(0, 10^2)
#   C: 100/arm, k0 = 0.5, p = 0.9, k0 ~ N(0, 10^2)
#   D: 200/arm, k0 = 1, k1 = 0.9, p = 0.5, k0 ~ N(1, 0.5^2), k1 ~ Beta(5, 1.5)
#
# Run from the package root:  Rscript validation/sandwich.R
# Takes about 1.5 hours on 4 cores (the jackknife dominates).

library(bcmref)
nrep <- 500
cores <- 4

scenarios <- list(
  A = list(n = 200, k0 = 0.5, k1 = 1, p = 0.2, k0_prior = prior_normal(0, 10), k1_prior = prior_fixed(1)),
  B = list(n = 200, k0 = 0.5, k1 = 1, p = 0.9, k0_prior = prior_normal(0, 10), k1_prior = prior_fixed(1)),
  C = list(n = 100, k0 = 0.5, k1 = 1, p = 0.9, k0_prior = prior_normal(0, 10), k1_prior = prior_fixed(1)),
  D = list(n = 200, k0 = 1, k1 = 0.9, p = 0.5, k0_prior = prior_normal(1, 0.5), k1_prior = prior_beta(5, 1.5))
)

one <- function(r, sc) {
  sim <- simulate_bcm_data(n_per_arm = sc$n, k0 = sc$k0, k1 = sc$k1, p_post_ice_missing = sc$p,
                           p_missing = 0.05, seed = 5000 + r, n_truth = 0)
  fit <- function(se) suppressMessages(bcm_impute(sim$data, sim$vars, sim$data_ice,
                                                  k0_prior = sc$k0_prior, k1_prior = sc$k1_prior,
                                                  se = se, progress = FALSE))
  sw <- tryCatch(fit("sandwich"), error = function(e) NULL)
  jk <- fit("jackknife")
  K <- nrow(jk$estimates)
  c(est = jk$estimates$estimate,
    se_sw = if (is.null(sw)) rep(NA, K) else sw$estimates$se,
    se_jk = jk$estimates$se)
}

perf <- function(res, truth) {
  K <- length(truth)
  est <- as.matrix(res[, paste0("est", 1:K)])
  z <- qnorm(0.975)
  out <- lapply(c(sw = "se_sw", jk = "se_jk"), function(s) {
    se <- as.matrix(res[, paste0(s, 1:K)])
    cbind(mean_se = colMeans(se, na.rm = TRUE),
          coverage = colMeans(abs(est - rep(truth, each = nrow(est))) < z * se, na.rm = TRUE))
  })
  data.frame(visit = names(truth), truth = truth, bias = colMeans(est) - truth,
             emp_se = apply(est, 2, sd),
             se_sandwich = out$sw[, "mean_se"], se_jackknife = out$jk[, "mean_se"],
             cov_sandwich = out$sw[, "coverage"], cov_jackknife = out$jk[, "coverage"],
             row.names = NULL)
}

for (nm in names(scenarios)) {
  sc <- scenarios[[nm]]
  truth <- simulate_bcm_data(n_per_arm = 10, k0 = sc$k0, k1 = sc$k1, seed = 1,
                             n_truth = 2e6)$true_effect
  res <- as.data.frame(do.call(rbind, parallel::mclapply(
    seq_len(nrep), one, sc = sc, mc.cores = cores)))
  write.csv(res, sprintf("validation/results/sandwich_%s.csv", nm), row.names = FALSE)
  cat(sprintf("\n=== Scenario %s (%d/arm, k0 = %g, k1 = %g, P(post-ICE missing) = %g) ===\n",
              nm, sc$n, sc$k0, sc$k1, sc$p))
  cat("Sandwich failures:", sum(is.na(res$se_sw1)), "\n")
  print(perf(res, truth), digits = 3, row.names = FALSE)
}
