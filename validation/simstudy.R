# Validation simulation study: full Bayesian causal model (bcm) and conditional
# mean imputation with jackknife SEs (bcm_impute) versus complete-data ANCOVA.
#
# Data: simulate_bcm_data() defaults (PIONEER 1-like design, high ICE rate),
# 200 subjects per arm, true k0 = 0.5, 5% sporadic MCAR missingness, and a
# probability of 0.2 or 0.9 that a subject with an ICE has all post-ICE
# outcomes missing. k0 prior: N(0, 10^2) for both methods.
#
# Run from the package root:  Rscript validation/simstudy.R
# Takes about 20 minutes per scenario on 4 cores.

library(bcmref)
nrep <- 200
cores <- 4

one <- function(r, pmiss) {
  sim <- simulate_bcm_data(n_per_arm = 200, k0 = 0.5, p_post_ice_missing = pmiss,
                           p_missing = 0.05, seed = 1000 + r, n_truth = 0)
  fb <- suppressWarnings(bcm(sim$data, sim$vars, sim$data_ice,
                             k0_prior = prior_normal(0, 10),
                             chains = 2, iter = 1000, seed = r, cores = 1))
  s <- summary(fb)$tp_effect[5, ]
  cm <- suppressMessages(bcm_impute(sim$data, sim$vars, sim$data_ice,
                                    k0_prior = prior_normal(0, 10),
                                    se = "jackknife", progress = FALSE))
  e <- cm$estimates[5, ]
  cc <- subset(sim$complete, visit == 26)
  an <- summary(lm(outcome ~ group + baseline, cc))$coef[2, 1:2]
  c(fb_est = s$mean, fb_sd = s$sd, fb_lo = s$lower, fb_hi = s$upper,
    cm_est = e$estimate, cm_se = e$se, cm_lo = e$lower, cm_hi = e$upper,
    full_est = an[[1]], full_se = an[[2]], k0_map = cm$map$k0)
}

# true treatment policy effect at the final visit (Monte Carlo, 2e6 subjects)
truth <- simulate_bcm_data(n_per_arm = 10, k0 = 0.5, seed = 1, n_truth = 2e6)$true_effect[["26"]]
cat("True effect at final visit:", truth, "\n")

perf <- function(est, se, lo, hi) {
  c(mean = mean(est), bias = mean(est) - truth, emp_se = sd(est),
    mean_se = mean(se), coverage = mean(lo < truth & hi > truth))
}

for (pm in c(0.2, 0.9)) {
  res <- as.data.frame(do.call(rbind, parallel::mclapply(
    seq_len(nrep), one, pmiss = pm, mc.cores = cores)))
  write.csv(res, sprintf("validation/results/simstudy_postice_missing_%s.csv", pm),
            row.names = FALSE)
  cat(sprintf("\n=== Probability post-ICE data missing: %.1f ===\n", pm))
  print(round(rbind(
    full_bayes = perf(res$fb_est, res$fb_sd, res$fb_lo, res$fb_hi),
    cm_jackknife = perf(res$cm_est, res$cm_se, res$cm_lo, res$cm_hi),
    complete_ancova = perf(res$full_est, res$full_se,
                           res$full_est - 1.96 * res$full_se,
                           res$full_est + 1.96 * res$full_se)), 4))
  # paired comparison with the complete-data analysis of the same datasets
  for (m in c("fb_est", "cm_est")) {
    d <- res[[m]] - res$full_est
    cat(sprintf("%s minus complete-data ANCOVA: %.4f (MC SE %.4f)\n",
                m, mean(d), sd(d) / sqrt(nrow(res))))
  }
  cat("Mean MAP estimate of k0:", mean(res$k0_map), "\n")
}
