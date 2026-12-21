# Sandwich and jackknife SEs for conditional mean imputation when the k0
# prior is informative and post-ICE data are sparse.
#
# Data as in postice_missing.R: 200/arm, true k0 = 0.5, 5% sporadic MCAR
# missingness, probability 0.8, 0.9 or 0.95 that a subject's post-ICE
# outcomes are all missing. Each dataset is analysed with three k0 priors:
#   flat:     N(0, 10^2)    (reference)
#   centred:  N(0.5, 0.25^2) (centred on the true k0)
#   j2r:      N(0, 0.25^2)   (centred on J2R, i.e. away from the truth)
# Sandwich SEs for all three; jackknife SEs for the two informative priors.
#
# Run from the package root:  Rscript validation/informative_prior.R
# Takes about 2.5 hours on 4 cores (the jackknife dominates). Each replicate
# is cached in cache_dir as it finishes, so an interrupted run can simply be
# restarted; delete the cache to start afresh.

library(bcmref)
nrep <- 400
cores <- 4
cache_dir <- Sys.getenv("BCM_SIM_CACHE", "validation/cache_informative_prior")
dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)
p_grid <- c(0.8, 0.9, 0.95)
priors <- list(flat = prior_normal(0, 10), centred = prior_normal(0.5, 0.25),
               j2r = prior_normal(0, 0.25))

one <- function(r, p) {
  f <- file.path(cache_dir, sprintf("p%02d_r%04d.rds", round(100 * p), r))
  if (file.exists(f)) return(readRDS(f))
  sim <- simulate_bcm_data(n_per_arm = 200, k0 = 0.5, p_post_ice_missing = p,
                           p_missing = 0.05, seed = 30000 + r, n_truth = 0)
  fit <- function(pr, se) tryCatch(
    suppressMessages(bcm_impute(sim$data, sim$vars, sim$data_ice, k0_prior = pr,
                                se = se, progress = FALSE)),
    error = function(e) NULL)
  out <- list()
  for (nm in names(priors)) {
    sw <- fit(priors[[nm]], "sandwich")
    jk <- if (nm != "flat") fit(priors[[nm]], "jackknife") else NULL
    out[[nm]] <- data.frame(
      p = p, rep = r, prior = nm,
      est = if (is.null(sw)) NA else sw$estimates$estimate[5],
      se_sw = if (is.null(sw)) NA else sw$estimates$se[5],
      se_jk = if (is.null(jk)) NA else jk$estimates$se[5],
      k0 = if (is.null(sw)) NA else sw$map$k0)
  }
  out <- do.call(rbind, out)
  saveRDS(out, f)
  out
}

truth <- simulate_bcm_data(n_per_arm = 10, k0 = 0.5, seed = 1, n_truth = 2e6)$true_effect[["26"]]
cat("True effect at final visit:", truth, "\n")

res <- do.call(rbind, lapply(p_grid, function(p) {
  do.call(rbind, parallel::mclapply(seq_len(nrep), one, p = p, mc.cores = cores))
}))
write.csv(res, "validation/results/informative_prior.csv", row.names = FALSE)

z <- qnorm(0.975)
summ <- do.call(rbind, lapply(split(res, list(res$prior, res$p), drop = TRUE), function(d) {
  d <- d[!is.na(d$est), ]
  cov <- function(se) if (all(is.na(se))) NA else mean(abs(d$est - truth) < z * se)
  data.frame(p_missing = d$p[1], prior = d$prior[1], n = nrow(d),
             bias = mean(d$est) - truth, emp_se = sd(d$est),
             rmse = sqrt(mean((d$est - truth)^2)),
             se_sandwich = mean(d$se_sw), se_jackknife = mean(d$se_jk),
             cov_sandwich = cov(d$se_sw), cov_jackknife = cov(d$se_jk),
             k0_mean = mean(d$k0), k0_sd = sd(d$k0))
}))
summ <- summ[order(summ$p_missing, match(summ$prior, names(priors))), ]
print(summ, digits = 3, row.names = FALSE)
write.csv(summ, "validation/results/informative_prior_summary.csv", row.names = FALSE)
