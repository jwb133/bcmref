# Coverage of bias-aware intervals (bcm_bias_aware()) for conditional mean
# imputation with an informative k0 prior, at several fixed true values of k0.
#
# Data as in informative_prior.R (200/arm, 5% sporadic MCAR missingness) with
# true k0 = 0, 0.5 or 1 and probability 0.8, 0.9 or 0.95 that a subject's
# post-ICE outcomes are all missing. Each dataset is analysed with
#   flat:    N(0, 10^2) prior, usual Wald interval (sandwich SE)
#   j2r:     N(0, 0.25^2) prior, Wald and bias-aware intervals
#   centred: N(0.5, 0.25^2) prior, Wald and bias-aware intervals
# with the bias-aware intervals assuming k0 in [0, 1].
#
# Run from the package root:  Rscript validation/bias_aware.R
# Takes about 1.5 hours on 4 cores. Replicates are cached in cache_dir, so an
# interrupted run can be restarted.

library(bcmref)
nrep <- as.integer(Sys.getenv("NREP", 500))
cores <- 4
cache_dir <- Sys.getenv("BCM_SIM_CACHE", "validation/cache_bias_aware")
dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)
k0_grid <- c(0, 0.5, 1)
p_grid <- c(0.8, 0.9, 0.95)
priors <- list(flat = prior_normal(0, 10), j2r = prior_normal(0, 0.25),
               centred = prior_normal(0.5, 0.25))
k0_range <- c(0, 1)

one <- function(r, p, k0) {
  f <- file.path(cache_dir, sprintf("k%03d_p%02d_r%04d.rds", round(100 * k0), round(100 * p), r))
  if (file.exists(f)) return(readRDS(f))
  sim <- simulate_bcm_data(n_per_arm = 200, k0 = k0, p_post_ice_missing = p,
                           p_missing = 0.05, seed = 40000 + r, n_truth = 0)
  out <- lapply(names(priors), function(nm) {
    fit <- tryCatch(suppressMessages(bcm_impute(sim$data, sim$vars, sim$data_ice,
                                                k0_prior = priors[[nm]], se = "sandwich",
                                                progress = FALSE)),
                    error = function(e) NULL)
    ba <- if (!is.null(fit) && nm != "flat") {
      tryCatch(bcm_bias_aware(fit, k0_range = k0_range)[5, ], error = function(e) NULL)
    }
    e <- if (is.null(fit)) NULL else fit$estimates[5, ]
    data.frame(k0 = k0, p = p, rep = r, prior = nm,
               est = if (is.null(e)) NA else e$estimate,
               se = if (is.null(e)) NA else e$se,
               ba_lower = if (is.null(ba)) NA else ba$lower,
               ba_upper = if (is.null(ba)) NA else ba$upper,
               k0_hat = if (is.null(fit)) NA else fit$map$k0)
  })
  out <- do.call(rbind, out)
  saveRDS(out, f)
  out
}

truth <- vapply(k0_grid, function(k) {
  simulate_bcm_data(n_per_arm = 10, k0 = k, seed = 1, n_truth = 2e6)$true_effect[["26"]]
}, numeric(1))
names(truth) <- k0_grid
print(truth)

grid <- expand.grid(r = seq_len(nrep), p = p_grid, k0 = k0_grid)
res <- do.call(rbind, parallel::mclapply(seq_len(nrow(grid)), function(i) {
  one(grid$r[i], grid$p[i], grid$k0[i])
}, mc.cores = cores))
res$truth <- truth[as.character(res$k0)]
write.csv(res, "validation/results/bias_aware.csv", row.names = FALSE)

z <- qnorm(0.975)
summ <- do.call(rbind, lapply(split(res, list(res$prior, res$p, res$k0), drop = TRUE), function(d) {
  d <- d[!is.na(d$est), ]
  ba_ok <- !is.na(d$ba_lower)
  data.frame(k0 = d$k0[1], p_missing = d$p[1], prior = d$prior[1], n = nrow(d),
             bias = mean(d$est - d$truth), emp_se = sd(d$est),
             rmse = sqrt(mean((d$est - d$truth)^2)),
             cov_wald = mean(abs(d$est - d$truth) < z * d$se),
             width_wald = mean(2 * z * d$se),
             cov_ba = if (any(ba_ok)) mean(d$ba_lower[ba_ok] < d$truth[ba_ok] &
                                             d$truth[ba_ok] < d$ba_upper[ba_ok]) else NA,
             width_ba = if (any(ba_ok)) mean(d$ba_upper[ba_ok] - d$ba_lower[ba_ok]) else NA,
             n_ba = sum(ba_ok))
}))
summ <- summ[order(summ$k0, summ$p_missing, match(summ$prior, names(priors))), ]
print(summ, digits = 3, row.names = FALSE)
write.csv(summ, "validation/results/bias_aware_summary.csv", row.names = FALSE)
