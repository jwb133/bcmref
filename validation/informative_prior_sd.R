# Companion to informative_prior.R: the same datasets (same seeds), analysed
# with priors for k0 centred on the true value (0.5) but less informative
# than N(0.5, 0.25^2): N(0.5, 0.5^2) and N(0.5, 1^2). Sandwich SEs only.
#
# Run from the package root:  Rscript validation/informative_prior_sd.R
# Takes about 15 minutes on 4 cores. Replicates are cached in cache_dir.

library(bcmref)
nrep <- 400
cores <- 4
cache_dir <- Sys.getenv("BCM_SIM_CACHE", "validation/cache_informative_prior_sd")
dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)
p_grid <- c(0.8, 0.9, 0.95)
priors <- list(centred_sd0.5 = prior_normal(0.5, 0.5), centred_sd1 = prior_normal(0.5, 1))

one <- function(r, p) {
  f <- file.path(cache_dir, sprintf("p%02d_r%04d.rds", round(100 * p), r))
  if (file.exists(f)) return(readRDS(f))
  sim <- simulate_bcm_data(n_per_arm = 200, k0 = 0.5, p_post_ice_missing = p,
                           p_missing = 0.05, seed = 30000 + r, n_truth = 0)
  out <- do.call(rbind, lapply(names(priors), function(nm) {
    sw <- tryCatch(suppressMessages(bcm_impute(sim$data, sim$vars, sim$data_ice,
                                               k0_prior = priors[[nm]], se = "sandwich",
                                               progress = FALSE)),
                   error = function(e) NULL)
    data.frame(p = p, rep = r, prior = nm,
               est = if (is.null(sw)) NA else sw$estimates$estimate[5],
               se_sw = if (is.null(sw)) NA else sw$estimates$se[5],
               k0 = if (is.null(sw)) NA else sw$map$k0)
  }))
  saveRDS(out, f)
  out
}

truth <- simulate_bcm_data(n_per_arm = 10, k0 = 0.5, seed = 1, n_truth = 2e6)$true_effect[["26"]]
grid <- expand.grid(r = seq_len(nrep), p = p_grid)
res <- do.call(rbind, parallel::mclapply(seq_len(nrow(grid)), function(i) one(grid$r[i], grid$p[i]),
                                         mc.cores = cores))
write.csv(res, "validation/results/informative_prior_sd.csv", row.names = FALSE)

z <- qnorm(0.975)
summ <- do.call(rbind, lapply(split(res, list(res$prior, res$p), drop = TRUE), function(d) {
  d <- d[!is.na(d$est), ]
  data.frame(p_missing = d$p[1], prior = d$prior[1], n = nrow(d),
             bias = mean(d$est) - truth, emp_se = sd(d$est),
             rmse = sqrt(mean((d$est - truth)^2)), se_sandwich = mean(d$se_sw),
             cov_sandwich = mean(abs(d$est - truth) < z * d$se_sw),
             k0_mean = mean(d$k0), k0_sd = sd(d$k0))
}))
summ <- summ[order(match(summ$prior, names(priors)), summ$p_missing), ]
print(summ, digits = 3, row.names = FALSE)
write.csv(summ, "validation/results/informative_prior_sd_summary.csv", row.names = FALSE)
