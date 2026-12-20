# How the precision of conditional mean imputation (bcm_impute) depends on the
# amount of post-ICE data: empirical SE, mean sandwich SE and coverage as the
# probability that a subject's post-ICE outcomes are all missing goes from 0
# to 0.95.
#
# Data: simulate_bcm_data() defaults (200/arm, high ICE rate), true k0 = 0.5,
# 5% sporadic MCAR missingness. k0 prior N(0, 10^2) (essentially flat). The
# complete-data ANCOVA of the same datasets (no missing outcomes) gives the
# best achievable precision. p = 1 is omitted: k0 is then not identified and
# its estimate is the prior.
#
# Run from the package root:  Rscript validation/postice_missing.R
# Takes about 1 hour on 4 cores.

library(bcmref)
nrep <- 1000
cores <- 4
p_grid <- c(0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95)

one <- function(r, p) {
  sim <- simulate_bcm_data(n_per_arm = 200, k0 = 0.5, p_post_ice_missing = p,
                           p_missing = 0.05, seed = 20000 + r, n_truth = 0)
  dat <- bcm_data(sim$data, sim$vars, sim$data_ice)
  n_pts <- sum(dat$trt == 1 & dat$D < dat$K &
                 rowSums(!is.na(dat$Y) & col(dat$Y) > dat$D) > 0)
  cm <- tryCatch(suppressMessages(bcm_impute(sim$data, sim$vars, sim$data_ice,
                                             k0_prior = prior_normal(0, 10),
                                             se = "sandwich", progress = FALSE)),
                 error = function(e) NULL)
  cc <- subset(sim$complete, visit == 26)
  an <- summary(lm(outcome ~ group + baseline, cc))$coef[2, 1:2]
  e <- if (is.null(cm)) rep(NA, 2) else unlist(cm$estimates[5, c("estimate", "se")])
  c(p = p, n_post_ice_pts = n_pts, est = e[[1]], se = e[[2]],
    k0 = if (is.null(cm)) NA else cm$map$k0, full_est = an[[1]], full_se = an[[2]])
}

truth <- simulate_bcm_data(n_per_arm = 10, k0 = 0.5, seed = 1, n_truth = 2e6)$true_effect[["26"]]
cat("True effect at final visit:", truth, "\n")

res <- as.data.frame(do.call(rbind, lapply(p_grid, function(p) {
  do.call(rbind, parallel::mclapply(seq_len(nrep), one, p = p, mc.cores = cores))
})))
write.csv(res, "validation/results/postice_missing.csv", row.names = FALSE)

z <- qnorm(0.975)
summ <- do.call(rbind, lapply(split(res, res$p), function(d) {
  ok <- !is.na(d$est)
  dd <- d[ok, ]
  data.frame(p_missing = d$p[1], post_ice_pts = mean(d$n_post_ice_pts),
             failures = sum(!ok), bias = mean(dd$est) - truth,
             emp_se = sd(dd$est), mean_se = mean(dd$se),
             coverage = mean(abs(dd$est - truth) < z * dd$se),
             emp_se_complete = sd(dd$full_est),
             rel_efficiency = var(dd$full_est) / var(dd$est),
             k0_mean = mean(dd$k0), k0_sd = sd(dd$k0))
}))
print(summ, digits = 3, row.names = FALSE)
write.csv(summ, "validation/results/postice_missing_summary.csv", row.names = FALSE)

# plot of empirical and sandwich SE against the probability of missingness
png("validation/results/postice_missing.png", width = 1600, height = 1100, res = 200)
with(summ, {
  plot(p_missing, emp_se, type = "b", pch = 19, ylim = range(0, emp_se, mean_se, emp_se_complete),
       xlab = "Probability post-ICE outcomes missing", ylab = "SE of estimate at final visit",
       main = "Conditional mean imputation, 200 patients per arm")
  lines(p_missing, mean_se, type = "b", pch = 1, lty = 2)
  lines(p_missing, emp_se_complete, lty = 3)
  legend("topleft", c("Empirical SE", "Mean sandwich SE", "Complete-data ANCOVA (empirical)"),
         pch = c(19, 1, NA), lty = c(1, 2, 3), bty = "n")
})
dev.off()
