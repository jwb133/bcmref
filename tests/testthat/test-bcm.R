test_that("bcm fits, summarises and gives the observed-data log-likelihood", {
  skip_on_cran()
  sim <- simulate_bcm_data(n_per_arm = 60, k0 = 0.5, p_post_ice_missing = 0.5,
                           p_missing = 0.1, seed = 8, n_truth = 0)
  fit <- suppressWarnings(bcm(sim$data, sim$vars, sim$data_ice, k0_prior = prior_normal(0, 1),
             k1_prior = prior_beta(5, 1), chains = 1, iter = 400, seed = 1, log_lik = TRUE))
  expect_s3_class(fit, "bcm_fit")
  s <- summary(fit)
  expect_equal(nrow(s$tp_effect), 5)
  expect_equal(s$tp_effect$variable, as.character(c(4, 8, 14, 20, 26)))
  expect_output(print(fit), "Treatment policy effect")
  expect_output(print(s), "Maintained effect parameter")

  # log-likelihood of each subject's observed outcomes, recomputed in R
  dr <- posterior::as_draws_matrix(fit$draws)
  dat <- fit$data
  K <- dat$K
  xc <- dat$covariate_data$baseline - mean(dat$covariate_data$baseline)
  for (s in c(1, 100)) {
    g <- function(p) as.numeric(dr[s, grep(paste0("^", p, "\\["), colnames(dr))])
    mu_c <- g("mu_c"); mu_a <- g("mu_a"); alpha <- g("alpha")
    Sigma <- matrix(g("Sigma"), K); k0 <- as.numeric(dr[s, "k0"])
    k1 <- as.numeric(dr[s, "k1"]); tt <- as.numeric(dat$visits)
    ll <- vapply(seq_len(dat$n), function(i) {
      m <- mu_c + alpha * xc[i]
      if (dat$trt[i] == 1) {
        d <- dat$D[i]; dl <- mu_a - mu_c
        if (d > 0) m[1:d] <- m[1:d] + dl[1:d]
        if (d > 0 && d < K) {
          m[(d + 1):K] <- m[(d + 1):K] + k0 * k1^(tt[(d + 1):K] - tt[d]) * dl[d]
        }
      }
      o <- !is.na(dat$Y[i, ])
      if (!any(o)) return(0)
      L <- chol(Sigma[o, o, drop = FALSE])
      r <- backsolve(L, dat$Y[i, o] - m[o], transpose = TRUE)
      -0.5 * sum(r^2) - sum(log(diag(L))) - 0.5 * sum(o) * log(2 * pi)
    }, numeric(1))
    expect_equal(unname(g("log_lik")), ll, tolerance = 1e-8)
  }

  # treatment policy effect is consistent with its components
  h <- matrix(as.numeric(dr[, paste0("hyp_effect[", 1:K, "]")]), ncol = K)
  pi <- matrix(as.numeric(dr[, paste0("pi_ice[", 1:(K + 1), "]")]), ncol = K + 1)
  tp <- bcmref:::tp_effect_from(h, pi, as.numeric(dr[, "k0"]), as.numeric(dr[, "k1"]),
                                as.numeric(dat$visits))
  expect_equal(as.vector(tp), as.numeric(dr[, paste0("tp_effect[", 1:K, "]")]),
               tolerance = 1e-8)
})

test_that("prior sensitivity analysis without post-ICE data", {
  skip_on_cran()
  sim <- simulate_bcm_data(n_per_arm = 60, k0 = 0, p_post_ice_missing = 1,
                           seed = 9, n_truth = 0)
  fit <- suppressWarnings(bcm(sim$data, sim$vars, sim$data_ice, k0_prior = prior_fixed(0),
             chains = 1, iter = 400, seed = 1))
  sens <- bcm_prior_sensitivity(fit, list(j2r = prior_fixed(0), wide = prior_normal(0, 1)),
                             seed = 1)
  expect_equal(sens$label, c("j2r", "wide"))
  expect_equal(sens$mean[1], summary(fit)$tp_effect$mean[5], tolerance = 1e-10)
  expect_gt(sens$sd[2], sens$sd[1])
  # k0 = 1 with k1 = 0 is J2R (the effect vanishes immediately after the ICE)
  s01 <- bcm_prior_sensitivity(fit, prior_fixed(1), prior_fixed(0))
  expect_equal(s01$mean, sens$mean[1], tolerance = 1e-10)
  # decaying effect lies between J2R and CIR
  cir <- bcm_prior_sensitivity(fit, prior_fixed(1))
  dec <- bcm_prior_sensitivity(fit, prior_fixed(1), list(prior_fixed(0.9), prior_beta(9, 1)))
  expect_equal(nrow(dec), 2)
  expect_true(all(dec$mean > cir$mean & dec$mean < sens$mean[1]))
  expect_error(bcm_prior_sensitivity(fit, prior_fixed(1), prior_normal(1, 1)), "non-negative")

  sim2 <- simulate_bcm_data(n_per_arm = 30, p_post_ice_missing = 0, seed = 9, n_truth = 0)
  fit2 <- suppressWarnings(bcm(sim2$data, sim2$vars, sim2$data_ice, k0_prior = prior_normal(0, 1),
              chains = 1, iter = 200, seed = 1))
  expect_error(bcm_prior_sensitivity(fit2, prior_fixed(0)), "refit")
})

test_that("bcm handles no covariates and fixed k0", {
  skip_on_cran()
  sim <- simulate_bcm_data(n_per_arm = 40, seed = 10, n_truth = 0)
  v <- sim$vars
  v$covariates <- character()
  fit <- suppressWarnings(bcm(sim$data, v, sim$data_ice, k0_prior = prior_fixed(1),
             chains = 1, iter = 300, seed = 1))
  expect_equal(unique(as.numeric(posterior::extract_variable(fit$draws, "k0"))), 1)
  expect_false(any(grepl("^alpha", posterior::variables(fit$draws))))
})
