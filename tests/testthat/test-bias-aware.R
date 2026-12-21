test_that("critical value is the quantile of a folded normal", {
  cv <- bcmref:::bias_aware_cv
  expect_equal(cv(0, 0.05), qnorm(0.975))
  t <- 1.3
  c13 <- cv(t, 0.05)
  expect_equal(pnorm(c13 - t) - pnorm(-c13 - t), 0.95, tolerance = 1e-8)
  expect_equal(cv(10, 0.05), 10 + qnorm(0.95), tolerance = 1e-6)
})

test_that("bias formula matches the change in the estimate when the prior moves", {
  skip_on_cran()
  sim <- simulate_bcm_data(n_per_arm = 150, k0 = 0.5, p_post_ice_missing = 0.9,
                           p_missing = 0.05, seed = 11, n_truth = 0)
  fit <- function(m) suppressMessages(bcm_impute(sim$data, sim$vars, sim$data_ice,
                                                 k0_prior = prior_normal(m, 0.25),
                                                 se = "sandwich"))
  f0 <- fit(0)
  f1 <- fit(0.05)
  slope <- (f1$estimates$estimate - f0$estimates$estimate) / 0.05
  # with prior N(0, s^2), bias(k0) = a (0 - k0) / s^2 and d est / d m = a / s^2,
  # so over k0 in [0, 1] the bias runs from 0 to -slope
  ba <- bcm_bias_aware(f0, k0_range = c(0, 1))
  big <- abs(slope) > 0.01
  expect_equal(pmax(abs(ba$bias_lower), abs(ba$bias_upper))[big], abs(slope)[big],
               tolerance = 0.05)
  expect_true(all(ba$upper - ba$lower >= ba$upper_wald - ba$lower_wald - 1e-10))
  # the interval allows for the bias: shifted away from the prior's pull
  expect_true(all(ba$lower <= ba$lower_wald + 1e-10))
})

test_that("bias-aware intervals reduce to Wald intervals with a flat prior", {
  sim <- simulate_bcm_data(n_per_arm = 60, k0 = 0.5, p_post_ice_missing = 0.3,
                           seed = 12, n_truth = 0)
  f <- bcm_impute(sim$data, sim$vars, sim$data_ice, k0_prior = prior_normal(0, 100),
                  se = "sandwich")
  ba <- bcm_bias_aware(f, k0_range = c(0, 1))
  expect_equal(ba$lower, ba$lower_wald, tolerance = 1e-3)
  expect_equal(ba$upper, ba$upper_wald, tolerance = 1e-3)
  expect_equal(ba$se, f$estimates$se)
})

test_that("bias-aware intervals check their inputs", {
  sim <- simulate_bcm_data(n_per_arm = 40, k0 = 1, k1 = 0.9, p_post_ice_missing = 0.3,
                           seed = 13, n_truth = 0)
  f <- bcm_impute(sim$data, sim$vars, sim$data_ice, k0_prior = prior_normal(1, 0.5),
                  k1_prior = prior_beta(5, 1.5), se = "sandwich")
  expect_error(bcm_bias_aware(f), "k0_range")
  expect_error(bcm_bias_aware(f, k0_range = c(1, 0)), "lower <= upper")
  expect_error(bcm_bias_aware(f, k1_range = c(0.5, 1.2)), "support")
  expect_error(bcm_bias_aware(f, k1_range = c(0.5, 1)), "infinite")
  both <- bcm_bias_aware(f, k0_range = c(0.5, 1), k1_range = c(0.8, 0.99))
  one <- bcm_bias_aware(f, k0_range = c(0.5, 1))
  expect_true(all(both$bias_upper - both$bias_lower >= one$bias_upper - one$bias_lower - 1e-12))
  g <- bcm_impute(sim$data, sim$vars, sim$data_ice, k0_prior = prior_fixed(1),
                  k1_prior = prior_beta(5, 1.5), se = "none")
  expect_error(bcm_bias_aware(g, k1_range = c(0.5, 0.9)), "no standard errors")
  h <- bcm_impute(sim$data, sim$vars, sim$data_ice, k0_prior = prior_fixed(1),
                  k1_prior = prior_beta(5, 1.5), se = "sandwich")
  expect_error(bcm_bias_aware(h, k0_range = c(0.5, 1)), "fixed")
})
