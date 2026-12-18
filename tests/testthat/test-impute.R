test_that("with complete data the estimate equals the ANCOVA estimate", {
  sim <- simulate_bcm_data(n_per_arm = 60, seed = 4, n_truth = 0)
  imp <- bcm_impute(sim$complete, sim$vars, sim$data_ice,
                    k0_prior = k0_normal(0, 10), se = "none")
  for (v in unique(sim$complete$visit)) {
    d <- sim$complete[sim$complete$visit == v, ]
    expect_equal(imp$estimates$estimate[imp$estimates$visit == v],
                 unname(coef(lm(outcome ~ group + baseline, d))[2]))
  }
})

test_that("conditional mean imputation with jackknife and bootstrap", {
  sim <- simulate_bcm_data(n_per_arm = 40, k0 = 0.5, p_post_ice_missing = 0.5,
                           p_missing = 0.05, seed = 5, n_truth = 0)
  jk <- bcm_impute(sim$data, sim$vars, sim$data_ice,
                   k0_prior = k0_normal(0, 2), se = "jackknife")
  expect_s3_class(jk, "bcm_impute")
  expect_equal(nrow(jk$replicates), 80)
  expect_true(all(jk$estimates$se > 0))
  expect_equal(jk$estimates$lower, jk$estimates$estimate - qnorm(0.975) * jk$estimates$se)
  expect_false(anyNA(jk$imputed))
  # observed outcomes are kept
  dat <- jk$data
  expect_equal(jk$imputed[!is.na(dat$Y)], dat$Y[!is.na(dat$Y)])
  expect_output(print(jk), "jackknife")

  bs1 <- bcm_impute(sim$data, sim$vars, sim$data_ice, k0_prior = k0_normal(0, 2),
                    se = "bootstrap", n_boot = 20, seed = 10)
  bs2 <- bcm_impute(sim$data, sim$vars, sim$data_ice, k0_prior = k0_normal(0, 2),
                    se = "bootstrap", n_boot = 20, seed = 10)
  expect_equal(bs1$estimates, bs2$estimates)
  expect_equal(bs1$estimates$estimate, jk$estimates$estimate, tolerance = 1e-5)
  expect_true(all(c("lower_pct", "upper_pct") %in% names(bs1$estimates)))
})

test_that("multiple imputation is reproducible and close to conditional mean", {
  sim <- simulate_bcm_data(n_per_arm = 60, k0 = 0, p_post_ice_missing = 1,
                           seed = 6, n_truth = 0)
  expect_error(bcm_impute(sim$data, sim$vars, sim$data_ice, k0_prior = k0_fixed(0),
                          method = "mi", se = "jackknife"), "deterministic")
  mi1 <- bcm_impute(sim$data, sim$vars, sim$data_ice, k0_prior = k0_fixed(0),
                    method = "mi", n_imp = 200, n_boot = 5, seed = 1)
  mi2 <- bcm_impute(sim$data, sim$vars, sim$data_ice, k0_prior = k0_fixed(0),
                    method = "mi", n_imp = 200, n_boot = 5, seed = 1)
  expect_equal(mi1$estimates, mi2$estimates)
  cm <- bcm_impute(sim$data, sim$vars, sim$data_ice, k0_prior = k0_fixed(0), se = "none")
  expect_equal(mi1$estimates$estimate, cm$estimates$estimate, tolerance = 0.05)
  expect_equal(mi1$map$k0, 0)
})

test_that("parallel and serial replicates agree", {
  skip_on_os("windows")
  skip_on_cran()
  sim <- simulate_bcm_data(n_per_arm = 30, k0 = 0.5, seed = 7, n_truth = 0)
  a <- bcm_impute(sim$data, sim$vars, sim$data_ice, k0_prior = k0_normal(0, 1),
                  se = "bootstrap", n_boot = 8, seed = 3, cores = 1)
  b <- bcm_impute(sim$data, sim$vars, sim$data_ice, k0_prior = k0_normal(0, 1),
                  se = "bootstrap", n_boot = 8, seed = 3, cores = 2)
  expect_equal(a$replicates, b$replicates)
})

test_that("bcm_impute requires a k0 prior", {
  sim <- simulate_bcm_data(n_per_arm = 10, seed = 1, n_truth = 0)
  expect_error(bcm_impute(sim$data, sim$vars, sim$data_ice), "k0_prior")
})
