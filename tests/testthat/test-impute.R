test_that("with complete data the estimate equals the ANCOVA estimate", {
  sim <- simulate_bcm_data(n_per_arm = 60, seed = 4, n_truth = 0)
  imp <- bcm_impute(sim$complete, sim$vars, sim$data_ice,
                    k0_prior = prior_normal(0, 10), se = "none")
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
                   k0_prior = prior_normal(0, 2), se = "jackknife")
  expect_s3_class(jk, "bcm_impute")
  expect_equal(nrow(jk$replicates), 80)
  expect_true(all(jk$estimates$se > 0))
  expect_equal(jk$estimates$lower, jk$estimates$estimate - qnorm(0.975) * jk$estimates$se)
  expect_false(anyNA(jk$imputed))
  # observed outcomes are kept
  dat <- jk$data
  expect_equal(jk$imputed[!is.na(dat$Y)], dat$Y[!is.na(dat$Y)])
  expect_output(print(jk), "jackknife")

  bs1 <- bcm_impute(sim$data, sim$vars, sim$data_ice, k0_prior = prior_normal(0, 2),
                    se = "bootstrap", n_boot = 20, seed = 10)
  bs2 <- bcm_impute(sim$data, sim$vars, sim$data_ice, k0_prior = prior_normal(0, 2),
                    se = "bootstrap", n_boot = 20, seed = 10)
  expect_equal(bs1$estimates, bs2$estimates)
  expect_equal(bs1$estimates$estimate, jk$estimates$estimate, tolerance = 1e-5)
  expect_true(all(c("lower_pct", "upper_pct") %in% names(bs1$estimates)))
})

test_that("multiple imputation is reproducible and close to conditional mean", {
  sim <- simulate_bcm_data(n_per_arm = 60, k0 = 0, p_post_ice_missing = 1,
                           seed = 6, n_truth = 0)
  expect_error(bcm_impute(sim$data, sim$vars, sim$data_ice, k0_prior = prior_fixed(0),
                          method = "mi", se = "jackknife"), "deterministic")
  mi1 <- bcm_impute(sim$data, sim$vars, sim$data_ice, k0_prior = prior_fixed(0),
                    method = "mi", n_imp = 200, n_boot = 5, seed = 1)
  mi2 <- bcm_impute(sim$data, sim$vars, sim$data_ice, k0_prior = prior_fixed(0),
                    method = "mi", n_imp = 200, n_boot = 5, seed = 1)
  expect_equal(mi1$estimates, mi2$estimates)
  cm <- bcm_impute(sim$data, sim$vars, sim$data_ice, k0_prior = prior_fixed(0), se = "none")
  expect_equal(mi1$estimates$estimate, cm$estimates$estimate, tolerance = 0.05)
  expect_equal(mi1$map$k0, 0)
})

test_that("parallel and serial replicates agree", {
  skip_on_os("windows")
  skip_on_cran()
  sim <- simulate_bcm_data(n_per_arm = 30, k0 = 0.5, seed = 7, n_truth = 0)
  a <- bcm_impute(sim$data, sim$vars, sim$data_ice, k0_prior = prior_normal(0, 1),
                  se = "bootstrap", n_boot = 8, seed = 3, cores = 1)
  b <- bcm_impute(sim$data, sim$vars, sim$data_ice, k0_prior = prior_normal(0, 1),
                  se = "bootstrap", n_boot = 8, seed = 3, cores = 2)
  expect_equal(a$replicates, b$replicates)
})

test_that("bcm_impute requires a k0 prior", {
  sim <- simulate_bcm_data(n_per_arm = 10, seed = 1, n_truth = 0)
  expect_error(bcm_impute(sim$data, sim$vars, sim$data_ice), "k0_prior")
})

test_that("bcm_impute estimates k1 and warns when k0 and k1 are not separable", {
  sim <- simulate_bcm_data(n_per_arm = 150, k0 = 1, k1 = 0.9, p_post_ice_missing = 0,
                           seed = 11, n_truth = 0)
  imp <- bcm_impute(sim$data, sim$vars, sim$data_ice, k0_prior = prior_fixed(1),
                    k1_prior = prior_beta(1.5, 1), se = "none")
  expect_true(imp$map$k1 > 0.7 && imp$map$k1 < 1)
  expect_equal(imp$map$k0, 1)
  expect_output(print(imp), "MAP estimate of k1")
  # k1 fixed at 1 is the default
  a <- bcm_impute(sim$data, sim$vars, sim$data_ice, k0_prior = prior_normal(0, 5), se = "none")
  b <- bcm_impute(sim$data, sim$vars, sim$data_ice, k0_prior = prior_normal(0, 5),
                  k1_prior = prior_fixed(1), se = "none")
  expect_equal(a$estimates, b$estimates)

  # two follow-up visits: post-ICE outcomes only ever 4 weeks after the ICE
  sim2 <- simulate_bcm_data(n_per_arm = 60, times = c(0, 4, 8), mu_c = c(7.9, 7.8, 7.8),
                            mu_a = c(7.9, 7.5, 7.2), sd = c(0.7, 0.9, 1),
                            ice_coef = list(active = cbind(base = 0.3, prev = 1.1),
                                            reference = cbind(base = 0.3, prev = 1.1)),
                            p_post_ice_missing = 0, seed = 3, n_truth = 0)
  expect_warning(bcm_impute(sim2$data, sim2$vars, sim2$data_ice,
                            k0_prior = prior_normal(0.5, 0.5),
                            k1_prior = prior_beta(2, 1), se = "none"),
                 "cannot distinguish")
})

test_that("bcm_impute keeps the imputed datasets", {
  sim <- simulate_bcm_data(n_per_arm = 30, k0 = 0.5, p_post_ice_missing = 0.5,
                           p_missing = 0.05, seed = 12, n_truth = 0)
  mi <- bcm_impute(sim$data, sim$vars, sim$data_ice, k0_prior = prior_normal(0, 2),
                   method = "mi", n_imp = 4, n_boot = 3, seed = 2)
  dat <- mi$data
  expect_length(mi$imputed, 4)
  for (Yc in mi$imputed) {
    expect_false(anyNA(Yc))
    expect_equal(Yc[!is.na(dat$Y)], dat$Y[!is.na(dat$Y)])
  }
  # imputations differ, and reproduce the reported estimate
  expect_false(isTRUE(all.equal(mi$imputed[[1]], mi$imputed[[2]])))
  long <- bcm_imputed_data(mi)
  expect_equal(nrow(long), 4 * nrow(sim$complete))
  expect_equal(names(long)[1], ".imp")
  expect_type(long$visit, typeof(sim$data$visit))
  est <- sapply(split(long, long$.imp), function(d) {
    sapply(sort(unique(d$visit)), function(v) {
      coef(lm(outcome ~ group + baseline, d[d$visit == v, ]))[2]
    })
  })
  expect_equal(unname(rowMeans(est)), mi$estimates$estimate)
  # observed values match the input data
  m <- merge(long[long$.imp == 1, ], sim$data, by = c("id", "visit"))
  ok <- !is.na(m$outcome.y)
  expect_equal(m$outcome.x[ok], m$outcome.y[ok])
  expect_equal(m$.imputed, !ok)

  wide <- bcm_imputed_data(mi, "wide")
  expect_equal(nrow(wide), 4 * dat$n)
  expect_true(all(dat$visits %in% names(wide)))

  cm <- bcm_impute(sim$data, sim$vars, sim$data_ice, k0_prior = prior_normal(0, 2), se = "none")
  lc <- bcm_imputed_data(cm)
  expect_false(".imp" %in% names(lc))
  expect_equal(nrow(lc), nrow(sim$complete))
})

test_that("return_imps keeps the imputations from each bootstrap sample", {
  sim <- simulate_bcm_data(n_per_arm = 30, k0 = 0.5, p_post_ice_missing = 0.5,
                           p_missing = 0.05, seed = 12, n_truth = 0)
  a <- bcm_impute(sim$data, sim$vars, sim$data_ice, k0_prior = prior_normal(0, 2),
                  method = "mi", n_imp = 3, n_boot = 4, seed = 2)
  b <- bcm_impute(sim$data, sim$vars, sim$data_ice, k0_prior = prior_normal(0, 2),
                  method = "mi", n_imp = 3, n_boot = 4, seed = 2, return_imps = TRUE)
  # keeping the imputations does not change the results
  expect_equal(a$estimates, b$estimates)
  expect_equal(a$replicates, b$replicates)
  expect_null(a$replicate_imputed)
  expect_error(bcm_imputed_data(a, replicate = 1), "return_imps")

  expect_length(b$replicate_imputed, 4)
  r <- b$replicate_imputed[[2]]
  expect_length(r$imputed, 3)
  expect_equal(nrow(r$imputed[[1]]), length(r$idx))
  dat <- b$data
  Yo <- dat$Y[r$idx, ]
  expect_equal(r$imputed[[1]][!is.na(Yo)], Yo[!is.na(Yo)])

  # re-analysing a bootstrap sample's imputations reproduces its estimate
  d <- bcm_imputed_data(b, replicate = 2)
  expect_equal(unique(d$.replicate), 2)
  expect_equal(nrow(d), 3 * length(r$idx) * dat$K)
  est <- sapply(split(d, d$.imp), function(di) {
    sapply(sort(unique(di$visit)), function(v) {
      coef(lm(outcome ~ group + baseline, di[di$visit == v, ]))[2]
    })
  })
  expect_equal(unname(rowMeans(est)), unname(b$replicates[2, ]))

  all <- bcm_imputed_data(b, replicate = "all")
  expect_setequal(unique(all$.replicate), 1:4)
  w <- bcm_imputed_data(b, "wide", replicate = 1)
  expect_equal(nrow(w), 3 * dat$n)
  expect_error(bcm_imputed_data(b, replicate = 5), "between 1 and 4")

  # conditional mean with bootstrap
  cm <- bcm_impute(sim$data, sim$vars, sim$data_ice, k0_prior = prior_normal(0, 2),
                   se = "bootstrap", n_boot = 2, seed = 2, return_imps = TRUE)
  expect_true(is.matrix(cm$replicate_imputed[[1]]$imputed))
  expect_false(".imp" %in% names(bcm_imputed_data(cm, replicate = 1)))
})

test_that("sandwich SEs equal robust ANCOVA SEs with complete data", {
  sim <- simulate_bcm_data(n_per_arm = 50, seed = 4, n_truth = 0)
  a <- bcm_impute(sim$complete, sim$vars, sim$data_ice, k0_prior = prior_normal(0, 10),
                  se = "sandwich")
  hc0 <- sapply(sort(unique(sim$complete$visit)), function(v) {
    d <- sim$complete[sim$complete$visit == v, ]
    X <- model.matrix(~ group + baseline, d)
    B <- solve(crossprod(X))
    sqrt((B %*% crossprod(X * resid(lm(outcome ~ group + baseline, d))) %*% B)[2, 2])
  })
  expect_equal(a$estimates$se, hc0, tolerance = 1e-6)
  expect_equal(sqrt(diag(a$vcov)), a$estimates$se, ignore_attr = TRUE)
  expect_output(print(a), "sandwich")
})

test_that("sandwich SEs are close to jackknife SEs", {
  skip_on_cran()
  sim <- simulate_bcm_data(n_per_arm = 80, k0 = 1, k1 = 0.9, p_post_ice_missing = 0.5,
                           p_missing = 0.05, seed = 2, n_truth = 0)
  args <- list(sim$data, sim$vars, sim$data_ice, k0_prior = prior_normal(1, 0.5),
               k1_prior = prior_beta(5, 1.5))
  sw <- do.call(bcm_impute, c(args, se = "sandwich"))
  jk <- do.call(bcm_impute, c(args, se = "jackknife", progress = FALSE))
  expect_equal(sw$estimates$estimate, jk$estimates$estimate)
  expect_equal(sw$estimates$se, jk$estimates$se, tolerance = 0.05)
})

test_that("sandwich SEs are refused where they are not valid", {
  sim <- simulate_bcm_data(n_per_arm = 40, k0 = 0, p_post_ice_missing = 1, seed = 3, n_truth = 0)
  expect_error(bcm_impute(sim$data, sim$vars, sim$data_ice, k0_prior = prior_fixed(0),
                          method = "mi", se = "sandwich"), "deterministic")
  # k0 not identified: no post-ICE data and a flat prior
  expect_error(suppressWarnings(
    bcm_impute(sim$data, sim$vars, sim$data_ice, k0_prior = prior_uniform(0, 1), se = "sandwich")),
    "not negative definite")
  # MAP at the kink of a triangular prior, or at a bound
  expect_error(bcmref:::check_interior(0.5, prior_triangular(0, 0.5, 1), "k0", TRUE), "triangular")
  expect_error(bcmref:::check_interior(1, prior_uniform(0, 1), "k1", TRUE), "bound")
  expect_silent(bcmref:::check_interior(0.7, prior_beta(2, 2), "k1", TRUE))
  # with no post-ICE data the MAP of k0 is the mode of a triangular prior,
  # a kink in the log density: the MAP fit succeeds, the sandwich is refused
  tri <- suppressMessages(bcm_impute(sim$data, sim$vars, sim$data_ice,
                                     k0_prior = prior_triangular(0, 0.5, 1), se = "none"))
  expect_equal(tri$map$k0, 0.5, tolerance = 1e-4)
  expect_error(suppressMessages(bcm_impute(sim$data, sim$vars, sim$data_ice,
                                           k0_prior = prior_triangular(0, 0.5, 1),
                                           se = "sandwich")), "triangular")
  # J2R with no post-ICE data is fine
  j2r <- bcm_impute(sim$data, sim$vars, sim$data_ice, k0_prior = prior_fixed(0), se = "sandwich")
  expect_true(all(j2r$estimates$se > 0))
})
