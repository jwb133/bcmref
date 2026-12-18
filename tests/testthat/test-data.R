test_that("bcm_data builds wide outcomes, groups and ICE times", {
  d <- toy_data()
  d <- d[!(d$id == 2 & d$visit == "w2"), ]  # absent row = missing
  ice <- data.frame(id = c(4, 6, 1), visit = c("w2", "w1", "w3"))
  dat <- bcm_data(d, toy_vars(), ice, reference = "pbo")
  expect_equal(dat$n, 6)
  expect_equal(dat$K, 3)
  expect_equal(dat$visits, c("w1", "w2", "w3"))
  expect_equal(dat$trt, c(0, 0, 0, 1, 1, 1))
  expect_equal(dat$D, c(2L, 3L, 3L, 1L, 3L, 0L))
  expect_true(is.na(dat$Y[2, 2]))
  expect_equal(dat$Y[5, ], c(w1 = 2, w2 = 3, w3 = 4))
  expect_equal(unname(dat$n_post_ice_obs), c(1, 1))
  expect_equal(colnames(dat$X), "base")
  expect_equal(mean(dat$X[, 1]), 0)
  expect_output(print(dat), "6 subjects")
})

test_that("reference defaults to the first group level", {
  d <- toy_data()
  d$group <- factor(d$group, levels = c("pbo", "act"))
  dat <- bcm_data(d, toy_vars())
  expect_equal(dat$groups[["reference"]], "pbo")
  expect_true(all(dat$D == 3))
})

test_that("bcm_data validates its input", {
  d <- toy_data()
  expect_error(bcm_data(d, bcm_vars("id", "visit", "nope", "group")), "not found")
  d3 <- d; d3$group[1:3] <- "other"
  expect_error(bcm_data(d3, toy_vars()), "exactly two")
  expect_error(bcm_data(rbind(d, d[1, ]), toy_vars()), "more than one row")
  dm <- d; dm$base[1] <- NA
  expect_error(bcm_data(dm, toy_vars()), "missing values")
  dv <- d; dv$base[1] <- 99
  expect_error(bcm_data(dv, toy_vars()), "not constant")
  expect_error(bcm_data(d, toy_vars(), data.frame(id = 1, visit = "w9")), "visits not in")
  expect_error(bcm_data(d, toy_vars(), data.frame(id = 99, visit = "w1")), "subjects not in")
  dg <- d; dg$group[1] <- "act"
  expect_error(bcm_data(dg, toy_vars()), "constant within subject")
})

test_that("make_stan_data groups subjects by observation pattern", {
  d <- toy_data()
  dat <- bcm_data(d, toy_vars(), data.frame(id = 4, visit = "w3"), reference = "pbo")
  sd <- bcmref:::make_stan_data(dat, priors = bcm_priors(), k0_prior = prior_normal())
  ord <- attr(sd, "order")
  expect_equal(sd$N, sum(!is.na(d$y)))
  # every subject's observed values are found at ystart in the right order
  for (p in seq_len(sd$n_pat)) {
    vis <- sd$pat_vis[sd$pat_vis_start[p] + seq_len(sd$pat_nobs[p]) - 1]
    for (s in seq_len(sd$pat_nsub[p])) {
      i <- sd$pat_first[p] + s - 1
      yi <- sd$y[sd$ystart[i] + seq_len(sd$pat_nobs[p]) - 1]
      orig <- (dat$Y[ord[i], vis] - dat$y_center) / dat$y_scale
      expect_equal(yi, unname(orig))
    }
  }
  # subject with no observed outcomes is not in any pattern
  expect_equal(sum(sd$pat_nsub), 5)
  # default ICE prior: no D = 0 in the active arm
  expect_equal(as.vector(sd$ice_prior), c(0, 1, 1, 1))
})

test_that("visit times are taken from numeric visits or from `times`", {
  sim <- simulate_bcm_data(n_per_arm = 10, seed = 1, n_truth = 0)
  dat <- bcm_data(sim$data, sim$vars, sim$data_ice)
  expect_equal(dat$times, c(4, 8, 14, 20, 26))

  d <- toy_data()  # factor visits
  dat <- bcm_data(d, toy_vars())
  expect_null(dat$times)
  expect_equal(bcmref:::dat_times(dat, prior_fixed(1)), 1:3)
  expect_error(bcmref:::dat_times(dat, prior_beta(2, 1)), "times")
  dat <- bcm_data(d, toy_vars(), times = c(w3 = 12, w1 = 4, w2 = 8))
  expect_equal(dat$times, c(4, 8, 12))
  expect_error(bcm_data(d, toy_vars(), times = c(4, 8)), "one value per visit")
  expect_error(bcm_data(d, toy_vars(), times = c(4, 8, 8)), "strictly increasing")
  expect_error(bcm_data(d, toy_vars(), times = c(a = 1, b = 2, c = 3)), "names")
})
