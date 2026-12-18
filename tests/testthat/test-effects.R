test_that("treatment policy effect formula matches a direct calculation", {
  h <- rbind(c(-1, -2, -3), c(-0.5, -1, -1.5))
  pi <- rbind(c(0, 0.2, 0.1, 0.7), c(0.1, 0.1, 0.2, 0.6))
  k0 <- c(0.5, 1)
  out <- bcmref:::tp_effect_from(h, pi, k0)
  # final visit, first draw: P(D=3) h3 + P(D=1) k0 h1 + P(D=2) k0 h2
  expect_equal(out[1, 3], 0.7 * -3 + 0.2 * 0.5 * -1 + 0.1 * 0.5 * -2)
  # visit 1: everyone with D >= 1 is on treatment; D = 0 contributes 0
  expect_equal(out[2, 1], 0.9 * -0.5)
  # k0 = 1 and no D = 0: CIR-type carry forward
  expect_equal(out[2, 2], (0.2 + 0.6) * -1 + 0.1 * 1 * -0.5)
})

test_that("bcm_means implements the causal model", {
  par <- list(mu_c = c(0, 0, 0), mu_a = c(-1, -2, -3), alpha = matrix(c(1, 1, 1), 1),
              k0 = 0.5, k1 = 1)
  X <- matrix(c(0, 1, 0, 0), ncol = 1)
  M <- bcmref:::bcm_means(par, X, trt = c(0, 0, 1, 1), D = c(1, 3, 1, 0))
  expect_equal(M[1, ], c(0, 0, 0))           # control: D irrelevant
  expect_equal(M[2, ], c(1, 1, 1))           # covariate effect
  expect_equal(M[3, ], c(-1, -0.5, -0.5))    # ICE after visit 1, k0 = 0.5
  expect_equal(M[4, ], c(0, 0, 0))           # ICE before visit 1
})

test_that("conditional mean imputation matches the MVN conditional mean", {
  Sigma <- matrix(c(1, 0.5, 0.3, 0.5, 1, 0.5, 0.3, 0.5, 1), 3)
  M <- matrix(c(0, 1, 2), 2, 3, byrow = TRUE)
  Y <- rbind(c(1, NA, NA), c(NA, 2, NA))
  Yc <- bcmref:::impute_outcomes(Y, M, Sigma)
  expect_equal(Yc[1, 2:3], M[1, 2:3] + Sigma[2:3, 1] * (1 - 0))
  b <- Sigma[c(1, 3), 2]
  expect_equal(Yc[2, c(1, 3)], M[2, c(1, 3)] + b * (2 - 1))
  # random imputation has the right conditional variance
  set.seed(2)
  Ybig <- matrix(c(1, NA, NA), 20000, 3, byrow = TRUE)
  Mbig <- matrix(0, 20000, 3)
  draws <- bcmref:::impute_outcomes(Ybig, Mbig, Sigma, random = TRUE)
  V <- Sigma[2:3, 2:3] - Sigma[2:3, 1, drop = FALSE] %*% Sigma[1, 2:3, drop = FALSE]
  expect_equal(unname(cov(draws[, 2:3])), V, tolerance = 0.03)
})

test_that("k1 decays the maintained effect with time since the ICE", {
  h <- rbind(c(-1, -2, -3))
  pi <- rbind(c(0, 0.2, 0.1, 0.7))
  times <- c(4, 8, 14)
  out <- bcmref:::tp_effect_from(h, pi, k0 = 0.8, k1 = 0.9, times = times)
  expect_equal(out[1, 3], 0.7 * -3 + 0.8 * (0.2 * -1 * 0.9^10 + 0.1 * -2 * 0.9^6))
  expect_equal(out[1, 2], 0.8 * -2 + 0.8 * 0.2 * -1 * 0.9^4)
  # k1 = 1 reproduces the constant-effect model
  expect_equal(bcmref:::tp_effect_from(h, pi, 0.5, 1, times),
               bcmref:::tp_effect_from(h, pi, 0.5))

  par <- list(mu_c = c(0, 0, 0), mu_a = c(-1, -2, -3), alpha = matrix(0, 0, 3),
              k0 = 1, k1 = 0.5)
  M <- bcmref:::bcm_means(par, matrix(0, 2, 0), trt = c(1, 1), D = c(1, 2),
                          times = c(1, 2, 4))
  expect_equal(M[1, ], c(-1, -0.5, -0.125))
  expect_equal(M[2, ], c(-1, -2, -0.5))
})
