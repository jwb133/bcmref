#' Simulate trial data under the reference-based causal model
#'
#' Simulates a two-arm trial with a continuous outcome measured at baseline
#' and several follow-up visits, treatment discontinuation (the intercurrent
#' event, ICE) and missing outcomes. The defaults follow the simulation
#' studies of Nansereko et al. (2026a, b), which were based on the PIONEER 1
#' trial (HbA1c at weeks 0, 4, 8, 14, 20 and 26).
#'
#' @param n_per_arm Number of subjects per arm.
#' @param times Visit times, the first being baseline.
#' @param mu_c,mu_a Mean outcome at each visit (including baseline) for
#'   subjects on control and on active treatment throughout.
#' @param sd Standard deviations at each visit.
#' @param rho Correlation parameter: the correlation between visits at times
#'   \eqn{t_i} and \eqn{t_j} is `rho^(abs(t_i - t_j) / 4)`.
#' @param k0 True maintained effect parameter.
#' @param k1 True decay parameter (per unit of `times`); 1 means the
#'   maintained effect is constant.
#' @param ice_intercept Intercept of the logistic models for discontinuation
#'   (-13 gives about 50% (active) and 60% (control) discontinuation, -15
#'   gives about 15% and 25%).
#' @param ice_coef A list with elements `active` and `reference`, each a
#'   matrix with columns `base` and `prev` and one row for each follow-up
#'   visit except the first: the log odds ratios for discontinuing treatment
#'   before that visit per unit of the baseline outcome and of the outcome at
#'   the previous visit.
#' @param p_post_ice_missing Probability that a subject with an ICE has all
#'   post-ICE outcomes missing (otherwise all are observed).
#' @param p_missing Probability that each follow-up outcome is missing
#'   (completely at random), in addition to the post-ICE missingness.
#' @param seed Optional random seed.
#' @param n_truth Number of active-arm subjects simulated to compute the
#'   true treatment policy effect by Monte Carlo (0 to skip).
#'
#' @details Subjects can discontinue treatment after any follow-up visit
#'   except the last (so the first visit is always on treatment). In the
#'   control arm, outcomes after discontinuation have the same distribution as
#'   before it. In the active arm, outcomes after discontinuation at visit
#'   \eqn{j} follow the causal model: mean \eqn{\mu_{c,u} + k_0 k_1^{t_u -
#'   t_j}(\mu_{a,j} - \mu_{c,j})} at later visits \eqn{u}, with the same
#'   conditional distribution given earlier outcomes as on treatment.
#'
#'   Discontinuation depends on the outcome at the previous visit whether or
#'   not that outcome is observed. With `p_missing > 0` the data are
#'   therefore slightly missing not at random with respect to the analysis
#'   model, which can cause a small bias.
#'
#' @return A list with elements `data` (long format, one row per subject and
#'   follow-up visit, with columns `id`, `group`, `visit`, `baseline`,
#'   `outcome`), `data_ice` (first visit after discontinuation for subjects
#'   who discontinued), `vars` (a [bcm_vars()] object), `complete` (as `data`
#'   but with no missing outcomes), `true_effect` (the true treatment policy
#'   effect at each follow-up visit) and `params`.
#' @examples
#' sim <- simulate_bcm_data(n_per_arm = 50, seed = 1)
#' head(sim$data)
#' head(sim$data_ice)
#' @export
simulate_bcm_data <- function(n_per_arm = 200,
                              times = c(0, 4, 8, 14, 20, 26),
                              mu_c = c(7.92, 7.82, 7.80, 7.80, 7.78, 7.78),
                              mu_a = c(7.92, 7.55, 7.20, 7.10, 7.05, 7.05),
                              sd = sqrt(c(0.48, 0.8, 1.1, 1.4, 1.23, 1.48)),
                              rho = 0.8, k0 = 0, k1 = 1,
                              ice_intercept = -13,
                              ice_coef = list(
                                active = cbind(base = c(0.30, 0.10, 0.05, 0.00),
                                               prev = c(1.14, 1.47, 1.48, 1.40)),
                                reference = cbind(base = c(0.30, 0.10, 0.05, 0.00),
                                                  prev = c(1.14, 1.33, 1.51, 1.46))),
                              p_post_ice_missing = 0.5, p_missing = 0,
                              seed = NULL, n_truth = 1e5) {
  if (!is.null(seed)) set.seed(seed)
  J <- length(times)
  K <- J - 1L
  stopifnot(K >= 1, k1 >= 0, all(diff(times) > 0), length(mu_c) == J, length(mu_a) == J, length(sd) == J,
            nrow(ice_coef$active) == K - 1, nrow(ice_coef$reference) == K - 1)
  Sigma <- outer(seq_len(J), seq_len(J), function(i, j) rho^(abs(times[i] - times[j]) / 4)) *
    outer(sd, sd)
  R <- chol(Sigma)

  sim_arm <- function(n, active) {
    mu <- if (active) mu_a else mu_c
    Y <- matrix(stats::rnorm(n * J), n) %*% R + matrix(mu, n, J, byrow = TRUE)
    coefs <- if (active) ice_coef$active else ice_coef$reference
    # D = last follow-up visit on treatment (1..K)
    D <- rep(K, n)
    if (K > 1) {
      for (j in seq_len(K - 1)) {
        at_risk <- D == K
        lp <- ice_intercept + coefs[j, "base"] * Y[, 1] + coefs[j, "prev"] * Y[, j + 1]
        stop_now <- at_risk & stats::runif(n) < stats::plogis(lp)
        D[stop_now] <- j
      }
    }
    if (active) {
      delta <- mu_a[-1] - mu_c[-1]
      for (i in which(D < K)) {
        post <- (D[i] + 1):K
        # same deviation from the on-treatment mean, shifted mean (causal model)
        Y[i, post + 1] <- Y[i, post + 1] - mu_a[post + 1] + mu_c[post + 1] +
          k0 * k1^(times[post + 1] - times[D[i] + 1]) * delta[D[i]]
      }
    }
    list(Y = Y, D = D)
  }

  ctl <- sim_arm(n_per_arm, FALSE)
  act <- sim_arm(n_per_arm, TRUE)
  Y <- rbind(ctl$Y, act$Y)
  D <- c(ctl$D, act$D)
  n <- 2 * n_per_arm
  group <- rep(c("control", "active"), each = n_per_arm)

  Ymis <- Y[, -1, drop = FALSE]
  for (i in which(D < K)) {
    if (stats::runif(1) < p_post_ice_missing) Ymis[i, (D[i] + 1):K] <- NA
  }
  if (p_missing > 0) Ymis[stats::runif(n * K) < p_missing] <- NA

  to_long <- function(Yf) {
    data.frame(
      id = rep(seq_len(n), each = K),
      group = factor(rep(group, each = K), levels = c("control", "active")),
      visit = rep(times[-1], times = n),
      baseline = rep(Y[, 1], each = K),
      outcome = as.vector(t(Yf))
    )
  }
  ice <- which(D < K)

  true_effect <- NULL
  if (n_truth > 0) {
    big <- sim_arm(n_truth, TRUE)
    pi <- tabulate(big$D, K) / n_truth
    delta <- mu_a[-1] - mu_c[-1]
    true_effect <- vapply(seq_len(K), function(u) {
      j <- seq_len(u - 1)
      sum(pi[u:K]) * delta[u] +
        k0 * sum(pi[j] * delta[j] * k1^(times[u + 1] - times[j + 1]))
    }, numeric(1))
    names(true_effect) <- times[-1]
  }

  list(
    data = to_long(Ymis),
    data_ice = data.frame(id = ice, visit = times[-1][D[ice] + 1]),
    vars = bcm_vars(id = "id", visit = "visit", outcome = "outcome",
                    group = "group", covariates = "baseline"),
    complete = to_long(Y[, -1, drop = FALSE]),
    true_effect = true_effect,
    params = list(times = times, mu_c = mu_c, mu_a = mu_a, Sigma = Sigma, k0 = k0, k1 = k1,
                  D = D)
  )
}
