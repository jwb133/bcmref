#' Bias-aware confidence intervals for the imputation estimator
#'
#' Confidence intervals for the treatment policy effects estimated by
#' [bcm_impute()] that remain valid, for a fixed true value of `k0` (and
#' `k1`), whenever that value lies in a stated range, however far it is from
#' the centre of its prior.
#'
#' @param object A `bcm_impute` object with standard errors (any `se` other
#'   than `"none"`).
#' @param k0_range,k1_range Ranges `c(lower, upper)` in which the true `k0` and
#'   `k1` are assumed to lie. Give a range for each parameter that has a prior
#'   (i.e. is not fixed); a parameter without a range is treated as if its
#'   prior introduced no bias. The ranges must lie inside the support of the
#'   prior, and away from any bound where the log prior density is infinite
#'   (e.g. 0 or 1 for most beta priors).
#' @param conf_level Confidence level. Defaults to the level used in
#'   `object`.
#'
#' @details
#' The MAP estimate maximises the log-likelihood plus the log prior, so for a
#' fixed true value of `k0` the prior acts as a penalty that biases the
#' estimate of `k0`, and hence the effect estimates, towards the prior.
#' The bias is negligible when the post-ICE data carry much more information
#' about `k0` than the prior does, but not when post-ICE data are sparse; the
#' usual intervals then under-cover if the prior is centred away from the
#' true `k0`.
#'
#' A first-order expansion of the estimating equations (see the sandwich
#' variance in [bcm_impute()]) gives the bias of the estimate at visit
#' \eqn{u} as
#' \deqn{b_u(k_0) = -d_u^\top H^{-1} e_{k_0}\, \partial_{k_0} \log p(k_0),}
#' where \eqn{H} is the Hessian of the MAP objective, \eqn{d_u} the
#' derivative of the estimate with respect to the model parameters,
#' \eqn{e_{k_0}} picks out `k0`, and \eqn{p} is the prior density of `k0`
#' evaluated at its true value (and similarly for `k1`; the contributions add).
#' For a \eqn{N(m, s^2)} prior and a single parameter this is
#' \eqn{(1 - w)(m - k_0)} times the derivative of the effect with respect to
#' `k0`, where \eqn{w = I / (I + 1/s^2)} is the weight the data receive.
#' The weakly informative priors on the other parameters are ignored.
#'
#' As the true `k0` (and `k1`) ranges over the stated ranges, the bias ranges
#' over an interval \eqn{[b_L, b_U]}. With \eqn{c = (b_L + b_U)/2} and
#' \eqn{h = (b_U - b_L)/2}, the interval
#' \deqn{\hat\tau - c \pm \mathrm{cv}_\alpha(h / \mathrm{se})\, \mathrm{se}}
#' has asymptotic coverage at least \eqn{1 - \alpha} for every value in the
#' ranges, where \eqn{\mathrm{cv}_\alpha(t)} is the \eqn{1 - \alpha}
#' quantile of \eqn{|N(t, 1)|} (Armstrong and Kolesár, 2021). The standard
#' error is the one in `object` (sandwich, jackknife or bootstrap). The
#' point estimate is not changed; the interval is shifted by \eqn{c}, which
#' is non-zero when the ranges are not symmetric about the prior centre.
#'
#' With a flat prior the bias is close to zero and the interval reduces to the
#' usual one. With a prior that dominates the data and a wide range, the
#' interval approaches the bounds obtained by letting `k0` vary freely over
#' the range. The ranges are an assumption of the analysis and should be
#' pre-specified alongside the prior.
#'
#' @return A data frame with one row per visit: `visit`, `estimate`, `se`,
#'   `bias_lower` and `bias_upper` (the range of the bias), `lower` and
#'   `upper` (the bias-aware interval), and the usual Wald limits
#'   `lower_wald`, `upper_wald` for comparison.
#' @references
#' Armstrong TB, Kolesár M (2021). Sensitivity analysis using approximate
#' moment condition models. *Quantitative Economics* 12(1):77-108.
#' @seealso [bcm_impute()]
#' @examples
#' \donttest{
#' sim <- simulate_bcm_data(n_per_arm = 100, k0 = 0.5, p_post_ice_missing = 0.9,
#'                          seed = 1, n_truth = 0)
#' fit <- bcm_impute(sim$data, sim$vars, sim$data_ice,
#'                   k0_prior = prior_normal(0, 0.25), se = "sandwich")
#' bcm_bias_aware(fit, k0_range = c(0, 1))
#' }
#' @export
bcm_bias_aware <- function(object, k0_range = NULL, k1_range = NULL,
                           conf_level = object$conf_level) {
  if (!inherits(object, "bcm_impute")) {
    stop("`object` must be a bcm_impute object.", call. = FALSE)
  }
  if (object$se == "none") {
    stop("`object` has no standard errors; refit with se other than \"none\".",
         call. = FALSE)
  }
  if (is.null(object$map_par)) {
    stop("`object` was created by an older version of bcmref; refit it.", call. = FALSE)
  }
  stopifnot(is.numeric(conf_level), length(conf_level) == 1,
            conf_level > 0, conf_level < 1)
  ranges <- list(k0 = k0_range, k1 = k1_range)
  priors_k <- list(k0 = object$k0_prior, k1 = object$k1_prior)
  for (nm in names(ranges)) {
    r <- ranges[[nm]]
    if (is.null(r)) next
    if (!is.numeric(r) || length(r) != 2 || any(!is.finite(r)) || r[1] > r[2]) {
      stop("`", nm, "_range` must be c(lower, upper) with lower <= upper.", call. = FALSE)
    }
    p <- priors_k[[nm]]
    if (p$type == "fixed") {
      stop(nm, " is fixed, so `", nm, "_range` is not needed.", call. = FALSE)
    }
    if (r[1] < p$lower || r[2] > p$upper) {
      stop("`", nm, "_range` must lie within the support of the prior for ", nm,
           " [", p$lower, ", ", p$upper, "].", call. = FALSE)
    }
  }
  if (is.null(k0_range) && is.null(k1_range)) {
    stop("Give `k0_range` and/or `k1_range`.", call. = FALSE)
  }

  parts <- sandwich_parts(object$data, object$map_par, object$priors,
                          object$k0_prior, object$k1_prior, object$times)
  K <- object$data$K
  b_lo <- b_hi <- numeric(K)
  for (nm in names(ranges)) {
    r <- ranges[[nm]]
    if (is.null(r)) next
    i_k <- parts[[paste0("i_", nm)]]
    a <- -as.vector(parts$Dmat %*% parts$Hinv[, i_k])
    grid <- seq(r[1], r[2], length.out = 2001)
    g <- k_log_prior_grad(grid, priors_k[[nm]])
    if (any(!is.finite(g))) {
      stop("The log prior density of ", nm, " has an infinite derivative within `",
           nm, "_range`; use a range away from the bounds of the prior.", call. = FALSE)
    }
    b <- outer(a, g)
    b_lo <- b_lo + apply(b, 1, min)
    b_hi <- b_hi + apply(b, 1, max)
  }

  est <- object$estimates$estimate
  se <- object$estimates$se
  alpha <- 1 - conf_level
  centre <- (b_lo + b_hi) / 2
  half <- (b_hi - b_lo) / 2
  cv <- vapply(half / se, bias_aware_cv, numeric(1), alpha = alpha)
  z <- stats::qnorm(1 - alpha / 2)
  data.frame(visit = object$estimates$visit, estimate = est, se = se,
             bias_lower = b_lo, bias_upper = b_hi,
             lower = est - centre - cv * se, upper = est - centre + cv * se,
             lower_wald = est - z * se, upper_wald = est + z * se)
}

# 1 - alpha quantile of |N(t, 1)|
bias_aware_cv <- function(t, alpha) {
  z <- stats::qnorm(1 - alpha / 2)
  if (t < 1e-8) return(z)
  stats::uniroot(function(c) stats::pnorm(c - t) - stats::pnorm(-c - t) - (1 - alpha),
                 c(z, t + z), tol = 1e-10)$root
}

# derivative of the log prior density of k0 or k1
k_log_prior_grad <- function(x, p) {
  switch(p$type,
    normal = (p$hyper[1] - x) / p$hyper[2]^2,
    beta = (if (p$hyper[1] == 1) 0 else (p$hyper[1] - 1) / x) -
      (if (p$hyper[2] == 1) 0 else (p$hyper[2] - 1) / (1 - x)),
    uniform = rep(0, length(x)),
    triangular = {
      a <- p$lower; b <- p$upper; c <- p$hyper[1]
      ifelse(x < c, 1 / (x - a), ifelse(x > c, -1 / (b - x), 0))
    })
}
