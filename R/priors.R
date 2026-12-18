#' Prior distributions for the maintained treatment effect parameter k0
#'
#' Under the causal model of White et al. (2020), the treatment effect at
#' visits after an intercurrent event (ICE) at visit \eqn{j} equals `k0`
#' times the treatment effect at visit \eqn{j}. `k0 = 0` corresponds to jump
#' to reference (J2R) and `k0 = 1` to copy increments in reference (CIR).
#' These functions specify the prior for `k0`.
#'
#' @param mean,sd Mean and standard deviation of a normal prior.
#' @param lower,upper Bounds of the support. For `k0_normal()` these give a
#'   truncated normal prior.
#' @param shape1,shape2 Shape parameters of a beta prior on (0, 1).
#' @param mode Mode of a triangular prior.
#' @param value Known value of k0 (a point-mass prior).
#'
#' @details
#' When no post-ICE outcomes are observed in the active arm, the data contain
#' no information about `k0`, and its posterior equals its prior: the prior
#' then fully determines how much uncertainty about the reference-based
#' assumption is reflected in the inference. When post-ICE data are
#' observed, they update the prior.
#'
#' @return An object of class `k0_prior`.
#' @references
#' White IR, Royes J, Best N (2020). A causal modelling framework for
#' reference-based imputation and tipping point analysis in clinical trials
#' with quantitative outcome. *Journal of Biopharmaceutical Statistics*
#' 30(2):334-350.
#' @examples
#' k0_normal(0, 0.5)              # centred on J2R
#' k0_normal(0.5, 0.25, lower = 0) # truncated normal
#' k0_beta(10, 10)
#' k0_triangular(0, 0.25, 1)
#' k0_fixed(1)                    # CIR
#' @name k0_prior
NULL

#' @rdname k0_prior
#' @export
k0_normal <- function(mean = 0, sd = 1, lower = -Inf, upper = Inf) {
  stopifnot(is.numeric(mean), length(mean) == 1, is.finite(mean),
            is.numeric(sd), length(sd) == 1, is.finite(sd), sd > 0,
            lower < upper)
  new_k0_prior("normal", lower, upper, c(mean, sd))
}

#' @rdname k0_prior
#' @export
k0_beta <- function(shape1, shape2) {
  stopifnot(is.numeric(shape1), shape1 > 0, is.numeric(shape2), shape2 > 0)
  new_k0_prior("beta", 0, 1, c(shape1, shape2))
}

#' @rdname k0_prior
#' @export
k0_uniform <- function(lower = 0, upper = 1) {
  stopifnot(is.finite(lower), is.finite(upper), lower < upper)
  new_k0_prior("uniform", lower, upper, c(0, 0))
}

#' @rdname k0_prior
#' @export
k0_triangular <- function(lower = 0, mode = 0.5, upper = 1) {
  stopifnot(is.finite(lower), is.finite(upper), lower < upper,
            mode >= lower, mode <= upper)
  if (mode == lower || mode == upper) {
    # keep the density finite and the Stan code simple
    eps <- 1e-8 * (upper - lower)
    mode <- min(max(mode, lower + eps), upper - eps)
  }
  new_k0_prior("triangular", lower, upper, c(mode, 0))
}

#' @rdname k0_prior
#' @export
k0_fixed <- function(value) {
  stopifnot(is.numeric(value), length(value) == 1, is.finite(value))
  new_k0_prior("fixed", value, value, c(value, 0))
}

new_k0_prior <- function(type, lower, upper, hyper) {
  structure(list(type = type, lower = lower, upper = upper, hyper = hyper),
            class = "k0_prior")
}

#' @export
format.k0_prior <- function(x, ...) {
  h <- signif(x$hyper, 4)
  switch(x$type,
    normal = {
      s <- sprintf("Normal(mean = %s, sd = %s)", h[1], h[2])
      if (is.finite(x$lower) || is.finite(x$upper)) {
        s <- sprintf("%s truncated to (%s, %s)", s, signif(x$lower, 4), signif(x$upper, 4))
      }
      s
    },
    beta = sprintf("Beta(%s, %s)", h[1], h[2]),
    uniform = sprintf("Uniform(%s, %s)", signif(x$lower, 4), signif(x$upper, 4)),
    triangular = sprintf("Triangular(lower = %s, mode = %s, upper = %s)",
                         signif(x$lower, 4), h[1], signif(x$upper, 4)),
    fixed = sprintf("Fixed at k0 = %s", h[1])
  )
}

#' @export
print.k0_prior <- function(x, ...) {
  cat("k0 prior:", format(x), "\n")
  invisible(x)
}

k0_stan_data <- function(p) {
  if (!inherits(p, "k0_prior")) {
    stop("`k0_prior` must be created by k0_normal(), k0_beta(), k0_uniform(), ",
         "k0_triangular() or k0_fixed().", call. = FALSE)
  }
  fixed <- p$type == "fixed"
  list(
    k0_fixed = as.integer(fixed),
    k0_value = if (fixed) p$hyper[1] else 0,
    k0_prior_type = switch(p$type, normal = 1L, beta = 2L, uniform = 3L,
                           triangular = 4L, fixed = 1L),
    k0_lower = if (fixed) -Inf else p$lower,
    k0_upper = if (fixed) Inf else p$upper,
    k0_hyper = as.array(if (fixed) c(0, 1) else p$hyper)
  )
}

# Random draws from a k0 prior
rk0 <- function(n, p) {
  switch(p$type,
    normal = {
      lo <- stats::pnorm(p$lower, p$hyper[1], p$hyper[2])
      hi <- stats::pnorm(p$upper, p$hyper[1], p$hyper[2])
      stats::qnorm(stats::runif(n, lo, hi), p$hyper[1], p$hyper[2])
    },
    beta = stats::rbeta(n, p$hyper[1], p$hyper[2]),
    uniform = stats::runif(n, p$lower, p$upper),
    triangular = {
      a <- p$lower; b <- p$upper; c <- p$hyper[1]
      u <- stats::runif(n)
      fc <- (c - a) / (b - a)
      ifelse(u < fc, a + sqrt(u * (b - a) * (c - a)),
             b - sqrt((1 - u) * (b - a) * (b - c)))
    },
    fixed = rep(p$hyper[1], n)
  )
}

#' Priors for the other parameters of the causal model
#'
#' All priors except that for `k0` (see [k0_prior]) are specified on a
#' standardised outcome scale: the outcome is centred and scaled by the mean
#' and standard deviation of all observed outcomes (a common scale for all
#' visits), and covariates are centred and scaled. The defaults are weakly
#' informative on this scale.
#'
#' @param mu_sd Standard deviation of the normal priors on the visit means in
#'   each arm.
#' @param alpha_sd Standard deviation of the normal priors on the covariate
#'   effects.
#' @param tau_scale Scale of the half-Cauchy priors on the visit-specific
#'   residual standard deviations.
#' @param lkj_shape Shape of the LKJ prior on the residual correlation matrix.
#' @param ice Concentration parameters of the Dirichlet prior on the
#'   probabilities that the last visit on treatment in the active arm is
#'   visit 0 (ICE before the first post-baseline visit), 1, ..., K (no ICE).
#'   The default `NULL` uses 1 for visits 1 to K, and for visit 0 uses 1 if
#'   any active-arm subject had an ICE before the first visit and 0
#'   otherwise. Only used by [bcm()].
#'
#' @return A list of class `bcm_priors`.
#' @export
bcm_priors <- function(mu_sd = 10, alpha_sd = 10, tau_scale = 2.5,
                       lkj_shape = 1, ice = NULL) {
  stopifnot(mu_sd > 0, alpha_sd > 0, tau_scale > 0, lkj_shape > 0)
  if (!is.null(ice)) stopifnot(is.numeric(ice), all(ice >= 0))
  structure(list(mu_sd = mu_sd, alpha_sd = alpha_sd, tau_scale = tau_scale,
                 lkj_shape = lkj_shape, ice = ice),
            class = "bcm_priors")
}
