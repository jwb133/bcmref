#' Prior distributions for the maintained effect parameters k0 and k1
#'
#' Under the causal model of White et al. (2020), the treatment effect at a
#' visit at time \eqn{t_u} after an intercurrent event (ICE) whose last
#' on-treatment visit was at time \eqn{t_j} equals
#' \eqn{k_0 k_1^{t_u - t_j}} times the treatment effect at the last
#' on-treatment visit. `k0` is the proportion of the effect maintained
#' immediately after the ICE, and `k1` is the rate at which it decays per
#' unit of time. With `k1 = 1` the maintained effect is constant: `k0 = 0`
#' gives jump to reference (J2R) and `k0 = 1` gives copy increments in
#' reference (CIR). With `k0 = 1` and `k1 < 1` the effect decays gradually
#' from its value at the ICE. These functions specify priors for `k0` and
#' `k1`.
#'
#' @param mean,sd Mean and standard deviation of a normal prior.
#' @param lower,upper Bounds of the support. For `prior_normal()` these give
#'   a truncated normal prior.
#' @param shape1,shape2 Shape parameters of a beta prior on (0, 1).
#' @param mode Mode of a triangular prior.
#' @param value Known value of the parameter (a point-mass prior).
#'
#' @details
#' `k1` must be non-negative, so priors for `k1` must have `lower >= 0` (for
#' example `prior_beta()`, `prior_uniform(0, 1)` or
#' `prior_normal(..., lower = 0)`). Because `k1` is a decay rate per unit of
#' time, its prior depends on the units of the visit times: for example
#' `k1 = 0.9` per week is `0.9^4 = 0.66` per 4 weeks.
#'
#' When no post-ICE outcomes are observed in the active arm, the data contain
#' no information about `k0` or `k1`, and their posteriors equal their
#' priors. When post-ICE data are observed, they update the priors. `k0` and
#' `k1` can only be separated by the data if post-ICE outcomes are observed
#' at several different times after the ICE, and even then they may be
#' strongly correlated a posteriori, so an informative prior for at least one
#' of them will usually be needed.
#'
#' @return An object of class `bcm_param_prior`.
#' @references
#' White IR, Royes J, Best N (2020). A causal modelling framework for
#' reference-based imputation and tipping point analysis in clinical trials
#' with quantitative outcome. *Journal of Biopharmaceutical Statistics*
#' 30(2):334-350.
#' @examples
#' prior_normal(0, 0.5)              # k0 centred on J2R
#' prior_normal(0.5, 0.25, lower = 0) # truncated normal
#' prior_beta(10, 10)
#' prior_triangular(0, 0.25, 1)
#' prior_fixed(1)                    # e.g. k0 = 1 (CIR, if k1 = 1)
#' @name param_prior
NULL

#' @rdname param_prior
#' @export
prior_normal <- function(mean = 0, sd = 1, lower = -Inf, upper = Inf) {
  stopifnot(is.numeric(mean), length(mean) == 1, is.finite(mean),
            is.numeric(sd), length(sd) == 1, is.finite(sd), sd > 0,
            lower < upper)
  new_param_prior("normal", lower, upper, c(mean, sd))
}

#' @rdname param_prior
#' @export
prior_beta <- function(shape1, shape2) {
  stopifnot(is.numeric(shape1), shape1 > 0, is.numeric(shape2), shape2 > 0)
  new_param_prior("beta", 0, 1, c(shape1, shape2))
}

#' @rdname param_prior
#' @export
prior_uniform <- function(lower = 0, upper = 1) {
  stopifnot(is.finite(lower), is.finite(upper), lower < upper)
  new_param_prior("uniform", lower, upper, c(0, 0))
}

#' @rdname param_prior
#' @export
prior_triangular <- function(lower = 0, mode = 0.5, upper = 1) {
  stopifnot(is.finite(lower), is.finite(upper), lower < upper,
            mode >= lower, mode <= upper)
  if (mode == lower || mode == upper) {
    # keep the density finite and the Stan code simple
    eps <- 1e-8 * (upper - lower)
    mode <- min(max(mode, lower + eps), upper - eps)
  }
  new_param_prior("triangular", lower, upper, c(mode, 0))
}

#' @rdname param_prior
#' @export
prior_fixed <- function(value) {
  stopifnot(is.numeric(value), length(value) == 1, is.finite(value))
  new_param_prior("fixed", value, value, c(value, 0))
}

new_param_prior <- function(type, lower, upper, hyper) {
  structure(list(type = type, lower = lower, upper = upper, hyper = hyper),
            class = "bcm_param_prior")
}

#' @export
format.bcm_param_prior <- function(x, ...) {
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
    fixed = sprintf("Fixed at %s", h[1])
  )
}

#' @export
print.bcm_param_prior <- function(x, ...) {
  cat("Prior:", format(x), "\n")
  invisible(x)
}

# Check a k0 or k1 prior supplied by the user
check_param_prior <- function(p, name = c("k0", "k1")) {
  name <- match.arg(name)
  if (!inherits(p, "bcm_param_prior")) {
    stop("`", name, "_prior` must be created by prior_normal(), prior_beta(), ",
         "prior_uniform(), prior_triangular() or prior_fixed().", call. = FALSE)
  }
  if (name == "k1" && p$lower < 0) {
    stop("k1 must be non-negative: use a prior with lower >= 0, e.g. prior_beta(), ",
         "prior_uniform(0, 1) or prior_normal(..., lower = 0).", call. = FALSE)
  }
  invisible(p)
}

# Check the k0 and k1 priors together with the data
check_k_priors <- function(k0_prior, k1_prior, dat) {
  check_param_prior(k0_prior, "k0")
  check_param_prior(k1_prior, "k1")
  times <- dat_times(dat, k1_prior)
  if (k0_prior$type != "fixed" && k1_prior$type != "fixed") {
    # times since the last on-treatment visit of observed active-arm post-ICE outcomes
    obs <- !is.na(dat$Y)
    act <- which(dat$trt == 1 & dat$D > 0 & dat$D < dat$K)
    gaps <- unlist(lapply(act, function(i) {
      v <- which(obs[i, ] & seq_len(dat$K) > dat$D[i])
      times[v] - times[dat$D[i]]
    }))
    if (length(gaps) > 0 && length(unique(signif(gaps, 10))) < 2) {
      warning("Both k0 and k1 are estimated, but post-ICE outcomes are observed at only one ",
              "time after the ICE, so the data cannot distinguish them: their estimates ",
              "depend on the priors.", call. = FALSE)
    }
  }
  invisible(TRUE)
}

print_k_priors <- function(k0_prior, k1_prior) {
  cat("k0 prior:", format(k0_prior), "\n")
  if (!(k1_prior$type == "fixed" && k1_prior$hyper[1] == 1)) {
    cat("k1 prior:", format(k1_prior), "\n")
  }
}

# Stan data for the prior of k0 or k1
param_stan_data <- function(p, name) {
  fixed <- p$type == "fixed"
  out <- list(
    as.integer(fixed),
    if (fixed) p$hyper[1] else if (name == "k1") 1 else 0,
    switch(p$type, normal = 1L, beta = 2L, uniform = 3L, triangular = 4L, fixed = 1L),
    if (fixed) (if (name == "k1") 0 else -Inf) else p$lower,
    if (fixed) Inf else p$upper,
    as.array(if (fixed) c(0, 1) else p$hyper)
  )
  names(out) <- paste0(name, c("_fixed", "_value", "_prior_type", "_lower",
                               "_upper", "_hyper"))
  out
}

# Random draws from a k0 or k1 prior
rprior <- function(n, p) {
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
#' All priors except those for `k0` and `k1` (see [param_prior]) are
#' specified on a standardised outcome scale: the outcome is centred and
#' scaled by the mean and standard deviation of all observed outcomes (a
#' common scale for all visits), and covariates are centred and scaled. The
#' defaults are weakly informative on this scale.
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
