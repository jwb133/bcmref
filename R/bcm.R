#' Fit the reference-based Bayesian causal model
#'
#' Fits the Bayesian causal model (BCM) of Nansereko et al. by Markov chain
#' Monte Carlo with Stan and estimates the treatment policy effect at each
#' visit.
#'
#' @inheritParams bcm_data
#' @param k0_prior Prior for the maintained treatment effect parameter `k0`
#'   (the proportion of the effect maintained immediately after the ICE); see
#'   [param_prior]. There is no default, because this prior encodes the key
#'   (untestable) assumption about outcomes after the ICE. Use
#'   [prior_fixed()] to fix `k0` at a known value.
#' @param k1_prior Prior for the decay parameter `k1`: the maintained effect
#'   is multiplied by `k1` per unit of time after the ICE. The default,
#'   `prior_fixed(1)`, gives a constant maintained effect. Any other choice
#'   requires visit times (see `times`), and a prior for a non-fixed `k1`
#'   must be on non-negative values.
#' @param priors Priors for the remaining parameters; see [bcm_priors()].
#' @param chains,iter,warmup,thin,cores,seed,refresh Passed to
#'   [rstan::sampling()].
#' @param log_lik Logical; store the pointwise (per subject) log-likelihood of
#'   the observed outcomes, e.g. for use with the \pkg{loo} package.
#' @param ... Further arguments passed to [rstan::sampling()], e.g.
#'   `control = list(adapt_delta = 0.95)`.
#'
#' @details
#' **Model.** Hypothetical on-treatment outcomes in each arm follow a
#' multivariate normal model with arm- and visit-specific means,
#' visit-specific covariate effects common to both arms, and an unstructured
#' covariance matrix \eqn{\Sigma} common to both arms. For an active-arm
#' subject whose last visit on treatment is \eqn{D = j}, the mean outcome at
#' a later visit \eqn{u > j} is
#' \eqn{\mu_{c,u} + k_0 k_1^{t_u - t_j}(\mu_{a,j} - \mu_{c,j})} (plus
#' covariate effects), where \eqn{t} are the visit times, with the same
#' covariance \eqn{\Sigma}. With \eqn{k_1 = 1} this is the single-parameter
#' causal model of White et al. (2020) with a constant maintained effect; with
#' \eqn{k_0 = 1} it is their model with a maintained effect that decays over
#' time. In both cases \eqn{\Sigma(s)} is assumed not to depend on \eqn{s}.
#' Outcomes after an ICE in the reference arm are assumed to follow the same
#' distribution as before it.
#'
#' **Observed post-ICE data** in the active arm contribute to the likelihood
#' and so inform `k0` and `k1` (Nansereko et al., 2026b). Without them, their
#' posteriors are their priors. `k0` and `k1` can only be distinguished if
#' post-ICE outcomes are observed at more than one time after the ICE; a
#' warning is given if both are estimated and this is not the case.
#'
#' **Missing data.** Outcomes missing at any visit are assumed missing at
#' random given the observed outcomes, covariates, group and ICE time, and
#' are integrated out of the likelihood.
#'
#' **Estimand.** The treatment policy effect at visit \eqn{u} is
#' \deqn{\sum_{j \ge u} \pi_j (\mu_{a,u} - \mu_{c,u}) +
#'   \sum_{j < u} \pi_j k_0 k_1^{t_u - t_j} (\mu_{a,j} - \mu_{c,j}),}
#' where \eqn{\pi_j} is the probability that the last on-treatment visit in
#' the active arm is \eqn{j}, which has a Dirichlet posterior. At the final
#' visit this is equation (7) of Nansereko et al. (2026a). Because covariates
#' are centred, the means are at the average covariate values, and the
#' effect is a marginal (population-average) mean difference.
#'
#' @return An object of class `bcm_fit` with elements
#'   \describe{
#'   \item{`stanfit`}{The [rstan::stanfit-class] object (parameters on the
#'     standardised scale).}
#'   \item{`draws`}{A [posterior::draws_array] with the key quantities on the
#'     original outcome scale: `tp_effect` and `hyp_effect` (treatment policy
#'     and hypothetical effects at each visit), `k0`, `k1`, `pi_ice`, `mu_c`, `mu_a`,
#'     `alpha` and `Sigma`.}
#'   \item{`data`}{The [bcm_data()] object.}
#'   \item{`k0_prior`, `k1_prior`, `priors`}{The priors used.}
#'   }
#' @references
#' Nansereko B, Wolbers M, Carpenter J, Bartlett JW (2026a). Bayesian
#' analysis of the causal reference-based model for missing data in clinical
#' trials. *Journal of Biopharmaceutical Statistics*.
#' \doi{10.1080/10543406.2026.2654639}
#'
#' Nansereko B, Wolbers M, Carpenter JR, Bartlett JW (2026b). Bayesian
#' analysis of the causal reference-based model for missing data in clinical
#' trials accommodating partially observed post-intercurrent event data.
#' arXiv:2603.27010.
#' @seealso [bcm_impute()] for the imputation-based estimators,
#'   [bcm_prior_sensitivity()] to vary the `k0` and `k1` priors without
#'   refitting.
#' @examples
#' \donttest{
#' sim <- simulate_bcm_data(n_per_arm = 100, seed = 1)
#' fit <- bcm(sim$data, vars = sim$vars, data_ice = sim$data_ice,
#'            k0_prior = prior_normal(0, 0.5), chains = 2, iter = 1000, seed = 1)
#' fit
#' summary(fit)
#'
#' # maintained effect decaying over time (times in weeks)
#' fit2 <- bcm(sim$data, vars = sim$vars, data_ice = sim$data_ice,
#'             k0_prior = prior_fixed(1), k1_prior = prior_beta(9, 1),
#'             chains = 2, iter = 1000, seed = 1)
#' }
#' @export
bcm <- function(data, vars, data_ice = NULL, k0_prior,
                k1_prior = prior_fixed(1), reference = NULL, times = NULL,
                priors = bcm_priors(), chains = 4, iter = 2000,
                warmup = floor(iter / 2), thin = 1,
                cores = getOption("mc.cores", 1L),
                seed = sample.int(.Machine$integer.max, 1),
                log_lik = FALSE, refresh = 0, ...) {
  if (missing(k0_prior)) {
    stop("Please specify `k0_prior`, e.g. prior_normal(0, 0.5) or prior_fixed(0) (J2R).", call. = FALSE)
  }
  dat <- bcm_data(data, vars, data_ice, reference, times)
  check_k_priors(k0_prior, k1_prior, dat)
  sdata <- make_stan_data(dat, priors = priors, k0_prior = k0_prior,
                          k1_prior = k1_prior, compute_log_lik = log_lik)
  pars <- c("mu_c", "mu_a", "alpha", "tau", "k0", "k1", "Sigma",
            "hyp_effect", "tp_effect", "pi_ice", if (log_lik) "log_lik")
  fit <- rstan::sampling(stanmodels$bcm, data = sdata, pars = pars,
                         chains = chains, iter = iter, warmup = warmup,
                         thin = thin, cores = cores, seed = seed,
                         refresh = refresh, ...)
  if (fit@mode != 0) stop("Sampling failed.", call. = FALSE)
  structure(list(
    stanfit = fit,
    draws = bcm_transform_draws(fit, dat, sdata, log_lik),
    data = dat, times = sdata$times, k0_prior = k0_prior, k1_prior = k1_prior,
    priors = priors,
    call = match.call()
  ), class = "bcm_fit")
}

# Back-transform draws to the original outcome scale
bcm_transform_draws <- function(fit, dat, sdata, log_lik = FALSE) {
  arr <- as.array(fit)
  vn <- dimnames(arr)$parameters
  K <- dat$K; P <- ncol(dat$X)
  s <- dat$y_scale; m <- dat$y_center
  get <- function(prefix) {
    idx <- grep(paste0("^", prefix, "(\\[|$)"), vn)
    arr[, , idx, drop = FALSE]
  }
  out <- list(
    tp_effect = get("tp_effect") * s,
    hyp_effect = get("hyp_effect") * s,
    k0 = get("k0"),
    k1 = get("k1"),
    pi_ice = get("pi_ice"),
    mu_c = get("mu_c") * s + m,
    mu_a = get("mu_a") * s + m,
    Sigma = get("Sigma") * s^2
  )
  if (P > 0) {
    a <- get("alpha")  # names alpha[p,k], column-major: p fastest
    pk <- expand.grid(p = seq_len(P), k = seq_len(K))
    a <- sweep(a, 3, s / dat$x_scale[pk$p], "*")
    out$alpha <- a
  }
  if (log_lik) {
    ll <- get("log_lik")
    # reorder subjects from Stan (pattern-sorted) order to data order;
    # standardising the outcome changes each log density by -nobs * log(s)
    ord <- attr(sdata, "order")
    nobs <- rowSums(!is.na(dat$Y))[ord]
    ll <- sweep(ll, 3, nobs * log(s), "-")
    ll[, , ord] <- ll
    dimnames(ll)[[3]] <- paste0("log_lik[", seq_len(dat$n), "]")
    out$log_lik <- ll
  }
  res <- do.call(abind3, out)
  posterior::as_draws_array(res)
}

abind3 <- function(...) {
  xs <- list(...)
  d <- dim(xs[[1]])
  nm <- unlist(lapply(xs, function(x) dimnames(x)[[3]]))
  out <- array(NA_real_, c(d[1], d[2], length(nm)),
               dimnames = list(iteration = NULL, chain = NULL, variable = nm))
  j <- 0
  for (x in xs) {
    k <- dim(x)[3]
    out[, , j + seq_len(k)] <- x
    j <- j + k
  }
  out
}

# Treatment policy effects (S x K) from draws of hypothetical effects (S x K),
# ICE timing probabilities (S x (K+1), first column D = 0), k0 and k1 (length
# S or 1) and visit times (K)
tp_effect_from <- function(h, pi, k0, k1 = 1, times = seq_len(ncol(h))) {
  K <- ncol(h)
  out <- matrix(NA_real_, nrow(h), K)
  for (u in seq_len(K)) {
    stay <- rowSums(pi[, (u + 1):(K + 1), drop = FALSE])
    carried <- 0
    for (j in seq_len(u - 1)) {
      carried <- carried + pi[, j + 1] * h[, j] * k1^(times[u] - times[j])
    }
    out[, u] <- stay * h[, u] + k0 * carried
  }
  out
}

#' Posterior summaries of a Bayesian causal model fit
#'
#' @param object,x A `bcm_fit` object.
#' @param prob Probability mass of the central credible intervals.
#' @param ... Not used.
#' @return `summary()` returns a list of class `summary.bcm_fit` with data
#'   frames `tp_effect` (treatment policy effect by visit), `hyp_effect`
#'   (hypothetical on-treatment effect), `k0`, `k1` and `pi_ice`, each giving the
#'   posterior mean, SD, credible interval, R-hat and effective sample sizes,
#'   plus sampler diagnostics.
#' @export
summary.bcm_fit <- function(object, prob = 0.95, ...) {
  dr <- object$draws
  a <- (1 - prob) / 2
  summ <- function(prefix, labels) {
    vars <- grep(paste0("^", prefix, "(\\[|$)"), posterior::variables(dr), value = TRUE)
    s <- posterior::summarise_draws(
      posterior::subset_draws(dr, variable = vars),
      mean = mean, sd = stats::sd,
      ~ stats::quantile(.x, c(a, 1 - a), names = FALSE),
      posterior::default_convergence_measures()
    )
    s <- as.data.frame(s)
    names(s)[4:5] <- c("lower", "upper")
    s <- s[, c("variable", "mean", "sd", "lower", "upper", "rhat", "ess_bulk", "ess_tail")]
    if (!is.null(labels)) s$variable <- labels
    s
  }
  K <- object$data$K
  v <- object$data$visits
  sp <- rstan::get_sampler_params(object$stanfit, inc_warmup = FALSE)
  structure(list(
    tp_effect = summ("tp_effect", v),
    hyp_effect = summ("hyp_effect", v),
    k0 = summ("k0", "k0"),
    k1 = summ("k1", "k1"),
    pi_ice = summ("pi_ice", paste0("D = ", c("0 (before first visit)", v[-K], paste(v[K], "(no ICE)")))),
    prob = prob,
    k0_prior = object$k0_prior,
    k1_prior = object$k1_prior,
    groups = object$data$groups,
    ice = ice_table(object$data),
    divergences = sum(vapply(sp, function(z) sum(z[, "divergent__"]), numeric(1))),
    max_treedepth = sum(vapply(sp, function(z) sum(z[, "treedepth__"] >= object$stanfit@stan_args[[1]]$control$max_treedepth %||% 10), numeric(1)))
  ), class = "summary.bcm_fit")
}

`%||%` <- function(a, b) if (is.null(a)) b else a

#' @export
print.summary.bcm_fit <- function(x, digits = 3, ...) {
  cat("Bayesian causal model (reference-based)\n")
  cat("Contrast:", x$groups[["active"]], "-", x$groups[["reference"]], "\n")
  print_k_priors(x$k0_prior, x$k1_prior)
  cat("\nData:\n")
  print(x$ice, row.names = FALSE)
  pr <- function(d, title) {
    cat("\n", title, " (posterior mean, SD and ", 100 * x$prob, "% credible interval):\n", sep = "")
    d[-1] <- lapply(d[-1], function(z) signif(z, digits))
    print(d, row.names = FALSE)
  }
  pr(x$tp_effect, "Treatment policy effect")
  pr(x$hyp_effect, "Hypothetical (on-treatment) effect")
  if (x$k0_prior$type != "fixed") pr(x$k0, "Maintained effect parameter k0")
  if (x$k1_prior$type != "fixed") pr(x$k1, "Decay parameter k1")
  pr(x$pi_ice, "Last visit on treatment, active arm")
  if (x$divergences > 0) {
    cat("\nWarning:", x$divergences, "divergent transitions after warmup.\n")
  }
  invisible(x)
}

#' @rdname summary.bcm_fit
#' @export
print.bcm_fit <- function(x, prob = 0.95, ...) {
  s <- summary(x, prob = prob)
  cat("Bayesian causal model (reference-based)\n")
  cat("Contrast:", s$groups[["active"]], "-", s$groups[["reference"]], "\n")
  print_k_priors(x$k0_prior, x$k1_prior)
  last <- s$tp_effect[nrow(s$tp_effect), ]
  cat(sprintf("\nTreatment policy effect at visit %s: %.4g (SD %.4g, %g%% CrI %.4g to %.4g)\n",
              last$variable, last$mean, last$sd, 100 * prob, last$lower, last$upper))
  if (x$k0_prior$type != "fixed") {
    cat(sprintf("Posterior mean of k0: %.3g (SD %.3g)\n", s$k0$mean, s$k0$sd))
  }
  if (x$k1_prior$type != "fixed") {
    cat(sprintf("Posterior mean of k1: %.3g (SD %.3g)\n", s$k1$mean, s$k1$sd))
  }
  cat("Use summary() for all visits and diagnostics.\n")
  invisible(x)
}

#' Sensitivity of the treatment policy effect to the k0 and k1 priors
#'
#' When no post-ICE outcomes are observed in the active arm, `k0` and `k1` do
#' not appear in the likelihood and are independent of all other parameters
#' a posteriori. The posterior for the treatment policy effect under
#' different priors for `k0` and `k1` can then be obtained exactly from an
#' existing fit by replacing their draws with draws from the new priors,
#' without refitting the model. This makes tipping-point style analyses over
#' many priors fast.
#'
#' @param fit A `bcm_fit` object fitted to data with no observed post-ICE
#'   outcomes in the active arm.
#' @param k0_priors A list of [param_prior] objects for `k0` (optionally
#'   named), or a single prior.
#' @param k1_priors A list of priors for `k1`, or a single prior, or `NULL`
#'   to use the prior from `fit` for every row. `k0_priors` and `k1_priors`
#'   are recycled to a common length.
#' @param visit The visit at which to report the effect (default: final
#'   visit).
#' @param prob Probability mass of the credible intervals.
#' @param seed Optional random seed.
#' @return A data frame with one row per combination of priors.
#' @examples
#' \donttest{
#' sim <- simulate_bcm_data(n_per_arm = 100, p_post_ice_missing = 1, seed = 2)
#' fit <- bcm(sim$data, vars = sim$vars, data_ice = sim$data_ice,
#'            k0_prior = prior_fixed(0), chains = 2, iter = 1000, seed = 1)
#' sds <- c(0, 0.25, 0.5, 1)
#' bcm_prior_sensitivity(fit, lapply(sds, function(s)
#'   if (s == 0) prior_fixed(0) else prior_normal(0, s)))
#' # decaying effect: k0 = 1, k1 per week
#' bcm_prior_sensitivity(fit, prior_fixed(1),
#'   list(prior_fixed(0.95), prior_fixed(0.9), prior_beta(18, 2)))
#' }
#' @export
bcm_prior_sensitivity <- function(fit, k0_priors, k1_priors = NULL, visit = NULL,
                                  prob = 0.95, seed = NULL) {
  stopifnot(inherits(fit, "bcm_fit"))
  if (fit$data$n_post_ice_obs[["active"]] > 0) {
    stop("Post-ICE outcomes are observed in the active arm, so the posterior ",
         "depends jointly on k0, k1 and the other parameters: refit with bcm() for each prior.",
         call. = FALSE)
  }
  as_list <- function(p) if (inherits(p, "bcm_param_prior")) list(p) else p
  k0_priors <- as_list(k0_priors)
  k1_priors <- if (is.null(k1_priors)) list(fit$k1_prior) else as_list(k1_priors)
  lapply(k0_priors, check_param_prior, "k0")
  lapply(k1_priors, check_param_prior, "k1")
  nr <- max(length(k0_priors), length(k1_priors))
  times <- fit$times
  k1_used <- vapply(k1_priors, function(p) !(p$type == "fixed" && p$hyper[1] == 1), logical(1))
  if (any(k1_used) && is.null(fit$data$times)) {
    stop("The visit variable is not numeric, so the model must be fitted with `times` to vary k1.",
         call. = FALSE)
  }
  if (!is.null(seed)) set.seed(seed)
  dat <- fit$data
  K <- dat$K
  u <- if (is.null(visit)) K else match(as.character(visit), dat$visits)
  if (is.na(u)) stop("Unknown visit.", call. = FALSE)
  dr <- posterior::as_draws_matrix(fit$draws)
  h <- matrix(as.numeric(dr[, paste0("hyp_effect[", seq_len(K), "]")]), ncol = K)
  pi <- matrix(as.numeric(dr[, paste0("pi_ice[", seq_len(K + 1), "]")]), ncol = K + 1)
  a <- (1 - prob) / 2
  res <- lapply(seq_len(nr), function(r) {
    p0 <- k0_priors[[(r - 1) %% length(k0_priors) + 1]]
    p1 <- k1_priors[[(r - 1) %% length(k1_priors) + 1]]
    k0 <- rprior(nrow(h), p0)
    k1 <- rprior(nrow(h), p1)
    e <- tp_effect_from(h, pi, k0, k1, times)[, u]
    data.frame(k0_prior = format(p0), k1_prior = format(p1),
               mean = mean(e), sd = stats::sd(e),
               lower = unname(stats::quantile(e, a)),
               upper = unname(stats::quantile(e, 1 - a)))
  })
  out <- do.call(rbind, res)
  out$label <- if (!is.null(names(k0_priors)) && length(k0_priors) == nr) {
    names(k0_priors)
  } else if (!is.null(names(k1_priors)) && length(k1_priors) == nr) {
    names(k1_priors)
  } else {
    NULL
  }
  out$visit <- dat$visits[u]
  out[, intersect(c("label", "k0_prior", "k1_prior", "visit", "mean", "sd", "lower", "upper"),
                  names(out))]
}
