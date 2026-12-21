#' Imputation-based estimation using the Bayesian causal model
#'
#' Estimates the treatment policy effect by imputing missing outcomes from the
#' causal model and analysing the completed data with an ANCOVA at each visit
#' (Nansereko et al., 2026b). The causal model is fitted by maximum a
#' posteriori (MAP) estimation with Stan's optimiser, so the priors on `k0`
#' and `k1` still regularise the fit when post-ICE data are sparse, but the analysis
#' relies on the causal model only for the missing outcomes: with complete
#' data the estimate equals the ANCOVA estimate.
#'
#' @inheritParams bcm
#' @param method `"condmean"` (conditional mean imputation, the default) or
#'   `"mi"` (multiple imputation from the causal model, using the MAP
#'   parameter estimates).
#' @param se `"jackknife"` (default for conditional mean imputation),
#'   `"sandwich"` (analytical; conditional mean imputation only),
#'   `"bootstrap"` (required with `"mi"`) or `"none"`.
#' @param n_boot Number of bootstrap samples (stratified by group).
#' @param n_imp Number of imputations per (bootstrap) dataset when
#'   `method = "mi"`.
#' @param conf_level Confidence level for the intervals.
#' @param cores Number of cores for the jackknife/bootstrap refits (uses
#'   [parallel::mclapply()], so parallelism is not available on Windows).
#' @param seed Random seed (bootstrap resampling and imputation draws).
#'   Results do not depend on `cores`.
#' @param optim_args List of further arguments passed to
#'   [rstan::optimizing()], e.g. `list(iter = 5000)`.
#' @param progress Logical; show a progress bar for the jackknife/bootstrap.
#' @param return_imps Logical; if `TRUE`, also keep the completed data from
#'   every jackknife or bootstrap sample (all `n_imp` imputations of each with
#'   `method = "mi"`). They can be extracted with
#'   [bcm_imputed_data()]. This can use a lot of memory: with the defaults,
#'   bootstrap MI keeps 200 x 50 completed datasets. The completed data for the
#'   original dataset are always kept.
#'
#' @details
#' **Imputation model.** As in [bcm()], outcomes are multivariate normal with
#' covariance \eqn{\Sigma}; the means follow the causal model given the time
#' of the ICE. Each subject's missing outcomes (before or after the ICE) are
#' imputed from their conditional distribution given the subject's observed
#' outcomes, covariates, group and ICE time, evaluated at the MAP estimates.
#' Missing outcomes in the reference arm and in active-arm subjects before
#' their ICE are therefore imputed under missing at random.
#'
#' **Analysis model.** At each visit, the completed outcome is regressed on
#' treatment group and the covariates; the coefficient of treatment is the
#' estimate. With multiple imputation the estimates are averaged over the
#' imputations.
#'
#' **Inference.** Rubin's rules are not used, because the imputation and
#' analysis models are uncongenial. Instead the whole procedure (MAP fit,
#' imputation, analysis) is repeated on jackknife (leave-one-subject-out) or
#' bootstrap samples. The point estimate is always from the original data.
#' Confidence intervals are normal-based (estimate \eqn{\pm z \times SE});
#' percentile intervals are also returned for the bootstrap.
#'
#' **Sandwich standard errors.** For conditional mean imputation, `se =
#' "sandwich"` gives an analytical alternative to the jackknife that needs no
#' refits. The MAP estimation and the ANCOVA are treated as stacked
#' estimating equations, and the variance is estimated from the influence
#' function of the two-stage estimator (Newey and McFadden, 1994, Section 6):
#' each subject's ANCOVA influence function plus a correction for the
#' estimation of the causal-model parameters, using the subject's score from
#' the observed-data likelihood. The log prior is included in the Hessian of
#' the MAP objective (as a penalty), but not in the "meat". With complete data
#' the result is the robust (HC0) ANCOVA standard error. Like the jackknife,
#' it estimates the sampling variance of the estimator for a given prior; it
#' does not propagate prior uncertainty about `k0` or `k1`. In simulations it
#' agreed closely with the jackknife and had nominal coverage when tens of
#' active-arm patients had post-ICE data, but it underestimated the SE (with
#' coverage of about 90%) when only a handful did; the jackknife is then
#' preferable. It is unavailable
#' when the MAP estimate of `k0` or `k1` is at a bound of its prior or at the
#' mode of a triangular prior, or when a parameter is not identified (e.g. a
#' uniform prior on `k0` with no post-ICE data in the active arm).
#'
#' Refits start from the MAP estimates of the original data. A refit that
#' fails to converge is retried from a random start; replicates that still
#' fail are dropped with a warning.
#'
#' @return An object of class `bcm_impute` with elements `estimates` (a data
#'   frame with the estimate, SE, confidence interval and p-value at each
#'   visit), `map` (MAP parameter estimates on the original scale, including
#'   `k0` and `k1`), `replicates` (matrix of jackknife/bootstrap estimates),
#'   `vcov` (with `se = "sandwich"`, the estimated covariance matrix of the
#'   estimates across visits),
#'   `imputed` (the completed outcomes for the original data, as a subjects by
#'   visits matrix for conditional mean imputation, or a list of `n_imp` such
#'   matrices for multiple imputation), `replicate_imputed` (if `return_imps =
#'   TRUE`, a list with, for each jackknife/bootstrap sample, the row indices
#'   of the subjects in the sample, `idx`, and the completed data, `imputed`,
#'   in the same form as `imputed`; `NULL` for samples whose fit failed) and
#'   the settings used. Use
#'   [bcm_imputed_data()] to get the completed data as a data frame.
#' @references
#' Newey WK, McFadden D (1994). Large sample estimation and hypothesis
#' testing. In *Handbook of Econometrics*, Vol. 4, 2111-2245. Elsevier.
#'
#' Wolbers M, Noci A, Delmar P, Gower-Page C, Yiu S, Bartlett JW (2022).
#' Standard and reference-based conditional mean imputation.
#' *Pharmaceutical Statistics* 21(6):1246-1257.
#' @seealso [bcm()], [bcm_imputed_data()], [bcm_bias_aware()] for intervals
#'   allowing for bias from an informative prior
#' @examples
#' \donttest{
#' sim <- simulate_bcm_data(n_per_arm = 100, seed = 1)
#' imp <- bcm_impute(sim$data, vars = sim$vars, data_ice = sim$data_ice,
#'                   k0_prior = prior_normal(0, 10), se = "jackknife")
#' imp
#' }
#' @export
bcm_impute <- function(data, vars, data_ice = NULL, k0_prior,
                       k1_prior = prior_fixed(1), reference = NULL, times = NULL,
                       priors = bcm_priors(),
                       method = c("condmean", "mi"),
                       se = c("jackknife", "bootstrap", "sandwich", "none"),
                       n_boot = 200, n_imp = 50, conf_level = 0.95,
                       cores = 1L, seed = NULL, optim_args = list(),
                       progress = interactive(), return_imps = FALSE) {
  if (missing(k0_prior)) {
    stop("Please specify `k0_prior`, e.g. prior_normal(0, 10) or prior_fixed(0) (J2R).", call. = FALSE)
  }
  method <- match.arg(method)
  if (missing(se)) se <- if (method == "mi") "bootstrap" else "jackknife"
  se <- match.arg(se)
  if (method == "mi" && se %in% c("jackknife", "sandwich")) {
    stop("The ", se, " requires a deterministic estimator: use method = \"condmean\" ",
         "or se = \"bootstrap\".", call. = FALSE)
  }
  if (!isTRUE(return_imps) && !isFALSE(return_imps)) {
    stop("`return_imps` must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.null(seed)) set.seed(seed)
  dat <- bcm_data(data, vars, data_ice, reference, times)
  check_k_priors(k0_prior, k1_prior, dat)
  times <- dat_times(dat, k1_prior)
  free <- c(k0 = k0_prior$type != "fixed", k1 = k1_prior$type != "fixed")
  if (dat$n_post_ice_obs[["active"]] == 0 && any(free)) {
    if (any(c(k0_prior$type, k1_prior$type)[free] == "uniform")) {
      warning("No post-ICE outcomes are observed in the active arm, so with a uniform ",
              "prior the MAP estimate is not unique.", call. = FALSE)
    } else {
      message("No post-ICE outcomes are observed in the active arm: the estimate of ",
              paste(names(free)[free], collapse = " and "), " is the mode of the prior.")
    }
  }
  fit_map <- function(idx, init = "0") {
    sdata <- make_stan_data(dat, idx, priors = priors, k0_prior = k0_prior,
                            k1_prior = k1_prior)
    map_fit(sdata, init, optim_args)
  }
  one_estimate <- function(idx, init, rng_seed, keep = FALSE) {
    if (!is.null(rng_seed)) set.seed(rng_seed)
    par <- fit_map(idx, init)
    if (is.null(par)) return(NULL)
    est <- impute_and_analyse(dat, idx, par, method, n_imp, times, keep = keep)
    list(est = est$est, par = par, completed = est$completed)
  }

  # original data
  seeds <- sample.int(.Machine$integer.max, 1 + if (se == "bootstrap") n_boot else 0)
  full <- one_estimate(seq_len(dat$n), init = "0", rng_seed = seeds[1], keep = TRUE)
  if (is.null(full)) stop("MAP estimation failed for the original data.", call. = FALSE)
  init <- full$par$unconstrained_init

  # replicates
  reps <- rep_imputed <- vcov <- NULL
  if (se == "sandwich") {
    vcov <- sandwich_vcov(dat, full$par, priors, k0_prior, k1_prior, times)
  }
  if (se %in% c("jackknife", "bootstrap")) {
    if (se == "jackknife") {
      idx_list <- lapply(seq_len(dat$n), function(i) seq_len(dat$n)[-i])
      rep_seeds <- rep(list(NULL), dat$n)
    } else {
      strata <- split(seq_len(dat$n), dat$trt)
      idx_list <- lapply(seq_len(n_boot), function(b) {
        unlist(lapply(strata, function(s) s[sample.int(length(s), replace = TRUE)]), use.names = FALSE)
      })
      rep_seeds <- as.list(seeds[-1])
    }
    rep_res <- run_replicates(idx_list, rep_seeds, function(idx, s) {
      r <- one_estimate(idx, init, s, keep = return_imps)
      if (is.null(r)) NULL else list(est = r$est, completed = r$completed)
    }, cores = cores, progress = progress)
    reps <- do.call(rbind, lapply(rep_res, function(r) {
      if (length(r$est) == dat$K) r$est else rep(NA_real_, dat$K)
    }))
    if (return_imps) {
      rep_imputed <- lapply(seq_along(rep_res), function(b) {
        if (is.null(rep_res[[b]])) NULL else list(idx = idx_list[[b]], imputed = rep_res[[b]]$completed)
      })
    }
  }

  est <- full$est
  z <- stats::qnorm(1 - (1 - conf_level) / 2)
  out <- data.frame(visit = dat$visits, estimate = est)
  if (!is.null(vcov)) {
    se_est <- sqrt(diag(vcov))
  }
  if (!is.null(reps)) {
    ok <- stats::complete.cases(reps)
    if (any(!ok)) {
      warning(sum(!ok), " of ", nrow(reps), " ", se, " replicates failed and were dropped.",
              call. = FALSE)
    }
    reps <- reps[ok, , drop = FALSE]
    if (se == "jackknife") {
      nj <- nrow(reps)
      se_est <- sqrt((nj - 1) / nj * colSums(sweep(reps, 2, colMeans(reps))^2))
    } else {
      se_est <- apply(reps, 2, stats::sd)
      out$lower_pct <- apply(reps, 2, stats::quantile, (1 - conf_level) / 2, names = FALSE)
      out$upper_pct <- apply(reps, 2, stats::quantile, 1 - (1 - conf_level) / 2, names = FALSE)
    }
  }
  if (se != "none") {
    out$se <- se_est
    out$lower <- est - z * se_est
    out$upper <- est + z * se_est
    out$p_value <- 2 * stats::pnorm(-abs(est / se_est))
    out <- out[, c("visit", "estimate", "se", "lower", "upper", "p_value",
                   intersect(c("lower_pct", "upper_pct"), names(out)))]
  }

  structure(list(
    estimates = out,
    map = map_original_scale(full$par, dat),
    replicates = reps,
    vcov = vcov,
    imputed = full$completed,
    replicate_imputed = rep_imputed,
    method = method, se = se, n_boot = if (se == "bootstrap") n_boot else NULL,
    n_imp = if (method == "mi") n_imp else NULL, conf_level = conf_level,
    data = dat, times = times, k0_prior = k0_prior, k1_prior = k1_prior,
    priors = priors, map_par = full$par, call = match.call()
  ), class = "bcm_impute")
}

# MAP estimation via rstan::optimizing; returns parameters on the standardised
# scale, or NULL on failure
map_fit <- function(sdata, init = "0", optim_args = list(), tries = 3) {
  run <- function(init) {
    args <- utils::modifyList(
      list(object = stanmodels$bcm, data = sdata, init = init,
           as_vector = FALSE, algorithm = "LBFGS", iter = 5000, hessian = FALSE,
           tol_rel_obj = 10, tol_rel_grad = 1e3,
           verbose = FALSE, refresh = 0),
      optim_args)
    tryCatch({
      res <- NULL
      utils::capture.output(res <- suppressWarnings(do.call(rstan::optimizing, args)))
      res
    }, error = function(e) NULL)
  }
  as_init <- function(p) {
    init_list <- list(mu_c = as.array(p$mu_c), mu_a = as.array(p$mu_a),
                      L_Omega = p$L_Omega, tau = as.array(p$tau))
    if (sdata$P > 0) init_list$alpha <- matrix(p$alpha, sdata$P, sdata$K)
    if (sdata$k0_fixed == 0) init_list$k0_par <- as.array(p$k0)
    if (sdata$k1_fixed == 0) init_list$k1_par <- as.array(p$k1)
    init_list
  }
  for (attempt in seq_len(tries)) {
    r <- run(init)
    # A line search failure (code 70) happens at a kink of the log density,
    # e.g. a MAP at the mode of a triangular prior. Accept it if a restart from
    # the returned point does not improve on it.
    if (!is.null(r) && isTRUE(r$return_code == 70)) {
      r2 <- run(as_init(r$par))
      ok <- !is.null(r2) && r2$return_code %in% c(0, 70) &&
        abs(r2$value - r$value) < 1e-6 * max(1, abs(r$value))
      r <- if (ok) utils::modifyList(r2, list(return_code = 0)) else NULL
    }
    if (!is.null(r) && isTRUE(r$return_code == 0)) {
      p <- r$par
      p$unconstrained_init <- as_init(p)
      p$alpha <- if (sdata$P > 0) matrix(p$alpha, sdata$P, sdata$K) else matrix(0, 0, sdata$K)
      p$Sigma <- matrix(p$Sigma, sdata$K, sdata$K)
      return(p)
    }
    init <- "random"
  }
  NULL
}

# Mean matrix (n x K) of outcomes under the causal model, standardised scale
bcm_means <- function(par, X, trt, D, times = seq_along(par$mu_c)) {
  n <- length(trt); K <- length(par$mu_c)
  M <- matrix(par$mu_c, n, K, byrow = TRUE)
  if (ncol(X) > 0) M <- M + X %*% matrix(par$alpha, ncol(X), K)
  delta <- par$mu_a - par$mu_c
  act <- trt == 1
  for (d in setdiff(unique(D[act]), 0)) {
    rows <- which(act & D == d)
    add <- delta
    if (d < K) {
      post <- (d + 1):K
      add[post] <- par$k0 * par$k1^(times[post] - times[d]) * delta[d]
    }
    M[rows, ] <- M[rows, ] + rep(add, each = length(rows))
  }
  M
}

# Impute missing outcomes (conditional mean or one random draw), standardised
# scale. Subjects are processed in groups with the same observation pattern.
impute_outcomes <- function(Y, M, Sigma, random = FALSE) {
  obs <- !is.na(Y)
  key <- as.vector(obs %*% 2^(seq_len(ncol(Y)) - 1))
  Yc <- Y
  for (k in unique(key[rowSums(!obs) > 0])) {
    rows <- which(key == k)
    o <- obs[rows[1], ]
    m <- !o
    if (any(o)) {
      B <- Sigma[m, o, drop = FALSE] %*% solve(Sigma[o, o, drop = FALSE])
      mu <- M[rows, m, drop = FALSE] +
        (Y[rows, o, drop = FALSE] - M[rows, o, drop = FALSE]) %*% t(B)
      V <- Sigma[m, m, drop = FALSE] - B %*% Sigma[o, m, drop = FALSE]
    } else {
      mu <- M[rows, m, drop = FALSE]
      V <- Sigma
    }
    if (random) {
      R <- chol((V + t(V)) / 2)
      mu <- mu + matrix(stats::rnorm(length(mu)), nrow(mu)) %*% R
    }
    Yc[rows, m] <- mu
  }
  Yc
}

# Impute and analyse one (possibly resampled) dataset; returns the ANCOVA
# treatment estimates at each visit on the original scale
impute_and_analyse <- function(dat, idx, par, method, n_imp, times = seq_len(dat$K),
                               keep = FALSE) {
  Y <- (dat$Y[idx, , drop = FALSE] - dat$y_center) / dat$y_scale
  X <- dat$X[idx, , drop = FALSE]
  trt <- dat$trt[idx]
  M <- bcm_means(par, X, trt, dat$D[idx], times)
  design <- cbind(1, trt, X)
  qrX <- qr(design)
  if (qrX$rank < ncol(design)) stop("Rank-deficient analysis model.", call. = FALSE)
  coef_trt <- function(Yc) qr.coef(qrX, Yc)[2, ] * dat$y_scale
  if (method == "condmean") {
    Yc <- impute_outcomes(Y, M, par$Sigma, random = FALSE)
    est <- coef_trt(Yc)
    completed <- Yc * dat$y_scale + dat$y_center
  } else {
    completed <- if (keep) vector("list", n_imp) else NULL
    est <- rowMeans(vapply(seq_len(n_imp), function(m) {
      Yc <- impute_outcomes(Y, M, par$Sigma, random = TRUE)
      if (keep) completed[[m]] <<- Yc * dat$y_scale + dat$y_center
      coef_trt(Yc)
    }, numeric(dat$K)))
  }
  list(est = unname(est), completed = completed)
}

run_replicates <- function(idx_list, seeds, fun, cores = 1L, progress = FALSE) {
  B <- length(idx_list)
  wrap <- function(b) tryCatch(fun(idx_list[[b]], seeds[[b]]), error = function(e) NULL)
  if (cores > 1L && .Platform$OS.type != "windows") {
    res <- parallel::mclapply(seq_len(B), wrap, mc.cores = cores, mc.set.seed = FALSE)
  } else {
    res <- vector("list", B)
    pb <- if (progress) utils::txtProgressBar(0, B, style = 3) else NULL
    for (b in seq_len(B)) {
      res[[b]] <- wrap(b)
      if (!is.null(pb)) utils::setTxtProgressBar(pb, b)
    }
    if (!is.null(pb)) close(pb)
  }
  # mclapply returns a try-error for a worker that died
  lapply(res, function(r) if (inherits(r, "try-error")) NULL else r)
}

map_original_scale <- function(par, dat) {
  s <- dat$y_scale; m <- dat$y_center
  out <- list(
    k0 = par$k0,
    k1 = par$k1,
    mu_c = stats::setNames(par$mu_c * s + m, dat$visits),
    mu_a = stats::setNames(par$mu_a * s + m, dat$visits),
    hyp_effect = stats::setNames((par$mu_a - par$mu_c) * s, dat$visits),
    Sigma = matrix(par$Sigma * s^2, dat$K, dimnames = list(dat$visits, dat$visits))
  )
  if (ncol(dat$X) > 0) {
    out$alpha <- matrix(par$alpha, ncol(dat$X), dat$K,
                        dimnames = list(colnames(dat$X), dat$visits)) * s / dat$x_scale
  }
  out
}

#' @export
print.bcm_impute <- function(x, digits = 4, ...) {
  cat("Imputation-based estimation with the Bayesian causal model\n")
  cat("Contrast:", x$data$groups[["active"]], "-", x$data$groups[["reference"]], "\n")
  cat("Imputation:", if (x$method == "condmean") "conditional mean" else
        paste0("multiple (", x$n_imp, " imputations)"), "\n")
  cat("Standard errors:", switch(x$se, jackknife = "jackknife",
                                 sandwich = "sandwich (analytical)",
                                 bootstrap = paste0("bootstrap (", x$n_boot, " samples)"),
                                 none = "none"), "\n")
  print_k_priors(x$k0_prior, x$k1_prior)
  if (x$k0_prior$type != "fixed") cat(sprintf("MAP estimate of k0: %.4g\n", x$map$k0))
  if (x$k1_prior$type != "fixed") cat(sprintf("MAP estimate of k1: %.4g\n", x$map$k1))
  cat("\n")
  e <- x$estimates
  e[-1] <- lapply(e[-1], function(z) signif(z, digits))
  print(e, row.names = FALSE)
  invisible(x)
}

#' @export
summary.bcm_impute <- function(object, ...) {
  object$estimates
}

#' Completed datasets from bcm_impute
#'
#' Returns the completed data from a [bcm_impute()] fit, so that they can be
#' analysed in other ways. By default these are for the original data. With
#' multiple imputation all `n_imp` completed datasets are returned, stacked and
#' indexed by the column `.imp`. If `bcm_impute()` was run with
#' `return_imps = TRUE`, the completed data from the jackknife or bootstrap
#' samples can be requested with `replicate`.
#'
#' @param object A `bcm_impute` object.
#' @param format `"long"` (one row per subject and visit, like the data given
#'   to [bcm_impute()]) or `"wide"` (one row per subject, one outcome column
#'   per visit).
#' @param replicate `NULL` (the default) for the original data; otherwise the
#'   numbers of the jackknife/bootstrap samples to return, or `"all"`.
#'   Requires `return_imps = TRUE` in the call to `bcm_impute()`.
#' @return A data frame with the subject id, group, covariates, and the
#'   outcomes (observed and imputed). In long format the visit is in its own
#'   column and the logical column `.imputed` marks imputed values; in wide
#'   format the outcome columns are named by visit. With multiple imputation
#'   the column `.imp` gives the imputation number. For replicates, the
#'   column `.replicate` gives the sample number, and `.subject` numbers the
#'   subjects within the sample (a subject drawn more than once in a bootstrap
#'   sample appears with the same id but different `.subject` values). Samples
#'   whose fit failed are omitted.
#' @examples
#' \donttest{
#' sim <- simulate_bcm_data(n_per_arm = 50, seed = 1)
#' imp <- bcm_impute(sim$data, vars = sim$vars, data_ice = sim$data_ice,
#'                   k0_prior = prior_normal(0, 10), method = "mi",
#'                   n_imp = 5, n_boot = 10, return_imps = TRUE)
#' head(bcm_imputed_data(imp))
#' head(bcm_imputed_data(imp, replicate = 1:2))
#' }
#' @export
bcm_imputed_data <- function(object, format = c("long", "wide"), replicate = NULL) {
  if (!inherits(object, "bcm_impute")) stop("`object` must be a `bcm_impute` object.", call. = FALSE)
  format <- match.arg(format)
  if (is.null(replicate)) {
    return(completed_frame(object, seq_len(object$data$n), object$imputed, format))
  }
  reps <- object$replicate_imputed
  if (is.null(reps)) {
    stop("No replicate imputations are stored: rerun bcm_impute() with ",
         "`return_imps = TRUE` and se = \"bootstrap\" or \"jackknife\".", call. = FALSE)
  }
  if (identical(replicate, "all")) replicate <- seq_along(reps)
  if (!is.numeric(replicate) || any(replicate < 1 | replicate > length(reps) |
                                     replicate != round(replicate))) {
    stop("`replicate` must be \"all\" or sample numbers between 1 and ", length(reps), ".", call. = FALSE)
  }
  res <- lapply(replicate, function(b) {
    r <- reps[[b]]
    if (is.null(r)) return(NULL)
    d <- completed_frame(object, r$idx, r$imputed, format)
    cbind(.replicate = b, d)
  })
  res <- do.call(rbind, res)
  if (!is.null(res)) rownames(res) <- NULL
  res
}

# completed data frame for the subjects in idx (rows of the stored data, with
# repeats for bootstrap samples), from a matrix or a list of matrices
completed_frame <- function(object, idx, completed, format) {
  dat <- object$data
  v <- dat$vars
  if (is.matrix(completed)) completed <- list(completed)
  n <- length(idx)
  subj <- data.frame(dat$ids[idx], dat$group_values[idx], stringsAsFactors = FALSE)
  names(subj) <- c(v$id, v$group)
  if (length(v$covariates)) {
    cov <- dat$covariate_data[idx, , drop = FALSE]
    rownames(cov) <- NULL
    subj <- cbind(subj, cov)
  }
  replicate <- n != dat$n || !identical(idx, seq_len(dat$n))
  if (replicate) subj <- cbind(.subject = seq_len(n), subj)
  Ymiss <- is.na(dat$Y[idx, , drop = FALSE])
  one <- function(Yc) {
    if (format == "wide") {
      Yw <- as.data.frame(Yc)
      names(Yw) <- dat$visits
      return(cbind(subj, Yw))
    }
    out <- subj[rep(seq_len(n), each = dat$K), , drop = FALSE]
    out[[v$visit]] <- rep(dat$visit_values, times = n)
    out[[v$outcome]] <- as.vector(t(Yc))
    out$.imputed <- as.vector(t(Ymiss))
    out
  }
  res <- lapply(completed, one)
  if (object$method == "mi") {
    res <- lapply(seq_along(res), function(m) cbind(.imp = m, res[[m]]))
  }
  res <- do.call(rbind, res)
  rownames(res) <- NULL
  res
}
