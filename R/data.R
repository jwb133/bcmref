#' Specify the variables used in the analysis
#'
#' @param id Name of the subject identifier column.
#' @param visit Name of the visit column. If a factor, its level order defines
#'   the visit order; otherwise the sorted unique values are used. Only
#'   post-baseline visits should be included: baseline values of the outcome
#'   should be supplied as a covariate.
#' @param outcome Name of the (continuous) outcome column. Missing values
#'   (`NA`) and absent rows are both treated as missing.
#' @param group Name of the randomised treatment group column (exactly two
#'   groups).
#' @param covariates Character vector of baseline covariate names (constant
#'   within subject and fully observed), e.g. the baseline value of the
#'   outcome. Factors are expanded with treatment contrasts. Covariate effects
#'   are visit-specific and common to both treatment groups.
#'
#' @return A list of class `bcm_vars`.
#' @examples
#' bcm_vars(id = "id", visit = "visit", outcome = "y", group = "arm",
#'          covariates = "baseline")
#' @export
bcm_vars <- function(id = "id", visit = "visit", outcome = "outcome",
                     group = "group", covariates = character()) {
  stopifnot(is.character(id), length(id) == 1,
            is.character(visit), length(visit) == 1,
            is.character(outcome), length(outcome) == 1,
            is.character(group), length(group) == 1,
            is.character(covariates))
  structure(list(id = id, visit = visit, outcome = outcome, group = group,
                 covariates = covariates),
            class = "bcm_vars")
}

#' @export
print.bcm_vars <- function(x, ...) {
  cat("<bcm_vars>\n")
  cat("  id:         ", x$id, "\n")
  cat("  visit:      ", x$visit, "\n")
  cat("  outcome:    ", x$outcome, "\n")
  cat("  group:      ", x$group, "\n")
  cat("  covariates: ", if (length(x$covariates)) paste(x$covariates, collapse = ", ") else "(none)", "\n")
  invisible(x)
}

#' Prepare trial data for the Bayesian causal model
#'
#' Converts long-format trial data to the subject-level structures used by
#' [bcm()] and [bcm_impute()]. It is called internally by these functions,
#' but can be useful to check how the data are interpreted.
#'
#' @param data A data frame in long format (one row per subject and visit).
#'   Rows for visits with missing outcomes may be absent.
#' @param vars Variable specification from [bcm_vars()].
#' @param data_ice A data frame with one row per subject who had an
#'   intercurrent event (ICE), with columns named as `vars$id` and
#'   `vars$visit` giving the **first visit affected by the ICE** (the first
#'   post-ICE visit). Subjects not in `data_ice` are assumed to have no ICE
#'   during follow-up. If the ICE occurred before the first post-baseline
#'   visit, give the first post-baseline visit. `NULL` means no subject had an
#'   ICE.
#' @param reference The level of `vars$group` that is the reference (control)
#'   arm. Defaults to the first level.
#' @param times Numeric visit times, used by the decay parameter `k1` (the
#'   maintained effect at time \eqn{t_u} after an ICE at the visit at time
#'   \eqn{t_j} is multiplied by \eqn{k_1^{t_u - t_j}}). Either in visit
#'   order or named by visit. Must be strictly increasing. By default, if the
#'   visit variable is numeric its values are used; otherwise `times` must be
#'   given whenever `k1` is not fixed at 1.
#'
#' @details
#' Outcomes after the ICE that are observed are used in the analysis; those
#' that are not observed are handled through the causal model. Outcomes
#' missing for other reasons (e.g. missed visits before the ICE, or loss to
#' follow-up without an ICE) are assumed missing at random given the
#' observed outcomes, covariates, treatment group and ICE timing.
#'
#' @return An object of class `bcm_data`.
#' @export
bcm_data <- function(data, vars, data_ice = NULL, reference = NULL, times = NULL) {
  if (!inherits(vars, "bcm_vars")) stop("`vars` must be created by bcm_vars().", call. = FALSE)
  data <- as.data.frame(data)
  needed <- c(vars$id, vars$visit, vars$outcome, vars$group, vars$covariates)
  miss_cols <- setdiff(needed, names(data))
  if (length(miss_cols)) {
    stop("Column(s) not found in `data`: ", paste(miss_cols, collapse = ", "), call. = FALSE)
  }
  if (!is.numeric(data[[vars$outcome]])) stop("The outcome must be numeric.", call. = FALSE)
  if (anyNA(data[[vars$id]])) stop("Missing values in the id column.", call. = FALSE)
  if (anyNA(data[[vars$visit]])) stop("Missing values in the visit column.", call. = FALSE)
  if (anyNA(data[[vars$group]])) stop("Missing values in the group column.", call. = FALSE)

  ## visits ------------------------------------------------------------------
  v <- data[[vars$visit]]
  visits <- if (is.factor(v)) levels(droplevels(v)) else as.character(sort(unique(v)))
  K <- length(visits)
  vis_idx <- match(as.character(v), visits)
  if (!is.null(times)) {
    if (!is.numeric(times) || length(times) != K || anyNA(times)) {
      stop("`times` must be a numeric vector with one value per visit (", K, ").", call. = FALSE)
    }
    if (!is.null(names(times))) {
      if (!setequal(names(times), visits)) stop("The names of `times` must be the visits.", call. = FALSE)
      times <- times[visits]
    }
    times <- unname(as.numeric(times))
  } else if (is.numeric(v)) {
    times <- as.numeric(visits)
  }
  if (!is.null(times) && any(diff(times) <= 0)) {
    stop("Visit times must be strictly increasing in visit order.", call. = FALSE)
  }

  ## subjects ----------------------------------------------------------------
  ids <- unique(data[[vars$id]])
  n <- length(ids)
  subj_idx <- match(data[[vars$id]], ids)
  if (anyDuplicated(cbind(subj_idx, vis_idx))) {
    stop("Some subjects have more than one row for the same visit.", call. = FALSE)
  }

  ## treatment group ---------------------------------------------------------
  g <- data[[vars$group]]
  glev <- if (is.factor(g)) levels(droplevels(g)) else as.character(sort(unique(g)))
  if (length(glev) != 2) {
    stop("The group variable must have exactly two levels; found ", length(glev), ".", call. = FALSE)
  }
  if (is.null(reference)) reference <- glev[1]
  reference <- as.character(reference)
  if (!reference %in% glev) stop("`reference` is not a level of the group variable.", call. = FALSE)
  active <- setdiff(glev, reference)
  first_row <- match(seq_len(n), subj_idx)
  if (any(as.character(g) != as.character(g)[first_row][subj_idx])) {
    stop("Group must be constant within subject.", call. = FALSE)
  }
  trt <- as.integer(as.character(g)[first_row] == active)

  ## covariates --------------------------------------------------------------
  if (length(vars$covariates)) {
    for (cv in vars$covariates) {
      x <- data[[cv]]
      if (anyNA(x)) stop("Covariate '", cv, "' has missing values.", call. = FALSE)
      const <- tapply(seq_along(x), subj_idx, function(r) length(unique(x[r])) == 1)
      if (!all(const)) stop("Covariate '", cv, "' is not constant within subject.", call. = FALSE)
    }
    subj_df <- data[first_row, vars$covariates, drop = FALSE]
    form <- stats::reformulate(vars$covariates)
    Xraw <- stats::model.matrix(form, subj_df)
    Xraw <- Xraw[, colnames(Xraw) != "(Intercept)", drop = FALSE]
    x_center <- colMeans(Xraw)
    x_scale <- apply(Xraw, 2, stats::sd)
    if (any(!is.finite(x_scale) | x_scale == 0)) {
      stop("Covariate column(s) with no variation: ",
           paste(colnames(Xraw)[!is.finite(x_scale) | x_scale == 0], collapse = ", "), call. = FALSE)
    }
    X <- sweep(sweep(Xraw, 2, x_center), 2, x_scale, "/")
  } else {
    subj_df <- data.frame(row.names = seq_len(n))
    X <- matrix(0, n, 0)
    x_center <- x_scale <- numeric(0)
  }
  rownames(X) <- NULL

  ## outcomes (wide) ---------------------------------------------------------
  Y <- matrix(NA_real_, n, K, dimnames = list(NULL, visits))
  Y[cbind(subj_idx, vis_idx)] <- data[[vars$outcome]]

  ## ICE timing --------------------------------------------------------------
  D <- rep(K, n)
  if (!is.null(data_ice) && nrow(data_ice) > 0) {
    data_ice <- as.data.frame(data_ice)
    if (!all(c(vars$id, vars$visit) %in% names(data_ice))) {
      stop("`data_ice` must have columns '", vars$id, "' and '", vars$visit, "'.", call. = FALSE)
    }
    if (anyDuplicated(data_ice[[vars$id]])) stop("`data_ice` has more than one row per subject.", call. = FALSE)
    ice_subj <- match(data_ice[[vars$id]], ids)
    if (anyNA(ice_subj)) stop("`data_ice` contains subjects not in `data`.", call. = FALSE)
    ice_vis <- match(as.character(data_ice[[vars$visit]]), visits)
    if (anyNA(ice_vis)) stop("`data_ice` contains visits not in `data`.", call. = FALSE)
    D[ice_subj] <- ice_vis - 1L
  }

  obs <- !is.na(Y)
  post_ice <- col(Y) > D
  y_obs <- Y[obs]
  if (length(y_obs) < 2) stop("Too few observed outcomes.", call. = FALSE)

  structure(list(
    Y = Y, X = X, trt = trt, D = as.integer(D), ids = ids, visits = visits,
    # visit and group values in their original type, for returning data to the user
    visit_values = if (is.factor(v)) factor(visits, levels = visits) else sort(unique(v)),
    group_values = g[first_row],
    times = times, n = n, K = K,
    groups = c(reference = reference, active = active),
    vars = vars,
    covariate_data = subj_df,
    x_center = x_center, x_scale = x_scale,
    y_center = mean(y_obs), y_scale = stats::sd(y_obs),
    n_post_ice_obs = c(reference = sum(obs & post_ice & trt == 0),
                       active = sum(obs & post_ice & trt == 1)),
    n_post_ice_miss = c(reference = sum(!obs & post_ice & trt == 0),
                        active = sum(!obs & post_ice & trt == 1)),
    n_pre_ice_miss = sum(!obs & !post_ice)
  ), class = "bcm_data")
}

#' @export
print.bcm_data <- function(x, ...) {
  cat("<bcm_data>", x$n, "subjects,", x$K, "post-baseline visits\n")
  cat("  Visits:", paste(x$visits, collapse = ", "), "\n")
  if (!is.null(x$times)) cat("  Visit times:", paste(signif(x$times, 4), collapse = ", "), "\n")
  cat("  Reference group:", x$groups[["reference"]], " Active group:", x$groups[["active"]], "\n")
  cat("  Covariate columns:", if (ncol(x$X)) paste(colnames(x$X), collapse = ", ") else "(none)", "\n\n")
  print(ice_table(x))
  invisible(x)
}

# Table of ICE timing and observed/missing outcomes by arm
ice_table <- function(dat) {
  obs <- !is.na(dat$Y)
  post <- col(dat$Y) > dat$D
  arm <- factor(ifelse(dat$trt == 1, "active", "reference"), c("reference", "active"))
  out <- data.frame(
    group = levels(arm),
    n = as.vector(table(arm)),
    n_ice = as.vector(tapply(dat$D < dat$K, arm, sum)),
    pre_ice_obs = as.vector(tapply(rowSums(obs & !post), arm, sum)),
    pre_ice_miss = as.vector(tapply(rowSums(!obs & !post), arm, sum)),
    post_ice_obs = as.vector(tapply(rowSums(obs & post), arm, sum)),
    post_ice_miss = as.vector(tapply(rowSums(!obs & post), arm, sum))
  )
  out$group <- dat$groups[c("reference", "active")]
  out
}

# Build the Stan data list for (a possibly resampled) set of subjects.
# `idx` indexes subjects of `dat` (duplicates allowed, as in the bootstrap).
make_stan_data <- function(dat, idx = seq_len(dat$n), priors, k0_prior,
                           k1_prior = prior_fixed(1), compute_log_lik = FALSE) {
  times <- dat_times(dat, k1_prior)
  K <- dat$K
  Y <- (dat$Y[idx, , drop = FALSE] - dat$y_center) / dat$y_scale
  X <- dat$X[idx, , drop = FALSE]
  trt <- dat$trt[idx]
  D <- dat$D[idx]
  n <- length(idx)

  obs <- !is.na(Y)
  key <- as.vector(obs %*% 2^(seq_len(K) - 1))
  nobs <- rowSums(obs)
  # subjects with observed data first, grouped by pattern; empty pattern last
  ord <- order(nobs == 0, key)
  Y <- Y[ord, , drop = FALSE]; obs <- obs[ord, , drop = FALSE]
  X <- X[ord, , drop = FALSE]; trt <- trt[ord]; D <- D[ord]
  key <- key[ord]; nobs <- nobs[ord]

  has <- nobs > 0
  runs <- rle(key[has])
  pat_nsub <- runs$lengths
  pat_first <- cumsum(c(1L, pat_nsub))[seq_along(pat_nsub)]
  pat_nobs <- nobs[pat_first]
  pat_vis <- unlist(lapply(pat_first, function(i) which(obs[i, ])))
  pat_vis_start <- cumsum(c(1L, pat_nobs))[seq_along(pat_nobs)]

  y <- as.vector(t(Y))[as.vector(t(obs))]
  ystart <- cumsum(c(1L, nobs))[seq_len(n)]
  ystart[ystart > length(y)] <- max(1L, length(y))

  ice_prior <- priors$ice
  if (is.null(ice_prior)) {
    ice_prior <- c(as.numeric(any(D[trt == 1] == 0)), rep(1, K))
  }
  if (length(ice_prior) != K + 1) stop("`ice` prior must have length K + 1.", call. = FALSE)

  out <- c(list(
    n = n, K = K, P = ncol(X), X = X, trt = trt, D = D,
    N = length(y), y = y, ystart = as.integer(ystart),
    n_pat = length(pat_nsub), pat_nobs = as.array(as.integer(pat_nobs)),
    pat_vis_start = as.array(as.integer(pat_vis_start)),
    pat_first = as.array(as.integer(pat_first)),
    pat_nsub = as.array(as.integer(pat_nsub)),
    pat_vis = as.array(as.integer(pat_vis)),
    mu_prior_sd = priors$mu_sd, alpha_prior_sd = priors$alpha_sd,
    tau_prior_scale = priors$tau_scale, lkj_shape = priors$lkj_shape,
    ice_prior = as.array(ice_prior),
    times = as.array(times),
    compute_log_lik = as.integer(compute_log_lik)
  ), param_stan_data(k0_prior, "k0"), param_stan_data(k1_prior, "k1"))
  # position (in `idx`) of each subject in the Stan data
  attr(out, "order") <- ord
  out
}

# Visit times for the k1 decay; only needed if k1 is not fixed at 1
dat_times <- function(dat, k1_prior) {
  if (!is.null(dat$times)) return(dat$times)
  if (identical(k1_prior$type, "fixed") && k1_prior$hyper[1] == 1) return(seq_len(dat$K))
  stop("The visit variable is not numeric, so `times` must be given to use k1.", call. = FALSE)
}
