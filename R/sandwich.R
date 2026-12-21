# Analytical (sandwich) variance for the conditional mean imputation estimator.
#
# The estimator solves two sets of estimating equations:
#   stage 1 (MAP):  sum_i U_i(theta) + grad log p(theta) = 0
#   stage 2 (ANCOVA on the completed data): sum_i x_i {yhat_i(theta) - x_i' beta} = 0
# where U_i is subject i's score from the multivariate normal likelihood of
# their observed outcomes and yhat_i(theta) holds the observed outcomes and the
# conditional means of the missing ones. The influence function of the
# treatment coefficient at visit k is (Newey & McFadden 1994, section 6)
#   IF_i = e2' (X'X)^{-1} x_i r_ik  -  d beta_k / d theta' H^{-1} U_i
# with H the Hessian of the MAP objective (log-likelihood + log-prior). The
# prior enters H but not the "meat", as for penalised likelihood.
#
# theta is parameterised as (mu_c, mu_a, alpha, Cholesky factor of Sigma with
# log diagonal, k0 and k1 if free); the variance does not depend on this
# choice. All computations are on the standardised outcome scale.

sandwich_vcov <- function(dat, par, priors, k0_prior, k1_prior, times) {
  sandwich_parts(dat, par, priors, k0_prior, k1_prior, times)$V
}

# The pieces of the sandwich: V, the inverse Hessian of the MAP objective, the
# derivative of the estimates with respect to theta, and the positions of k0
# and k1 in theta (used also for the bias-aware intervals)
sandwich_parts <- function(dat, par, priors, k0_prior, k1_prior, times) {
  K <- dat$K
  P <- ncol(dat$X)
  n <- dat$n
  Y <- (dat$Y - dat$y_center) / dat$y_scale
  X <- dat$X
  trt <- dat$trt
  D <- dat$D
  free <- c(k0 = k0_prior$type != "fixed", k1 = k1_prior$type != "fixed")
  check_interior(par$k0, k0_prior, "k0", free[["k0"]])
  check_interior(par$k1, k1_prior, "k1", free[["k1"]])

  # parameter vector --------------------------------------------------------
  lt <- lower.tri(diag(K), diag = TRUE)
  is_diag <- (row(diag(K)) == col(diag(K)))[lt]
  C0 <- t(chol(par$Sigma))
  cvec <- C0[lt]
  cvec[is_diag] <- log(cvec[is_diag])
  phi0 <- c(par$mu_c, par$mu_a, as.vector(par$alpha), cvec,
            if (free[["k0"]]) par$k0, if (free[["k1"]]) par$k1)
  n_mu <- 2 * K + P * K
  n_chol <- sum(lt)
  i_chol <- n_mu + seq_len(n_chol)
  i_k0 <- if (free[["k0"]]) n_mu + n_chol + 1L else integer(0)
  i_k1 <- if (free[["k1"]]) n_mu + n_chol + free[["k0"]] + 1L else integer(0)
  i_mean <- c(seq_len(n_mu), i_k0, i_k1)
  q <- length(phi0)

  unpack <- function(phi) {
    C <- matrix(0, K, K)
    cv <- phi[i_chol]
    cv[is_diag] <- exp(cv[is_diag])
    C[lt] <- cv
    list(mu_c = phi[seq_len(K)], mu_a = phi[K + seq_len(K)],
         alpha = matrix(phi[2 * K + seq_len(P * K)], P, K),
         C = C, Sigma = tcrossprod(C),
         k0 = if (free[["k0"]]) phi[i_k0] else par$k0,
         k1 = if (free[["k1"]]) phi[i_k1] else par$k1)
  }
  means <- function(phi) bcm_means(unpack(phi), X, trt, D, times)

  # observation patterns
  obs <- !is.na(Y)
  key <- as.vector(obs %*% 2^(seq_len(K) - 1))
  pats <- lapply(unique(key[rowSums(obs) > 0]), function(k) {
    rows <- which(key == k)
    list(rows = rows, o = obs[rows[1], ])
  })

  # per-subject scores (n x q) ----------------------------------------------
  scores <- function(phi) {
    p <- unpack(phi)
    M <- bcm_means(p, X, trt, D, times)
    dM <- lapply(i_mean, function(j) {
      h <- 1e-5 * max(1, abs(phi[j]))
      up <- dn <- phi
      up[j] <- up[j] + h
      dn[j] <- dn[j] - h
      (means(up) - means(dn)) / (2 * h)
    })
    dS <- lapply(seq_len(n_chol), function(l) {
      E <- matrix(0, K, K)
      E[which(lt)[l]] <- if (is_diag[l]) p$C[which(lt)[l]] else 1
      A <- E %*% t(p$C)
      A + t(A)
    })
    U <- matrix(0, n, q)
    Yz <- Y
    Yz[!obs] <- 0
    for (pt in pats) {
      r <- pt$rows
      o <- pt$o
      Sinv <- chol2inv(chol(p$Sigma[o, o, drop = FALSE]))
      W <- (Yz[r, o, drop = FALSE] - M[r, o, drop = FALSE]) %*% Sinv
      for (j in seq_along(i_mean)) {
        U[r, i_mean[j]] <- rowSums(dM[[j]][r, o, drop = FALSE] * W)
      }
      for (l in seq_len(n_chol)) {
        S <- dS[[l]][o, o, drop = FALSE]
        U[r, i_chol[l]] <- 0.5 * (rowSums((W %*% S) * W) - sum(Sinv * S))
      }
    }
    U
  }

  # log prior, as in the Stan model (without the Jacobian, like the MAP) ------
  log_prior <- function(phi) {
    p <- unpack(phi)
    tau <- sqrt(diag(p$Sigma))
    lom <- log(diag(p$C) / tau)
    lp <- sum(stats::dnorm(c(p$mu_c, p$mu_a), 0, priors$mu_sd, log = TRUE)) +
      sum(stats::dnorm(p$alpha, 0, priors$alpha_sd, log = TRUE)) +
      sum(-log1p((tau / priors$tau_scale)^2))
    if (K > 1) lp <- lp + sum((K - 2:K + 2 * priors$lkj_shape - 2) * lom[-1])
    if (free[["k0"]]) lp <- lp + k_log_prior(p$k0, k0_prior)
    if (free[["k1"]]) lp <- lp + k_log_prior(p$k1, k1_prior)
    lp
  }
  num_grad <- function(f, x) {
    vapply(seq_along(x), function(j) {
      h <- 1e-5 * max(1, abs(x[j]))
      up <- dn <- x
      up[j] <- up[j] + h
      dn[j] <- dn[j] - h
      (f(up) - f(dn)) / (2 * h)
    }, numeric(1))
  }
  num_jac <- function(f, x, h_rel = 1e-4) {
    cols <- lapply(seq_along(x), function(j) {
      h <- h_rel * max(1, abs(x[j]))
      up <- dn <- x
      up[j] <- up[j] + h
      dn[j] <- dn[j] - h
      (f(up) - f(dn)) / (2 * h)
    })
    do.call(cbind, cols)
  }

  # Hessian of the MAP objective
  total_grad <- function(phi) colSums(scores(phi)) + num_grad(log_prior, phi)
  H <- num_jac(total_grad, phi0)
  H <- (H + t(H)) / 2
  Hinv <- tryCatch(solve(H), error = function(e) NULL)
  if (is.null(Hinv) || any(eigen(H, symmetric = TRUE, only.values = TRUE)$values >= 0)) {
    stop("The Hessian of the MAP objective is not negative definite, so the ",
         "sandwich variance cannot be computed (e.g. a parameter is not identified ",
         "by the data or its prior). Use se = \"jackknife\" or \"bootstrap\".",
         call. = FALSE)
  }

  # ANCOVA part
  design <- cbind(1, trt, X)
  qrX <- qr(design)
  analyse <- function(phi) {
    p <- unpack(phi)
    Yc <- impute_outcomes(Y, bcm_means(p, X, trt, D, times), p$Sigma)
    qr.coef(qrX, Yc)[2, ] * dat$y_scale
  }
  p0 <- unpack(phi0)
  Yc <- impute_outcomes(Y, means(phi0), p0$Sigma)
  w <- (design %*% solve(crossprod(design)))[, 2]
  IF_ols <- w * qr.resid(qrX, Yc) * dat$y_scale

  # derivative of the estimates with respect to theta (K x q)
  Dmat <- num_jac(analyse, phi0)

  U <- scores(phi0)
  U <- sweep(U, 2, colMeans(U))
  IF <- IF_ols - U %*% t(Hinv) %*% t(Dmat)
  V <- crossprod(IF)
  dimnames(V) <- list(dat$visits, dat$visits)
  list(V = V, Hinv = Hinv, Dmat = Dmat, i_k0 = i_k0, i_k1 = i_k1)
}

# log prior density of k0 or k1 (up to a constant), as in the Stan model
k_log_prior <- function(x, p) {
  switch(p$type,
    normal = stats::dnorm(x, p$hyper[1], p$hyper[2], log = TRUE),
    beta = stats::dbeta(x, p$hyper[1], p$hyper[2], log = TRUE),
    uniform = 0,
    triangular = {
      a <- p$lower; b <- p$upper; c <- p$hyper[1]
      if (x < c) log(2 * (x - a) / ((b - a) * (c - a))) else log(2 * (b - x) / ((b - a) * (b - c)))
    })
}

# The sandwich variance needs the MAP of k0/k1 to be an interior point where
# the log prior is smooth
check_interior <- function(x, p, name, free) {
  if (!free) return(invisible())
  tol <- 1e-4 * max(1, abs(x))
  at_bound <- (is.finite(p$lower) && x - p$lower < tol) ||
    (is.finite(p$upper) && p$upper - x < tol)
  at_kink <- p$type == "triangular" && abs(x - p$hyper[1]) < tol
  if (at_bound || at_kink) {
    stop("The MAP estimate of ", name, " (", signif(x, 4), ") is ",
         if (at_bound) "at a bound of its prior" else "at the mode of its triangular prior",
         ", where the sandwich variance is not valid. Use se = \"jackknife\" or \"bootstrap\".",
         call. = FALSE)
  }
}
