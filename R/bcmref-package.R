#' bcmref: Reference-Based Bayesian Causal Models for Treatment Policy Estimands
#'
#' Implements the reference-based Bayesian causal model (BCM) for estimating
#' treatment policy effects in randomised trials with intercurrent events
#' such as treatment discontinuation.
#'
#' Main functions:
#' * [bcm()]: fully Bayesian causal model fitted with Stan.
#' * [bcm_impute()]: conditional mean or multiple imputation from the causal
#'   model with jackknife or bootstrap inference.
#' * [param_prior]: priors for the maintained effect parameter `k0` and the
#'   decay parameter `k1`.
#' * [bcm_prior_sensitivity()]: fast sensitivity analysis over `k0` and `k1`
#'   priors.
#' * [simulate_bcm_data()]: simulate data from the causal model.
#'
#' @name bcmref-package
#' @aliases bcmref
#' @useDynLib bcmref, .registration = TRUE
#' @import methods
#' @import Rcpp
#' @importFrom rstan sampling
#' @importFrom rstantools rstan_config
#' @importFrom RcppParallel RcppParallelLibs
#' @references
#' Stan Development Team. RStan: the R interface to Stan. https://mc-stan.org
"_PACKAGE"
