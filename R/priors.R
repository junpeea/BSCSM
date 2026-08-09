#' BSCSM Prior Specification
#'
#' Constructs prior hyperparameters for fitting a Bayesian Spatially
#' Clustered Survival Model.
#'
#' @param D_alpha Prior covariance or scale matrix for the global
#'   regression coefficients.
#' @param a_lambda Shape hyperparameter for the Weibull rate parameter.
#' @param b_lambda Rate hyperparameter for the Weibull rate parameter.
#' @param a_gamma Shape hyperparameter for the Weibull shape parameter.
#' @param b_gamma Rate hyperparameter for the Weibull shape parameter.
#' @param a_tau Shape hyperparameter for the spatial frailty variance
#'   or precision prior.
#' @param b_tau Rate hyperparameter for the spatial frailty variance
#'   or precision prior.
#' @param nu_beta Degrees-of-freedom hyperparameter for the
#'   cluster-specific coefficient prior.
#' @param nu_tau_beta Degrees-of-freedom hyperparameter for the
#'   cluster-effect scale prior.
#' @param scale_tau_beta Scale hyperparameter governing variability in
#'   cluster-specific coefficients.
#' @param lambda_K Rate parameter for the prior distribution on the
#'   number of clusters.
#' @param K_max Maximum allowable number of spatial clusters.
#'
#' @return A named list of prior hyperparameters.
#' @export
bscsm_priors <- function(
    D_alpha = 100,
    a_lambda = 1,
    b_lambda = 1,
    a_gamma = 1,
    b_gamma = 1,
    a_tau = 1,
    b_tau = 1,
    nu_beta = 2,
    nu_tau_beta = 3,
    scale_tau_beta = 5,
    lambda_K = 1,
    K_max = 5L
) {
  list(
    D_alpha = D_alpha,
    a_lambda = a_lambda,
    b_lambda = b_lambda,
    a_gamma = a_gamma,
    b_gamma = b_gamma,
    a_tau = a_tau,
    b_tau = b_tau,
    nu_beta = nu_beta,
    nu_tau_beta = nu_tau_beta,
    scale_tau_beta = scale_tau_beta,
    lambda_K = lambda_K,
    K_max = as.integer(K_max)
  )
}

#' Log density of a half-t distribution
#' @keywords internal
log_half_t <- function(s, nu, scale) {
  if (!is.finite(s) || s <= 0) return(-Inf)
  log(2) + stats::dt(s / scale, df = nu, log = TRUE) - log(scale)
}

#' Prior on number of clusters
#' @keywords internal
log_prior_K <- function(K, lambda_K = 1, K_max = 5L) {
  K <- as.integer(K)
  if (K < 1L || K > K_max) return(-Inf)
  stats::dpois(K - 1L, lambda = lambda_K, log = TRUE)
}

#' Complete log prior for a BSCSM state
#' @keywords internal
logprior_bscsm <- function(data, state, hyper = bscsm_priors()) {
  lp <- 0

  lp <- lp +
    sum(stats::dnorm(state$alpha, mean = 0, sd = sqrt(hyper$D_alpha), log = TRUE))

  tb <- pmax(state$tau_beta, 1e-8)
  lp <- lp +
    sum(stats::dt(state$beta / tb, df = hyper$nu_beta, log = TRUE) - log(tb))
  lp <- lp + log_half_t(tb, hyper$nu_tau_beta, hyper$scale_tau_beta)

  lp <- lp + stats::dgamma(state$lambda,
                           shape = hyper$a_lambda,
                           rate = hyper$b_lambda,
                           log = TRUE)
  lp <- lp + stats::dgamma(state$gamma,
                           shape = hyper$a_gamma,
                           rate = hyper$b_gamma,
                           log = TRUE)

  rank_C <- nrow(data$C) - 1L
  quad <- as.numeric(crossprod(state$v, data$C %*% state$v))
  lp <- lp +
    (rank_C / 2) * log(1 / state$tau2) -
    0.5 * quad / state$tau2

  # prior on precision = 1/tau2, including Jacobian
  lp <- lp +
    stats::dgamma(1 / state$tau2,
                  shape = hyper$a_tau,
                  rate = hyper$b_tau,
                  log = TRUE) -
    2 * log(state$tau2)

  lp + log_prior_K(state$K, hyper$lambda_K, hyper$K_max)
}
