#' Fit a Bayesian Spatially Clustered Survival Model
#'
#' Fits a Weibull proportional hazards model with spatially clustered
#' coefficients and intrinsic conditional autoregressive frailties.
#'
#' @param formula A survival model formula created with [survival::Surv()].
#' @param data A data frame containing the survival outcome, predictors,
#'   and area identifier.
#' @param area A single character string identifying the area variable.
#' @param adjacency A square spatial adjacency matrix.
#' @param varying A single character string identifying the covariate whose
#'   coefficient may vary across spatial clusters.
#' @param n_chains Number of independent MCMC chains.
#' @param n_iter Total number of MCMC iterations per chain.
#' @param burn Number of initial iterations discarded as burn-in.
#' @param thin Thinning interval.
#' @param parallel_tempering Logical; whether to use parallel tempering.
#' @param temperatures Numeric vector of temperatures.
#' @param swap_every Frequency of swap attempts between neighboring
#'   temperature chains.
#' @param seed Random-number seed.
#' @param control Optional list of advanced sampler settings.
#'
#' @return An object of class `"BSCSM"`.
#'
#' @export
fit_bscsm <- function(
    formula,
    data,
    area,
    adjacency,
    varying,
    n_chains = 3L,
    n_iter = 15000L,
    burn = 5000L,
    thin = 5L,
    parallel_tempering = TRUE,
    temperatures = c(1, 1.5, 2, 3, 4, 5, 7, 10, 15, 20),
    swap_every = 15L,
    seed = 123,
    control = list()) {

  call <- match.call()

  inputs <- validate_bscsm_inputs(
    formula = formula,
    data = data,
    area = area,
    adjacency = adjacency,
    varying = varying,
    n_chains = n_chains,
    n_iter = n_iter,
    burn = burn,
    thin = thin
  )

  model_data <- prepare_bscsm_data(
    formula = formula,
    data = data,
    area = area,
    adjacency = adjacency,
    varying = varying
  )

  fit <- run_bscsm_chains(
    data = model_data,
    n_chains = n_chains,
    n_iter = n_iter,
    burn = burn,
    thin = thin,
    parallel_tempering = parallel_tempering,
    temperatures = temperatures,
    swap_every = swap_every,
    seed = seed,
    control = control
  )

  fit$call <- call
  fit$formula <- formula
  fit$area <- area
  fit$varying <- varying
  fit$n_observations <- nrow(data)
  fit$n_areas <- nrow(adjacency)

  class(fit) <- "BSCSM"

  fit
}
