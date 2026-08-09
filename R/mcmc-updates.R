#' Update cluster-specific beta coefficients
#' @keywords internal
update_beta <- function(data, state, hyper, temperature = 1) {
  for (k in seq_len(state$K)) {
    state$tried$beta[k] <- state$tried$beta[k] + 1L

    old <- state$beta[k]
    prop <- stats::rnorm(1, old, sqrt(state$tuning$beta_s2[k]))
    areas <- state$G[[k]]

    state_prop <- state
    state_prop$beta[k] <- prop
    state_prop <- recompute_ll_cache(data, state_prop, areas)

    old_prior <- stats::dt(old / state$tau_beta, df = hyper$nu_beta, log = TRUE) -
      log(state$tau_beta)
    new_prior <- stats::dt(prop / state$tau_beta, df = hyper$nu_beta, log = TRUE) -
      log(state$tau_beta)

    logr <- (
      sum(state_prop$ll_i[areas]) - sum(state$ll_i[areas]) +
        new_prior - old_prior
    ) / temperature

    if (is.finite(logr) && log(stats::runif(1)) < logr) {
      state <- state_prop
      state$accept$beta[k] <- state$accept$beta[k] + 1L
    }
  }
  state
}

#' Update common regression coefficients
#' @keywords internal
update_alpha <- function(data, state, hyper, temperature = 1) {
  state$tried$alpha <- state$tried$alpha + 1L
  prop <- state
  prop$alpha <- stats::rnorm(length(state$alpha),
                             state$alpha,
                             sqrt(state$tuning$alpha_s2))
  prop <- recompute_ll_cache(data, prop)

  logr <- logpost_bscsm(data, prop, hyper, temperature) -
    logpost_bscsm(data, state, hyper, temperature)

  if (is.finite(logr) && log(stats::runif(1)) < logr) {
    prop$accept$alpha <- prop$accept$alpha + 1L
    return(prop)
  }
  state
}

#' Update ICAR frailty vector with sum-to-zero centering
#' @keywords internal
update_v <- function(data, state, hyper, temperature = 1) {
  state$tried$v <- state$tried$v + 1L
  prop <- state
  prop$v <- center_zero(
    state$v + stats::rnorm(data$m, 0, sqrt(state$tuning$v_s2))
  )
  prop <- recompute_ll_cache(data, prop)

  logr <- logpost_bscsm(data, prop, hyper, temperature) -
    logpost_bscsm(data, state, hyper, temperature)

  if (is.finite(logr) && log(stats::runif(1)) < logr) {
    prop$accept$v <- prop$accept$v + 1L
    return(prop)
  }
  state
}

#' Gibbs update for Weibull scale
#' @keywords internal
update_lambda <- function(data, state, hyper, temperature = 1) {
  events <- sum(unlist(data$delta, use.names = FALSE))
  denom <- 0

  for (i in seq_len(data$m)) {
    eta <- as.numeric(
      data$x[[i]] * state$beta[state$k_of_i[i]] +
        data$Z[[i]] %*% state$alpha +
        state$v[i]
    )
    denom <- denom + sum(state$tpow[[i]] * safe_exp(eta))
  }

  # Conditional under power-posterior tempering.
  shape <- 1 + (hyper$a_lambda + events - 1) / temperature
  rate <- (hyper$b_lambda + denom) / temperature

  state$lambda <- stats::rgamma(1, shape = shape, rate = rate)
  recompute_ll_cache(data, state)
}

#' Update Weibull shape on log scale
#' @keywords internal
update_gamma <- function(data, state, hyper, temperature = 1) {
  state$tried$gamma <- state$tried$gamma + 1L

  log_old <- log(state$gamma)
  log_new <- stats::rnorm(1, log_old, sqrt(state$tuning$gamma_s2))

  prop <- state
  prop$gamma <- exp(log_new)
  prop$tpow <- lapply(data$logt, function(lt) exp(prop$gamma * lt))
  prop <- recompute_ll_cache(data, prop)

  logr <- logpost_bscsm(data, prop, hyper, temperature) -
    logpost_bscsm(data, state, hyper, temperature) +
    log_new - log_old

  if (is.finite(logr) && log(stats::runif(1)) < logr) {
    prop$accept$gamma <- prop$accept$gamma + 1L
    return(prop)
  }
  state
}

#' Gibbs update for ICAR variance
#' @keywords internal
update_tau2 <- function(data, state, hyper, temperature = 1) {
  rank_C <- nrow(data$C) - 1L
  quad <- as.numeric(crossprod(state$v, data$C %*% state$v))

  shape <- 1 + (hyper$a_tau + rank_C / 2 - 1) / temperature
  rate <- (hyper$b_tau + 0.5 * quad) / temperature

  state$tau2 <- 1 / stats::rgamma(1, shape = shape, rate = rate)
  state
}

#' Update beta scale parameter
#' @keywords internal
update_tau_beta <- function(data, state, hyper, temperature = 1) {
  state$tried$tau_beta <- state$tried$tau_beta + 1L

  log_old <- log(state$tau_beta)
  log_new <- stats::rnorm(1, log_old, sqrt(state$tuning$tau_beta_s2))

  prop <- state
  prop$tau_beta <- exp(log_new)

  logr <- logpost_bscsm(data, prop, hyper, temperature) -
    logpost_bscsm(data, state, hyper, temperature) +
    log_new - log_old

  if (is.finite(logr) && log(stats::runif(1)) < logr) {
    prop$accept$tau_beta <- prop$accept$tau_beta + 1L
    return(prop)
  }
  state
}

#' One fixed-dimension parameter sweep
#' @keywords internal
update_parameters <- function(data, state, hyper, temperature = 1) {
  state <- update_beta(data, state, hyper, temperature)
  state <- update_alpha(data, state, hyper, temperature)
  state <- update_v(data, state, hyper, temperature)
  state <- update_lambda(data, state, hyper, temperature)
  state <- update_gamma(data, state, hyper, temperature)
  state <- update_tau2(data, state, hyper, temperature)
  state <- update_tau_beta(data, state, hyper, temperature)
  state
}
