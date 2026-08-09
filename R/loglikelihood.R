#' District-level Weibull proportional-hazards log likelihood
#' @keywords internal
district_loglik_contrib <- function(
    data,
    state,
    i,
    k_override = NULL,
    beta_override = NULL
) {
  k <- k_override %||% state$k_of_i[i]
  beta_i <- beta_override %||% state$beta[k]

  eta <- as.numeric(
    data$x[[i]] * beta_i +
      data$Z[[i]] %*% state$alpha +
      state$v[i]
  )

  sum(
    data$delta[[i]] *
      (
        log(state$lambda) +
          log(state$gamma) +
          (state$gamma - 1) * data$logt[[i]] +
          eta
      ) -
      state$lambda * state$tpow[[i]] * safe_exp(eta)
  )
}

#' Recompute cached district likelihood contributions
#' @keywords internal
recompute_ll_cache <- function(data, state, districts = NULL) {
  districts <- districts %||% seq_len(data$m)

  for (i in districts) {
    state$ll_i[i] <- district_loglik_contrib(data, state, i)
  }

  state$loglik <- sum(state$ll_i)
  state
}

#' Return cached total log likelihood
#' @keywords internal
loglik_bscsm <- function(data, state) {
  if (is.null(state$loglik) || !is.finite(state$loglik)) {
    state <- recompute_ll_cache(data, state)
  }
  state$loglik
}

#' Tempered log posterior
#' @keywords internal
logpost_bscsm <- function(data, state, hyper = bscsm_priors(), temperature = 1) {
  temperature <- as.numeric(temperature)
  if (!is.finite(temperature) || temperature < 1) {
    stop("`temperature` must be finite and >= 1.", call. = FALSE)
  }
  (loglik_bscsm(data, state) + logprior_bscsm(data, state, hyper)) / temperature
}
