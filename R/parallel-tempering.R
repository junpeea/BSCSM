#' Default parallel-tempering temperature ladder
#'
#' @return Numeric temperature vector with target chain first.
#' @export
bscsm_temperatures <- function() {
  c(1, 1.5, 2, 3, 4, 5, 7, 10, 15, 20)
}

#' Un-tempered log posterior used in swap decisions
#' @keywords internal
raw_logpost <- function(data, state, hyper) {
  loglik_bscsm(data, state) + logprior_bscsm(data, state, hyper)
}

#' Attempt a swap between two neighboring temperatures
#'
#' For targets pi(theta)^(1/T), the log swap ratio is
#' (1/T_a - 1/T_b) * (log pi(theta_b) - log pi(theta_a)).
#'
#' @keywords internal
attempt_temperature_swap <- function(states, temperatures, a, data, hyper) {
  b <- a + 1L
  la <- raw_logpost(data, states[[a]], hyper)
  lb <- raw_logpost(data, states[[b]], hyper)

  logr <- (1 / temperatures[a] - 1 / temperatures[b]) * (lb - la)
  accepted <- is.finite(logr) && log(stats::runif(1)) < logr

  if (accepted) {
    tmp <- states[[a]]
    states[[a]] <- states[[b]]
    states[[b]] <- tmp
  }

  list(states = states, accepted = accepted, pair = c(a, b), log_ratio = logr)
}

#' Run one parallel-tempered BSCSM chain
#'
#' @param data BSCSM data object.
#' @param n_iter Total iterations.
#' @param burn Burn-in.
#' @param thin Thinning interval.
#' @param K_init Initial number of clusters.
#' @param centers_init Initial centers.
#' @param temperatures Temperature ladder. Default is the manuscript ladder.
#' @param swap_every Attempt adjacent swaps every this many iterations.
#' @param seed RNG seed.
#' @param hyper Prior settings.
#' @param verbose Print progress.
#' @return Posterior draws from the T=1 chain.
#' @export
run_rjmcmc_pt <- function(
    data,
    n_iter = 5000L,
    burn = 2500L,
    thin = 5L,
    K_init = 3L,
    centers_init = NULL,
    temperatures = bscsm_temperatures(),
    swap_every = 15L,
    seed = 2026L,
    hyper = bscsm_priors(),
    verbose = FALSE
) {
  validate_bscsm_data(data)
  validate_mcmc_control(n_iter, burn, thin)

  temperatures <- as.numeric(temperatures)
  if (!length(temperatures) || temperatures[1] != 1 ||
      any(!is.finite(temperatures)) || any(temperatures < 1) ||
      is.unsorted(temperatures, strictly = FALSE)) {
    stop("`temperatures` must be nondecreasing, finite, >= 1, and start at 1.", call. = FALSE)
  }

  swap_every <- as.integer(swap_every)
  if (swap_every < 1L) stop("`swap_every` must be >= 1.", call. = FALSE)

  set_bscsm_seed(seed)

  states <- lapply(seq_along(temperatures), function(j) {
    init_state(
      data = data,
      K = K_init,
      centers = centers_init,
      seed = seed + 1000L * j
    )
  })

  keep_iter <- seq.int(burn + 1L, n_iter, by = thin)
  n_keep <- length(keep_iter)
  keep_map <- integer(n_iter)
  keep_map[keep_iter] <- seq_len(n_keep)

  out <- list(
    K = integer(n_keep),
    centers = vector("list", n_keep),
    k_of_i = vector("list", n_keep),
    beta = vector("list", n_keep),
    beta_loc = matrix(NA_real_, n_keep, data$m),
    alpha = matrix(NA_real_, n_keep, data$p),
    lambda = numeric(n_keep),
    gamma = numeric(n_keep),
    tau2 = numeric(n_keep),
    tau_beta = numeric(n_keep),
    v = matrix(NA_real_, n_keep, data$m),
    loglik = numeric(n_keep)
  )

  n_pairs <- max(0L, length(temperatures) - 1L)
  swap_tried <- integer(n_pairs)
  swap_accept <- integer(n_pairs)

  for (iter in seq_len(n_iter)) {
    for (j in seq_along(states)) {
      states[[j]] <- update_cluster_move(data, states[[j]], hyper, temperatures[j])
      states[[j]] <- update_parameters(data, states[[j]], hyper, temperatures[j])
    }

    if (n_pairs > 0L && iter %% swap_every == 0L) {
      # Alternating odd/even adjacent pairs reduces swap conflicts.
      start <- if ((iter / swap_every) %% 2L == 1L) 1L else 2L
      if (n_pairs >= start) {

        pair_ids <- seq.int(
          from = start,
          to = n_pairs,
          by = 2L
        )

      } else {

        pair_ids <- integer(0L)
      }

      for (a in pair_ids) {
        sw <- attempt_temperature_swap(states, temperatures, a, data, hyper)
        states <- sw$states
        swap_tried[a] <- swap_tried[a] + 1L
        swap_accept[a] <- swap_accept[a] + as.integer(sw$accepted)
      }
    }

    s <- keep_map[iter]
    if (s > 0L) {
      target <- states[[1L]]
      out$K[s] <- target$K
      out$centers[[s]] <- target$centers
      out$k_of_i[[s]] <- target$k_of_i
      out$beta[[s]] <- target$beta
      out$beta_loc[s, ] <- current_beta_by_location(target, data$m)
      out$alpha[s, ] <- target$alpha
      out$lambda[s] <- target$lambda
      out$gamma[s] <- target$gamma
      out$tau2[s] <- target$tau2
      out$tau_beta[s] <- target$tau_beta
      out$v[s, ] <- target$v
      out$loglik[s] <- target$loglik
    }

    if (isTRUE(verbose) && (iter == 1L || iter %% max(1L, floor(n_iter / 10L)) == 0L)) {
      message(sprintf("PT iteration %d/%d; target K=%d", iter, n_iter, states[[1L]]$K))
    }
  }

  target_state <- states[[1L]]
  attr(out, "accept") <- target_state$accept
  attr(out, "tried") <- target_state$tried
  attr(out, "temperatures") <- temperatures
  attr(out, "swap_every") <- swap_every
  attr(out, "swap_acceptance") <- ifelse(swap_tried > 0, swap_accept / swap_tried, NA_real_)
  class(out) <- c("bscsm_fit", "list")
  out
}
