#' Choose spatially separated initial centers
#'
#' @param data BSCSM data object containing `D_all`.
#' @param K Number of centers.
#' @param candidate_ids Optional candidate area indices.
#' @return Integer vector of center indices.
#' @export
choose_spread_centers <- function(data, K = 3L, candidate_ids = seq_len(data$m)) {
  K <- as.integer(K)
  candidate_ids <- unique(as.integer(candidate_ids))
  if (length(candidate_ids) < K) stop("Not enough candidate centers.", call. = FALSE)

  selected <- candidate_ids[1L]
  while (length(selected) < K) {
    remaining <- setdiff(candidate_ids, selected)
    dmin <- vapply(
      remaining,
      function(i) min(data$D_all[i, selected, drop = TRUE]),
      numeric(1)
    )
    selected <- c(selected, remaining[which.max(dmin)])
  }
  selected
}

#' Initialize a BSCSM MCMC state
#'
#' @param data BSCSM data object.
#' @param K Initial number of clusters.
#' @param centers Initial cluster centers.
#' @param seed RNG seed.
#' @param move_probs Named vector/list with birth, death, shift probabilities.
#' @return Internal MCMC state.
#' @keywords internal
init_state <- function(
    data,
    K = 3L,
    centers = NULL,
    seed = 1L,
    move_probs = c(birth = 0.20, death = 0.30, shift = 0.50)
) {
  validate_bscsm_data(data)
  set_bscsm_seed(seed)

  K <- as.integer(K)
  centers <- centers %||% choose_spread_centers(data, K)
  centers <- as.integer(centers)

  if (length(centers) != K) stop("`length(centers)` must equal `K`.", call. = FALSE)
  if (anyDuplicated(centers)) stop("Initial centers must be unique.", call. = FALSE)

  move_probs <- safe_prob(move_probs)
  names(move_probs) <- c("birth", "death", "shift")

  state <- list(
    K = K,
    centers = centers,
    beta = rep(0, K),
    alpha = rep(0, data$p),
    lambda = 0.5,
    gamma = 1.5,
    v = rep(0, data$m),
    tau2 = 0.10,
    tau_beta = 2.5,
    tpow = lapply(data$logt, function(lt) exp(1.5 * lt)),
    ll_i = rep(NA_real_, data$m),
    loglik = NA_real_,
    move_probs = move_probs,
    tuning = list(
      beta_s2 = rep(0.20, K),
      alpha_s2 = 0.05,
      gamma_s2 = 0.02,
      v_s2 = 0.05,
      tau_beta_s2 = 0.05
    ),
    accept = list(
      beta = rep(0, K), alpha = 0L, v = 0L, gamma = 0L,
      birth = 0L, death = 0L, shift = 0L, tau_beta = 0L
    ),
    tried = list(
      beta = rep(0, K), alpha = 0L, v = 0L, gamma = 0L,
      birth = 0L, death = 0L, shift = 0L, tau_beta = 0L
    )
  )

  state <- refresh_partition(data, state)
  if (!all_clusters_connected(data, state)) {
    stop("Initial partition violates cluster contiguity.", call. = FALSE)
  }
  recompute_ll_cache(data, state)
}

#' Add a beta slot after a birth move
#' @keywords internal
resize_beta_birth <- function(state, value = 0) {
  state$beta <- c(state$beta, value)
  state$tuning$beta_s2 <- c(state$tuning$beta_s2, 0.20)
  state$accept$beta <- c(state$accept$beta, 0L)
  state$tried$beta <- c(state$tried$beta, 0L)
  state
}

#' Remove a beta slot after a death move
#' @keywords internal
resize_beta_death <- function(state, pos) {
  state$beta <- state$beta[-pos]
  state$tuning$beta_s2 <- state$tuning$beta_s2[-pos]
  state$accept$beta <- state$accept$beta[-pos]
  state$tried$beta <- state$tried$beta[-pos]
  state
}
