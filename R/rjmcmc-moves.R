#' Birth move for a new spatial center
#' @keywords internal
propose_birth <- function(data, state, hyper, temperature = 1) {
  state$tried$birth <- state$tried$birth + 1L
  if (state$K >= hyper$K_max) return(state)

  candidates <- setdiff(seq_len(data$m), state$centers)
  if (!length(candidates)) return(state)

  new_center <- sample(candidates, 1L)
  prop <- state
  prop$K <- state$K + 1L
  prop$centers <- c(state$centers, new_center)
  prop <- resize_beta_birth(prop, value = stats::rnorm(1, 0, 0.5))
  prop <- refresh_partition(data, prop)

  if (!all_clusters_connected(data, prop)) return(state)
  prop <- recompute_ll_cache(data, prop)

  q_forward <- -log(length(candidates))
  q_reverse <- -log(prop$K)

  logr <- logpost_bscsm(data, prop, hyper, temperature) -
    logpost_bscsm(data, state, hyper, temperature) +
    q_reverse - q_forward

  if (is.finite(logr) && log(stats::runif(1)) < logr) {
    prop$accept$birth <- prop$accept$birth + 1L
    return(prop)
  }
  state
}

#' Death move removing one spatial center
#' @keywords internal
propose_death <- function(data, state, hyper, temperature = 1) {
  state$tried$death <- state$tried$death + 1L
  if (state$K <= 1L) return(state)

  pos <- sample(seq_len(state$K), 1L)
  prop <- state
  prop$centers <- state$centers[-pos]
  prop$K <- state$K - 1L
  prop <- resize_beta_death(prop, pos)
  prop <- refresh_partition(data, prop)

  if (!all_clusters_connected(data, prop)) return(state)
  prop <- recompute_ll_cache(data, prop)

  reverse_candidates <- setdiff(seq_len(data$m), prop$centers)
  q_forward <- -log(state$K)
  q_reverse <- -log(length(reverse_candidates))

  logr <- logpost_bscsm(data, prop, hyper, temperature) -
    logpost_bscsm(data, state, hyper, temperature) +
    q_reverse - q_forward

  if (is.finite(logr) && log(stats::runif(1)) < logr) {
    prop$accept$death <- prop$accept$death + 1L
    return(prop)
  }
  state
}

#' Local center-shift move
#' @keywords internal

propose_shift <- function(
    data,
    state,
    hyper,
    temperature = 1
) {

  # ------------------------------------------------------------
  # 1. Record attempted shift move
  # ------------------------------------------------------------

  state$tried$shift <- state$tried$shift + 1L

  # ------------------------------------------------------------
  # 2. Basic state validation
  # ------------------------------------------------------------

  if (
    is.null(state$K) ||
    length(state$K) != 1L ||
    state$K < 1L
  ) {
    return(state)
  }

  if (
    is.null(state$centers) ||
    length(state$centers) != state$K
  ) {
    return(state)
  }

  # A valid state should already have unique centers.
  if (anyDuplicated(state$centers)) {
    stop(
      "Current RJMCMC state contains duplicated centers.",
      call. = FALSE
    )
  }

  # ------------------------------------------------------------
  # 3. Choose one existing center to shift
  # ------------------------------------------------------------

  pos <- sample.int(
    state$K,
    size = 1L
  )

  old_center <- as.integer(
    state$centers[pos]
  )

  other_centers <- as.integer(
    state$centers[-pos]
  )

  # ------------------------------------------------------------
  # 4. Construct valid neighboring proposals
  #
  # The new center must:
  #   - be adjacent to the current center;
  #   - not already be occupied by another cluster center;
  #   - not equal the current center.
  # ------------------------------------------------------------

  nbrs <- which(
    as.numeric(
      data$W[
        old_center,
        ,
        drop = TRUE
      ]
    ) > 0
  )

  nbrs <- setdiff(
    nbrs,
    other_centers
  )

  nbrs <- setdiff(
    nbrs,
    old_center
  )

  if (!length(nbrs)) {
    return(state)
  }

  # ------------------------------------------------------------
  # 5. Generate proposed center configuration
  # ------------------------------------------------------------

  new_center <- sample(
    nbrs,
    size = 1L
  )

  prop <- state

  prop$centers[pos] <- as.integer(
    new_center
  )

  # Defensive safeguard:
  # never pass duplicated centers to refresh_partition().
  if (anyDuplicated(prop$centers)) {
    return(state)
  }

  # ------------------------------------------------------------
  # 6. Refresh induced partition
  # ------------------------------------------------------------

  prop <- refresh_partition(
    data,
    prop
  )

  # ------------------------------------------------------------
  # 7. Check spatial contiguity
  # ------------------------------------------------------------

  if (!all_clusters_connected(
    data,
    prop
  )) {
    return(state)
  }

  # ------------------------------------------------------------
  # 8. Recompute district likelihood cache
  # ------------------------------------------------------------

  prop <- recompute_ll_cache(
    data,
    prop
  )

  # ------------------------------------------------------------
  # 9. Hastings correction
  #
  # The neighbor-based center-shift proposal need not be
  # symmetric because boundary and interior areas can have
  # different numbers of available neighboring centers.
  # ------------------------------------------------------------

  new_center <- as.integer(
    prop$centers[pos]
  )

  # Centers belonging to all other clusters remain unavailable
  # in the reverse move as well.
  reverse_other_centers <- as.integer(
    prop$centers[-pos]
  )

  reverse_nbrs <- which(
    as.numeric(
      data$W[
        new_center,
        ,
        drop = TRUE
      ]
    ) > 0
  )

  reverse_nbrs <- setdiff(
    reverse_nbrs,
    reverse_other_centers
  )

  reverse_nbrs <- setdiff(
    reverse_nbrs,
    new_center
  )

  # Forward proposal probability:
  #
  # q(new | old) = 1 / length(nbrs)
  #
  # The cluster position itself is selected uniformly in both
  # directions, so that term cancels from the Hastings ratio.
  q_forward <- -log(
    length(nbrs)
  )

  # Reverse proposal must be able to return from new_center
  # to old_center.
  if (
    length(reverse_nbrs) > 0L &&
    old_center %in% reverse_nbrs
  ) {

    q_reverse <- -log(
      length(reverse_nbrs)
    )

  } else {

    q_reverse <- -Inf
  }

  # ------------------------------------------------------------
  # 10. Metropolis-Hastings acceptance ratio
  # ------------------------------------------------------------

  log_target_prop <- logpost_bscsm(
    data,
    prop,
    hyper,
    temperature
  )

  log_target_current <- logpost_bscsm(
    data,
    state,
    hyper,
    temperature
  )

  logr <-
    log_target_prop -
    log_target_current +
    q_reverse -
    q_forward

  # ------------------------------------------------------------
  # 11. Accept or reject
  # ------------------------------------------------------------

  if (
    is.finite(logr) &&
    log(stats::runif(1L)) < logr
  ) {

    prop$accept$shift <-
      prop$accept$shift + 1L

    return(prop)
  }

  state
}


#' Draw and execute one RJMCMC clustering move
#' @keywords internal
update_cluster_move <- function(data, state, hyper, temperature = 1) {
  p <- safe_prob(state$move_probs)
  move <- sample(c("birth", "death", "shift"), size = 1L, prob = p)

  switch(
    move,
    birth = propose_birth(data, state, hyper, temperature),
    death = propose_death(data, state, hyper, temperature),
    shift = propose_shift(data, state, hyper, temperature)
  )
}
