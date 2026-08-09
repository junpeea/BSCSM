# Shared lightweight fixtures for BSCSM package tests.
#
# Keep these deliberately small so `devtools::test()` remains fast.
# The full 5 x 5 manuscript simulation is checked separately in
# test-simulation.R.

test_small_config <- function(
    seed = 101L,
    K = 2L,
    centers = c(1L, 9L),
    beta = c(-0.5, 0.75),
    n_per_area = 6L
) {
  list(
    scenario = 99L,
    nx = 3L,
    ny = 3L,
    m = 9L,
    n_i = rep(as.integer(n_per_area), 9L),
    K = as.integer(K),
    centers = as.integer(centers),
    beta = as.numeric(beta),
    alpha = c(0.25, -0.25),
    lambda = 0.7,
    gamma = 1.3,
    tau2 = 0.08,
    censor_rate = 0.15,
    seed = as.integer(seed)
  )
}

test_small_data <- function(
    seed = 101L
) {

  cfg <- list(

    # Small 3 x 3 spatial grid for unit tests
    nx = 3L,
    ny = 3L,

    # Four subjects per area:
    # N = 9 * 4 = 36
    n_per_area = 4L,

    # Valid center for a 3 x 3 grid
    centers = 5L,

    # Single true coefficient
    beta = 1,

    # Keep two adjustment covariates
    alpha = c(
      0.5,
      -0.5
    ),

    lambda = 0.5,
    gamma = 1.5,
    tau2 = 0.10,
    censor_rate = 0.10
  )

  sim <- simulate_bscsm(
    scenario = 1L,
    seed = seed,
    config = cfg,
    enforce_contiguity = TRUE
  )

  sim$bscsm_data
}

test_single_cluster_data <- function(
    seed = 102L
) {

  cfg <- list(
    nx = 3L,
    ny = 3L,
    n_per_area = 4L,
    centers = 5L,
    beta = 1,
    alpha = c(
      0.5,
      -0.5
    ),
    lambda = 0.5,
    gamma = 1.5,
    tau2 = 0.10,
    censor_rate = 0.10
  )

  sim <- simulate_bscsm(
    scenario = 1L,
    seed = seed,
    config = cfg,
    enforce_contiguity = TRUE
  )

  sim$bscsm_data
}

test_state <- function(data = test_small_data(), seed = 201L, K = 2L) {
  centers <- if (K == 1L) 5L else c(1L, 9L)[seq_len(K)]
  init_state(
    data = data,
    K = K,
    centers = centers,
    seed = seed
  )
}

test_short_fit <- function(
    data = test_small_data(),
    seed = 301L,
    n_chains = 1L,
    temperatures = 1
) {
  fit_bscsm(
    data = data,
    n_iter = 30L,
    burn = 10L,
    thin = 5L,
    n_chains = n_chains,
    parallel_chains = 1L,
    K_init = 1L,
    centers_init = 5L,
    K_max = 3L,
    temperatures = temperatures,
    swap_every = 5L,
    seed = seed,
    verbose = FALSE
  )
}

expect_valid_state <- function(state, data) {
  expect_type(state, "list")
  expect_true(state$K >= 1L)
  expect_length(state$centers, state$K)
  expect_length(state$beta, state$K)
  expect_length(state$k_of_i, data$m)
  expect_length(state$v, data$m)
  expect_length(state$ll_i, data$m)
  expect_true(is.finite(state$loglik))
  expect_equal(sum(state$ll_i), state$loglik, tolerance = 1e-8)
  expect_equal(mean(state$v), 0, tolerance = 1e-8)
  expect_true(all(state$k_of_i >= 1L))
  expect_true(all(state$k_of_i <= state$K))
  invisible(state)
}
