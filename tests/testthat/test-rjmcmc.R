test_that("birth move never exceeds K_max", {
  dat <- test_small_data(seed = 150)
  hyp <- bscsm_priors(K_max = 2L)
  st <- init_state(dat, K = 2L, centers = c(1L, 9L), seed = 250)

  out <- propose_birth(dat, st, hyp, temperature = 1)
  expect_equal(out$K, 2L)
  expect_valid_state(out, dat)
})

test_that("death move cannot remove the final cluster", {
  dat <- test_single_cluster_data(seed = 151)
  hyp <- bscsm_priors(K_max = 3L)
  st <- init_state(dat, K = 1L, centers = 5L, seed = 251)

  out <- propose_death(dat, st, hyp, temperature = 1)
  expect_equal(out$K, 1L)
  expect_valid_state(out, dat)
})

test_that("RJMCMC moves preserve dimensional consistency", {
  dat <- test_small_data(seed = 152)
  hyp <- bscsm_priors(K_max = 3L)
  st <- init_state(dat, K = 2L, centers = c(1L, 9L), seed = 252)

  set.seed(352)
  for (i in seq_len(20)) {
    st <- update_cluster_move(dat, st, hyp, temperature = 1)
    expect_valid_state(st, dat)
    expect_length(st$beta, st$K)
    expect_length(st$centers, st$K)
    expect_length(st$tuning$beta_s2, st$K)
    expect_length(st$accept$beta, st$K)
    expect_length(st$tried$beta, st$K)
  }
})

test_that("accepted partitions satisfy spatial contiguity", {
  dat <- test_small_data(seed = 153)
  hyp <- bscsm_priors(K_max = 3L)
  st <- init_state(dat, K = 2L, centers = c(1L, 9L), seed = 253)

  set.seed(353)
  for (i in seq_len(20)) {
    st <- update_cluster_move(dat, st, hyp, temperature = 1)
    expect_true(all_clusters_connected(dat, st))
  }
})
