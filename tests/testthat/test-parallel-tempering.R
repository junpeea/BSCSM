test_that("default temperature ladder matches the manuscript implementation", {
  expect_equal(
    bscsm_temperatures(),
    c(1, 1.5, 2, 3, 4, 5, 7, 10, 15, 20)
  )
})

test_that("swap operation only exchanges complete states", {
  dat <- test_small_data(seed = 160)
  hyp <- bscsm_priors(K_max = 3L)

  a <- init_state(dat, K = 1L, centers = 5L, seed = 260)
  b <- init_state(dat, K = 2L, centers = c(1L, 9L), seed = 261)

  states <- list(a, b)
  set.seed(360)
  sw <- attempt_temperature_swap(
    states = states,
    temperatures = c(1, 2),
    a = 1L,
    data = dat,
    hyper = hyp
  )

  expect_type(sw, "list")
  expect_type(sw$accepted, "logical")
  expect_length(sw$pair, 2L)
  expect_true(is.finite(sw$log_ratio))

  # Whether accepted or rejected, both resulting states must remain coherent.
  expect_valid_state(sw$states[[1]], dat)
  expect_valid_state(sw$states[[2]], dat)
})

test_that("short PT run stores only target-temperature posterior draws", {
  dat <- test_small_data(seed = 161)

  fit <- run_rjmcmc_pt(
    data = dat,
    n_iter = 25L,
    burn = 5L,
    thin = 5L,
    K_init = 1L,
    centers_init = 5L,
    temperatures = c(1, 1.5),
    swap_every = 5L,
    seed = 361L,
    hyper = bscsm_priors(K_max = 3L),
    verbose = FALSE
  )

  expect_s3_class(fit, "bscsm_fit")
  expect_length(fit$K, 4L)
  expect_equal(nrow(fit$beta_loc), 4L)
  expect_equal(nrow(fit$v), 4L)
  expect_equal(attr(fit, "temperatures"), c(1, 1.5))
  expect_equal(attr(fit, "swap_every"), 5L)

  sw <- bscsm_swap_diagnostics(fit)
  expect_equal(nrow(sw), 1L)
  expect_equal(sw$lower_temperature, 1)
  expect_equal(sw$upper_temperature, 1.5)
})
