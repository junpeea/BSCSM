test_that("prepare_bscsm_data reconstructs the simulation data layout", {
  sim <- test_small_data(seed = 180)
  df <- as.data.frame(sim)

  dat <- prepare_bscsm_data(
    time = df$time,
    event = df$event,
    x = df$x,
    Z = as.matrix(df[c("z1", "z2")]),
    location = df$location,
    W = sim$W,
    coords = sim$coords
  )

  expect_s3_class(dat, "bscsm_data")
  expect_equal(dat$m, sim$m)
  expect_equal(dat$N, sim$N)
  expect_equal(dat$p, sim$p)
  expect_equal(dat$n_i, sim$n_i)
  expect_equal(dat$t, sim$t)
  expect_equal(dat$delta, sim$delta)
})

test_that("fit_bscsm returns core posterior components", {
  dat <- test_small_data(seed = 181)
  fit <- test_short_fit(dat, seed = 381)

  expect_s3_class(fit, "bscsm_fit")
  expect_true(length(fit$K) > 0L)
  expect_equal(nrow(fit$beta_loc), length(fit$K))
  expect_equal(ncol(fit$beta_loc), dat$m)
  expect_equal(nrow(fit$v), length(fit$K))
  expect_equal(ncol(fit$v), dat$m)
  expect_equal(nrow(fit$alpha), length(fit$K))
  expect_equal(ncol(fit$alpha), dat$p)

  expect_true(fit$K_mode >= 1L)
  expect_true(fit$K_mode <= 3L)
  expect_equal(dim(fit$posterior_similarity), c(dat$m, dat$m))
  expect_equal(nrow(fit$beta_summary), dat$m)
  expect_gt(fit$runtime_seconds, 0)
})

test_that("convenience bscsm interface fits subject-level vectors", {
  sim <- test_small_data(seed = 182)
  df <- as.data.frame(sim)

  fit <- bscsm(
    time = df$time,
    event = df$event,
    x = df$x,
    Z = as.matrix(df[c("z1", "z2")]),
    location = df$location,
    W = sim$W,
    coords = sim$coords,
    n_iter = 20L,
    burn = 5L,
    thin = 5L,
    n_chains = 1L,
    K_init = 1L,
    centers_init = 5L,
    K_max = 3L,
    temperatures = 1,
    seed = 382L,
    verbose = FALSE
  )

  expect_s3_class(fit, "bscsm_fit")
  expect_equal(fit$data_info$N, sim$N)
  expect_equal(fit$data_info$m, sim$m)
})

test_that("fit_bscsm records requested MCMC configuration", {
  dat <- test_small_data(seed = 183)
  fit <- fit_bscsm(
    data = dat,
    n_iter = 25L,
    burn = 5L,
    thin = 5L,
    n_chains = 1L,
    parallel_chains = 1L,
    K_init = 1L,
    centers_init = 5L,
    K_max = 3L,
    temperatures = c(1, 1.5),
    swap_every = 5L,
    seed = 383L,
    verbose = FALSE
  )

  expect_equal(fit$mcmc$n_iter, 25L)
  expect_equal(fit$mcmc$burn, 5L)
  expect_equal(fit$mcmc$thin, 5L)
  expect_equal(fit$mcmc$n_chains, 1L)
  expect_equal(fit$mcmc$temperatures, c(1, 1.5))
  expect_equal(fit$mcmc$swap_every, 5L)
  expect_equal(fit$mcmc$seed, 383L)
})

test_that("fit_bscsm combines multiple independent chains and reports R-hat", {
  skip_if_not_installed("posterior")

  dat <- test_small_data(seed = 184)
  fit <- fit_bscsm(
    data = dat,
    n_iter = 20L,
    burn = 5L,
    thin = 5L,
    n_chains = 2L,
    parallel_chains = 1L,
    K_init = 1L,
    centers_init = 5L,
    K_max = 3L,
    temperatures = 1,
    seed = 384L,
    verbose = FALSE
  )

  expect_s3_class(fit, "bscsm_fit")
  expect_length(fit$chains, 2L)
  expect_equal(fit$mcmc$n_chains, 2L)
  expect_true(is.data.frame(fit$multichain_diagnostics))
  expect_true(all(c("parameter", "rhat", "ess_bulk", "ess_tail") %in%
                    names(fit$multichain_diagnostics)))
  expect_true(all(fit$multichain_diagnostics$rhat > 0, na.rm = TRUE))
})

test_that("fit_bscsm rejects invalid burn-in", {

  dat <- test_small_data(
    seed = 101
  )

  expect_error(
    fit_bscsm(
      data = dat,
      n_iter = 100,
      burn = 100
    ),
    "`burn` must satisfy 0 <= burn < n_iter."
  )
})

