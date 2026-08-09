test_that("fixed-dimension update functions preserve valid state structure", {
  dat <- test_small_data(seed = 140)
  hyp <- bscsm_priors(K_max = 3)
  st <- test_state(dat, seed = 240)

  set.seed(340)
  st <- update_beta(dat, st, hyp, temperature = 1)
  expect_valid_state(st, dat)

  st <- update_alpha(dat, st, hyp, temperature = 1)
  expect_valid_state(st, dat)

  st <- update_v(dat, st, hyp, temperature = 1)
  expect_valid_state(st, dat)

  st <- update_lambda(dat, st, hyp, temperature = 1)
  expect_valid_state(st, dat)
  expect_gt(st$lambda, 0)

  st <- update_gamma(dat, st, hyp, temperature = 1)
  expect_valid_state(st, dat)
  expect_gt(st$gamma, 0)

  st <- update_tau2(dat, st, hyp, temperature = 1)
  expect_gt(st$tau2, 0)

  st <- update_tau_beta(dat, st, hyp, temperature = 1)
  expect_gt(st$tau_beta, 0)
})

test_that("update_parameters returns finite positive scale parameters", {
  dat <- test_small_data(seed = 141)
  hyp <- bscsm_priors(K_max = 3)
  st <- test_state(dat, seed = 241)

  set.seed(341)
  out <- update_parameters(dat, st, hyp, temperature = 1)

  expect_valid_state(out, dat)
  expect_true(all(is.finite(out$alpha)))
  expect_true(all(is.finite(out$beta)))
  expect_gt(out$lambda, 0)
  expect_gt(out$gamma, 0)
  expect_gt(out$tau2, 0)
  expect_gt(out$tau_beta, 0)
})

test_that("frailty update retains the ICAR sum-to-zero constraint", {
  dat <- test_small_data(seed = 142)
  hyp <- bscsm_priors(K_max = 3)
  st <- test_state(dat, seed = 242)

  set.seed(342)
  for (i in 1:5) {
    st <- update_v(dat, st, hyp, temperature = 1)
    expect_equal(mean(st$v), 0, tolerance = 1e-8)
  }
})
