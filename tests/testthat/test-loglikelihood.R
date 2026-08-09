test_that("district likelihood equals direct Weibull PH calculation", {
  dat <- test_small_data(seed = 120)
  st <- test_state(dat, seed = 220)

  i <- 1L
  k <- st$k_of_i[i]
  beta_i <- st$beta[k]

  eta <- as.numeric(
    dat$x[[i]] * beta_i +
      dat$Z[[i]] %*% st$alpha +
      st$v[i]
  )

  manual <- sum(
    dat$delta[[i]] * (
      log(st$lambda) +
        log(st$gamma) +
        (st$gamma - 1) * dat$logt[[i]] +
        eta
    ) -
      st$lambda * st$tpow[[i]] * exp(eta)
  )

  expect_equal(
    district_loglik_contrib(dat, st, i),
    manual,
    tolerance = 1e-10
  )
})

test_that("cached total likelihood is the sum of district contributions", {
  dat <- test_small_data(seed = 121)
  st <- test_state(dat, seed = 221)

  expected <- sum(vapply(
    seq_len(dat$m),
    function(i) district_loglik_contrib(dat, st, i),
    numeric(1)
  ))

  expect_equal(st$loglik, expected, tolerance = 1e-10)
  expect_equal(sum(st$ll_i), expected, tolerance = 1e-10)
})

test_that("likelihood changes when a cluster coefficient changes", {
  dat <- test_small_data(seed = 122)
  st <- test_state(dat, seed = 222)

  old <- st$loglik
  st$beta[1] <- st$beta[1] + 0.75
  st <- recompute_ll_cache(dat, st)

  expect_true(is.finite(st$loglik))
  expect_false(isTRUE(all.equal(st$loglik, old)))
})

test_that("tempered log posterior scales the complete target", {
  dat <- test_small_data(seed = 123)
  st <- test_state(dat, seed = 223)
  hyp <- bscsm_priors(K_max = 3)

  lp1 <- logpost_bscsm(dat, st, hyp, temperature = 1)
  lp2 <- logpost_bscsm(dat, st, hyp, temperature = 2)

  expect_equal(lp2, lp1 / 2, tolerance = 1e-10)
})
