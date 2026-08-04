# This file is part of the standard setup for testthat.
# It is recommended that you do not modify it.
#
# Where should you do additional test configuration?
# Learn more about the roles of various files in:
# * https://r-pkgs.org/testing-design.html#sec-tests-files-overview
# * https://testthat.r-lib.org/articles/special-files.html

library(testthat)
library(BSCSM)

test_check("BSCSM")

test_that("fit_bscsm rejects invalid burn-in", {

  expect_error(
    fit_bscsm(
      formula = survival::Surv(time, status) ~ x,
      data = example_data,
      area = "area",
      adjacency = W,
      varying = "x",
      n_iter = 100,
      burn = 100
    ),
    "`burn` must be smaller than `n_iter`"
  )
})

test_that("adjacency matrix must be symmetric", {

  W_bad <- matrix(
    c(0, 1, 0, 0),
    nrow = 2
  )

  expect_error(
    validate_bscsm_inputs(
      formula = survival::Surv(time, status) ~ x,
      data = example_data,
      area = "area",
      adjacency = W_bad,
      varying = "x",
      n_chains = 1,
      n_iter = 100,
      burn = 50,
      thin = 1
    ),
    "must be symmetric"
  )
})

test_that("every spatial area is assigned to one cluster", {

  z <- assign_to_centers_vec(
    D_all = D_all,
    centers_idx = c(1, 5)
  )

  expect_length(z, nrow(D_all))
  expect_true(all(z %in% c(1L, 2L)))
})

test_that("spatial frailties are centered", {

  v <- row_center(rnorm(10))

  expect_equal(mean(v), 0, tolerance = 1e-12)
})

test_that("log likelihood is finite for valid state", {

  value <- loglik_all(data = model_data, state = state)

  expect_length(value, 1L)
  expect_true(is.finite(value))
})

test_that("simulation is reproducible", {

  x1 <- simulate_bscsm(seed = 123, ...)
  x2 <- simulate_bscsm(seed = 123, ...)

  expect_equal(x1, x2)
})
