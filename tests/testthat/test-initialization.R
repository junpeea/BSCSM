test_that("choose_spread_centers returns unique valid centers", {
  dat <- test_small_data(seed = 130)
  c0 <- choose_spread_centers(dat, K = 3L)

  expect_length(c0, 3L)
  expect_equal(length(unique(c0)), 3L)
  expect_true(all(c0 >= 1L & c0 <= dat$m))
})

test_that("init_state constructs a coherent cached state", {
  dat <- test_small_data(seed = 131)
  st <- init_state(dat, K = 2L, centers = c(1L, 9L), seed = 231)

  expect_valid_state(st, dat)
  expect_equal(st$K, 2L)
  expect_equal(st$centers, c(1L, 9L))
  expect_length(st$G, 2L)
  expect_equal(sort(unlist(st$G, use.names = FALSE)), seq_len(dat$m))
})

test_that("initialization is reproducible for the same seed", {
  dat <- test_small_data(seed = 132)

  a <- init_state(dat, K = 2L, centers = c(1L, 9L), seed = 232)
  b <- init_state(dat, K = 2L, centers = c(1L, 9L), seed = 232)

  expect_equal(a$beta, b$beta)
  expect_equal(a$v, b$v)
  expect_equal(a$loglik, b$loglik)
})

test_that("invalid centers are rejected", {
  dat <- test_small_data(seed = 133)

  expect_error(
    init_state(dat, K = 2L, centers = c(1L, 1L), seed = 233),
    "unique"
  )

  expect_error(
    init_state(dat, K = 2L, centers = 1L, seed = 233),
    "length"
  )
})
