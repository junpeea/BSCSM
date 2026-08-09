test_that("relative-hazard predictions have expected dimensions and range", {
  dat <- test_small_data(seed = 200)
  fit <- test_short_fit(dat, seed = 400)

  nd <- data.frame(
    location = c(1L, 5L, 9L),
    x = c(-1, 0, 1)
  )
  Z <- matrix(0, nrow = 3L, ncol = dat$p)

  draws <- predict_bscsm(
    fit,
    newdata = nd,
    Z = Z,
    type = "relative_hazard",
    summary = FALSE
  )

  expect_equal(dim(draws), c(length(fit$K), 3L))
  expect_true(all(is.finite(draws)))
  expect_true(all(draws > 0))
})

test_that("survival predictions lie between zero and one", {
  dat <- test_small_data(seed = 201)
  fit <- test_short_fit(dat, seed = 401)

  nd <- data.frame(
    location = c(1L, 5L, 9L),
    x = c(0, 0.5, -0.5)
  )
  Z <- matrix(0, nrow = 3L, ncol = dat$p)

  pred <- predict(
    fit,
    newdata = nd,
    Z = Z,
    times = c(0.5, 1, 2),
    type = "survival",
    summary = TRUE
  )

  expect_equal(nrow(pred), 3L)
  expect_true(all(pred$mean >= 0 & pred$mean <= 1))
  expect_true(all(pred$median >= 0 & pred$median <= 1))
  expect_true(all(pred$lower <= pred$median))
  expect_true(all(pred$median <= pred$upper))
})

test_that("prediction validates locations, Z dimensions, and times", {
  dat <- test_small_data(seed = 202)
  fit <- test_short_fit(dat, seed = 402)

  expect_error(
    predict_bscsm(
      fit,
      newdata = data.frame(location = 100L, x = 0),
      Z = matrix(0, 1, dat$p)
    ),
    "location"
  )

  expect_error(
    predict_bscsm(
      fit,
      newdata = data.frame(location = 1L, x = 0),
      Z = matrix(0, 1, dat$p + 1L)
    ),
    "dimensions"
  )

  expect_error(
    predict_bscsm(
      fit,
      newdata = data.frame(location = 1L, x = 0),
      Z = matrix(0, 1, dat$p),
      type = "survival"
    ),
    "times"
  )
})
