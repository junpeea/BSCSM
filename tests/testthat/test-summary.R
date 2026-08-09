test_that("modal_occupied_K uses actually occupied labels", {
  fake <- list(
    k_of_i = list(
      c(1, 1, 1, 1),
      c(1, 1, 1, 1),
      c(1, 1, 2, 2)
    ),
    beta_loc = matrix(0, 3, 4)
  )

  expect_equal(modal_occupied_K(fake), 1L)
})

test_that("posterior similarity matrix is symmetric with unit diagonal", {
  fake <- list(
    k_of_i = list(
      c(1, 1, 2, 2),
      c(1, 1, 2, 2),
      c(1, 2, 2, 2)
    ),
    beta_loc = matrix(0, 3, 4)
  )

  S <- similarity_matrix(fake, m = 4L)
  expect_equal(S, t(S))
  expect_equal(diag(S), rep(1, 4))
  expect_true(all(S >= 0 & S <= 1))
})

test_that("Dahl partition selects one of the observed partitions", {
  fake <- list(
    k_of_i = list(
      c(1, 1, 2, 2),
      c(1, 1, 2, 2),
      c(1, 2, 2, 2)
    ),
    beta_loc = matrix(0, 3, 4)
  )

  d <- dahl_partition(fake, K = 2L)
  expect_true(d$draw %in% 1:3)
  expect_length(d$labels, 4L)
  expect_equal(dim(d$S), c(4L, 4L))
})

test_that("partition comparison ignores label permutations", {
  a <- c(1, 1, 2, 2, 3)
  b <- c(7, 7, 4, 4, 9)
  c <- c(7, 4, 4, 4, 9)

  expect_true(same_partition(a, b))
  expect_false(same_partition(a, c))
})

test_that("summary.bscsm_fit returns posterior and diagnostic components", {
  fit <- test_short_fit(test_small_data(seed = 190), seed = 390)
  sm <- summary(fit)

  expect_s3_class(sm, "summary.bscsm_fit")
  expect_true(sm$K_mode >= 1L)
  expect_true(length(sm$K_posterior) >= 1L)
  expect_equal(nrow(sm$beta_location), fit$data_info$m)
  expect_true(is.data.frame(sm$acceptance))
  expect_true(is.numeric(sm$runtime_seconds))
})

test_that("bscsm_beta_summary transforms coefficients to hazard ratios", {
  fit <- test_short_fit(test_small_data(seed = 191), seed = 391)
  tab <- bscsm_beta_summary(fit)

  expect_equal(nrow(tab), fit$data_info$m)
  expect_true(all(tab$hazard_ratio_median > 0))
  expect_equal(tab$hazard_ratio_median, exp(tab$median), tolerance = 1e-12)
})
