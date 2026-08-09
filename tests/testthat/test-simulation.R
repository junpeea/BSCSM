test_that("public simulation scenarios reproduce the final manuscript design", {
  s1 <- bscsm_scenario(1)
  s2 <- bscsm_scenario(2)
  s3 <- bscsm_scenario(3)

  for (s in list(s1, s2, s3)) {
    expect_equal(s$nx, 5L)
    expect_equal(s$ny, 5L)
    expect_equal(s$m, 25L)
    expect_equal(sum(s$n_i), 2000L)
    expect_equal(s$alpha, c(0.5, -0.5))
    expect_equal(s$lambda, 0.5)
    expect_equal(s$gamma, 1.5)
    expect_equal(s$tau2, 0.10)
  }

  expect_equal(s1$K, 1L)
  expect_equal(s1$centers, 13L)
  expect_equal(s1$beta, 1)

  expect_equal(s2$K, 2L)
  expect_equal(s2$centers, c(3L, 23L))
  expect_equal(s2$beta, c(-1, 1))

  expect_equal(s3$K, 3L)
  expect_equal(s3$centers, c(3L, 13L, 23L))
  expect_equal(s3$beta, c(-1, 1, 2))
})

test_that("simulate_bscsm returns the sampler-ready data structure", {
  dat <- test_small_data(seed = 170)

  expect_s3_class(dat, "bscsm_data")
  expect_equal(dat$m, 9L)
  expect_equal(dat$N, sum(dat$n_i))
  expect_equal(dat$p, 2L)
  expect_length(dat$x, dat$m)
  expect_length(dat$Z, dat$m)
  expect_length(dat$t, dat$m)
  expect_length(dat$delta, dat$m)
  expect_length(dat$logt, dat$m)

  expect_equal(dim(dat$W), c(9L, 9L))
  expect_equal(dim(dat$C), c(9L, 9L))
  expect_equal(dim(dat$D_all), c(9L, 9L))

  expect_length(dat$k_of_i_true, 9L)
  expect_length(dat$beta_true_i, 9L)
  expect_length(dat$v_true, 9L)
  expect_equal(mean(dat$v_true), 0, tolerance = 1e-8)
  expect_true(all(unlist(dat$t, use.names = FALSE) > 0))
  expect_true(all(unlist(dat$delta, use.names = FALSE) %in% c(0, 1)))
})

test_that("simulation is reproducible", {
  a <- test_small_data(seed = 171)
  b <- test_small_data(seed = 171)

  expect_equal(a$t, b$t)
  expect_equal(a$delta, b$delta)
  expect_equal(a$x, b$x)
  expect_equal(a$Z, b$Z)
  expect_equal(a$v_true, b$v_true)
})

test_that("bscsm_data converts to a subject-level data frame", {
  dat <- test_small_data(seed = 172)
  df <- as.data.frame(dat)

  expect_s3_class(df, "data.frame")
  expect_equal(nrow(df), dat$N)
  expect_true(all(c("location", "time", "event", "x", "z1", "z2") %in% names(df)))
  expect_equal(length(unique(df$location)), dat$m)
})
