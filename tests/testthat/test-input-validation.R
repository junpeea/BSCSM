test_that("validate_mcmc_control rejects impossible settings", {

  expect_invisible(
    validate_mcmc_control(
      n_iter = 100,
      burn = 50,
      thin = 5
    )
  )

  expect_error(
    validate_mcmc_control(
      n_iter = 1,
      burn = 0,
      thin = 1
    ),
    "n_iter"
  )

  expect_error(
    validate_mcmc_control(
      n_iter = 100,
      burn = 100,
      thin = 1
    ),
    "burn"
  )

  expect_error(
    validate_mcmc_control(
      n_iter = 100,
      burn = -1,
      thin = 1
    ),
    "burn"
  )

  expect_error(
    validate_mcmc_control(
      n_iter = 100,
      burn = 10,
      thin = 0
    ),
    "thin"
  )
})


test_that("prepare_bscsm_data rejects malformed subject-level inputs", {

  dat <- test_small_data(
    seed = 110
  )

  df <- as.data.frame(
    dat
  )

  Z <- as.matrix(
    df[, c("z1", "z2"), drop = FALSE]
  )

  # ----------------------------------------------------------
  # Unequal subject-level lengths
  # ----------------------------------------------------------

  expect_error(
    prepare_bscsm_data(
      time = c(
        df$time,
        1
      ),
      event = df$event,
      x = df$x,
      Z = Z,
      location = df$location,
      W = dat$W,
      coords = dat$coords
    ),
    "equal lengths"
  )

  # ----------------------------------------------------------
  # Invalid survival time
  # ----------------------------------------------------------

  bad_time <- df$time
  bad_time[1] <- 0

  expect_error(
    prepare_bscsm_data(
      time = bad_time,
      event = df$event,
      x = df$x,
      Z = Z,
      location = df$location,
      W = dat$W,
      coords = dat$coords
    ),
    "time"
  )

  # ----------------------------------------------------------
  # Invalid event indicator
  # ----------------------------------------------------------

  bad_event <- df$event
  bad_event[1] <- 2L

  expect_error(
    prepare_bscsm_data(
      time = df$time,
      event = bad_event,
      x = df$x,
      Z = Z,
      location = df$location,
      W = dat$W,
      coords = dat$coords
    ),
    "event"
  )

  # ----------------------------------------------------------
  # Non-finite varying covariate
  # ----------------------------------------------------------

  bad_x <- df$x
  bad_x[1] <- NA_real_

  expect_error(
    prepare_bscsm_data(
      time = df$time,
      event = df$event,
      x = bad_x,
      Z = Z,
      location = df$location,
      W = dat$W,
      coords = dat$coords
    ),
    "`x` must be finite"
  )

  # ----------------------------------------------------------
  # Incorrect Z dimensions
  # ----------------------------------------------------------

  expect_error(
    prepare_bscsm_data(
      time = df$time,
      event = df$event,
      x = df$x,
      Z = Z[-1, , drop = FALSE],
      location = df$location,
      W = dat$W,
      coords = dat$coords
    ),
    "`Z` must have one row per observation"
  )
})


test_that("prepare_bscsm_data checks spatial dimensions", {

  dat <- test_small_data(
    seed = 111
  )

  df <- as.data.frame(
    dat
  )

  Z <- as.matrix(
    df[, c("z1", "z2"), drop = FALSE]
  )

  # ----------------------------------------------------------
  # Wrong W dimensions
  # ----------------------------------------------------------

  expect_error(
    prepare_bscsm_data(
      time = df$time,
      event = df$event,
      x = df$x,
      Z = Z,
      location = df$location,
      W = diag(8),
      coords = dat$coords
    ),
    "dimensions"
  )

  # ----------------------------------------------------------
  # Neither coords nor D_all supplied
  # ----------------------------------------------------------

  expect_error(
    prepare_bscsm_data(
      time = df$time,
      event = df$event,
      x = df$x,
      Z = Z,
      location = df$location,
      W = dat$W,
      coords = NULL,
      D_all = NULL
    ),
    "coords"
  )

  # ----------------------------------------------------------
  # Wrong coordinate dimensions
  # ----------------------------------------------------------

  expect_error(
    prepare_bscsm_data(
      time = df$time,
      event = df$event,
      x = df$x,
      Z = Z,
      location = df$location,
      W = dat$W,
      coords = dat$coords[-1, , drop = FALSE]
    ),
    "coords"
  )

  # ----------------------------------------------------------
  # Wrong D_all dimensions
  # ----------------------------------------------------------

  expect_error(
    prepare_bscsm_data(
      time = df$time,
      event = df$event,
      x = df$x,
      Z = Z,
      location = df$location,
      W = dat$W,
      coords = NULL,
      D_all = matrix(
        0,
        nrow = 8,
        ncol = 8
      )
    ),
    "D_all"
  )
})


test_that("adjacency matrix must be symmetric", {

  dat <- test_small_data(
    seed = 113
  )

  df <- as.data.frame(
    dat
  )

  Z <- as.matrix(
    df[, c("z1", "z2"), drop = FALSE]
  )

  W_bad <- as.matrix(
    dat$W
  )

  # Deliberately destroy symmetry.
  W_bad[1, 2] <- 1
  W_bad[2, 1] <- 0

  expect_error(
    prepare_bscsm_data(
      time = df$time,
      event = df$event,
      x = df$x,
      Z = Z,
      location = df$location,
      W = W_bad,
      coords = dat$coords
    ),
    "`W` must be symmetric"
  )
})


test_that("fit_bscsm validates cluster controls", {

  dat <- test_small_data(
    seed = 112
  )

  # ----------------------------------------------------------
  # Invalid number of chains
  # ----------------------------------------------------------

  expect_error(
    fit_bscsm(
      data = dat,
      n_iter = 20,
      burn = 5,
      thin = 2,
      n_chains = 0,
      verbose = FALSE
    ),
    "n_chains"
  )

  # ----------------------------------------------------------
  # Initial K exceeds K_max
  # ----------------------------------------------------------

  expect_error(
    fit_bscsm(
      data = dat,
      n_iter = 20,
      burn = 5,
      thin = 2,
      K_init = 4,
      K_max = 3,
      verbose = FALSE
    ),
    "K_init"
  )

  # ----------------------------------------------------------
  # centers_init has wrong length
  # ----------------------------------------------------------

  expect_error(
    fit_bscsm(
      data = dat,
      n_iter = 20,
      burn = 5,
      thin = 2,
      K_init = 2,
      centers_init = 1L,
      verbose = FALSE
    ),
    "centers_init"
  )

  # ----------------------------------------------------------
  # centers_init contains duplicates
  # ----------------------------------------------------------

  expect_error(
    fit_bscsm(
      data = dat,
      n_iter = 20,
      burn = 5,
      thin = 2,
      K_init = 2,
      centers_init = c(
        1L,
        1L
      ),
      verbose = FALSE
    ),
    "centers"
  )
})
