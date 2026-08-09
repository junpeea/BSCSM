#' Prepare subject-level survival data for BSCSM
#'
#' @param time Positive observed survival times.
#' @param event Event indicator (0/1).
#' @param x Covariate whose coefficient may vary across latent spatial clusters.
#' @param Z Matrix/data frame of globally shared regression covariates.
#' @param location Integer or factor spatial-unit identifier.
#' @param W Spatial adjacency matrix.
#' @param coords Optional spatial coordinates. Required if `D_all` is not supplied.
#' @param D_all Optional precomputed pairwise distance matrix.
#' @param enforce_contiguity Require contiguous latent clusters.
#' @return Internal `bscsm_data` object.
#' @export

prepare_bscsm_data <- function(
    time,
    event,
    x,
    Z = NULL,
    location,
    W,
    coords = NULL,
    D_all = NULL,
    enforce_contiguity = TRUE
) {

  # ------------------------------------------------------------
  # 1. Validate subject-level inputs
  # ------------------------------------------------------------

  time <- as.numeric(time)
  event <- as.integer(event)
  x <- as.numeric(x)

  n <- length(time)

  if (
    length(event) != n ||
    length(x) != n ||
    length(location) != n
  ) {
    stop(
      "`time`, `event`, `x`, and `location` must have equal lengths.",
      call. = FALSE
    )
  }

  if (
    any(!is.finite(time)) ||
    any(time <= 0)
  ) {
    stop(
      "All `time` values must be finite and > 0.",
      call. = FALSE
    )
  }

  if (any(!event %in% c(0L, 1L))) {
    stop(
      "`event` must contain only 0/1.",
      call. = FALSE
    )
  }

  if (any(!is.finite(x))) {
    stop(
      "`x` must be finite.",
      call. = FALSE
    )
  }

  # ------------------------------------------------------------
  # 2. Validate adjustment covariates Z
  # ------------------------------------------------------------

  if (is.null(Z)) {

    Z <- matrix(
      numeric(0),
      nrow = n,
      ncol = 0L
    )

  } else {

    Z <- as.matrix(Z)
    storage.mode(Z) <- "double"

    if (nrow(Z) != n) {
      stop(
        "`Z` must have one row per observation.",
        call. = FALSE
      )
    }

    if (any(!is.finite(Z))) {
      stop(
        "`Z` must contain only finite values.",
        call. = FALSE
      )
    }
  }

  p <- ncol(Z)

  # ------------------------------------------------------------
  # 3. Encode spatial locations
  # ------------------------------------------------------------

  loc_factor <- factor(location)

  loc <- as.integer(
    loc_factor
  )

  location_levels <- levels(
    loc_factor
  )

  m <- length(
    location_levels
  )

  if (m < 1L) {
    stop(
      "At least one unique spatial location is required.",
      call. = FALSE
    )
  }

  # ------------------------------------------------------------
  # 4. Validate adjacency matrix
  # ------------------------------------------------------------

  W <- Matrix::Matrix(
    W,
    sparse = TRUE
  )

  if (
    nrow(W) != m ||
    ncol(W) != m
  ) {
    stop(
      paste0(
        "`W` dimensions must equal the number of unique locations (",
        m,
        ")."
      ),
      call. = FALSE
    )
  }

  if (!isTRUE(
    all.equal(
      as.matrix(W),
      t(as.matrix(W)),
      tolerance = sqrt(.Machine$double.eps)
    )
  )) {
    stop(
      "`W` must be symmetric.",
      call. = FALSE
    )
  }

  diag(W) <- 0

  W <- methods::as(
    W,
    "dgCMatrix"
  )

  # ------------------------------------------------------------
  # 5. Construct ICAR precision matrix
  # ------------------------------------------------------------

  C <- icar_precision(
    W
  )

  # ------------------------------------------------------------
  # 6. Resolve spatial coordinates and distance matrix
  # ------------------------------------------------------------

  if (is.null(D_all)) {

    if (is.null(coords)) {
      stop(
        "Supply either `coords` or `D_all`.",
        call. = FALSE
      )
    }

    coords <- as.data.frame(
      coords
    )

    if (nrow(coords) != m) {
      stop(
        "`coords` must have one row per unique location.",
        call. = FALSE
      )
    }

    D_all <- precompute_distances(
      coords
    )

  } else {

    D_all <- as.matrix(
      D_all
    )

    if (
      nrow(D_all) != m ||
      ncol(D_all) != m
    ) {
      stop(
        "`D_all` must be m x m.",
        call. = FALSE
      )
    }

    if (!is.null(coords)) {

      coords <- as.data.frame(
        coords
      )

      if (nrow(coords) != m) {
        stop(
          "`coords` must have one row per unique location.",
          call. = FALSE
        )
      }
    }
  }

  # ------------------------------------------------------------
  # 7. Construct observation indices by location
  # ------------------------------------------------------------

  ids <- split(
    seq_len(n),
    factor(
      loc,
      levels = seq_len(m)
    )
  )

  # ------------------------------------------------------------
  # 8. Construct area-wise sampler objects
  # ------------------------------------------------------------

  n_i <- lengths(
    ids
  )

  x_list <- lapply(
    ids,
    function(ii) {
      as.numeric(
        x[ii]
      )
    }
  )

  Z_list <- lapply(
    ids,
    function(ii) {
      Z[
        ii,
        ,
        drop = FALSE
      ]
    }
  )

  t_list <- lapply(
    ids,
    function(ii) {
      as.numeric(
        time[ii]
      )
    }
  )

  delta_list <- lapply(
    ids,
    function(ii) {
      as.integer(
        event[ii]
      )
    }
  )

  logt_list <- lapply(
    t_list,
    function(tt) {
      log(
        pmax(
          tt,
          1e-12
        )
      )
    }
  )

  # ------------------------------------------------------------
  # 9. Remove factor/split-generated names
  #
  # This ensures reconstructed bscsm_data objects match the
  # simulation-generated representation exactly.
  # ------------------------------------------------------------

  names(n_i) <- NULL
  names(x_list) <- NULL
  names(Z_list) <- NULL
  names(t_list) <- NULL
  names(delta_list) <- NULL
  names(logt_list) <- NULL

  # ------------------------------------------------------------
  # 10. Construct sampler-ready object
  # ------------------------------------------------------------

  ans <- list(
    m = m,
    N = n,
    n_i = as.integer(n_i),
    p = p,

    coords = coords,

    W = W,
    C = C,
    D_all = D_all,

    deg = as.numeric(
      Matrix::rowSums(W)
    ),

    x = x_list,
    Z = Z_list,
    t = t_list,
    delta = delta_list,
    logt = logt_list,

    location_levels = as.character(
      location_levels
    ),

    location_index = as.integer(
      loc
    ),

    enforce_contiguity =
      isTRUE(enforce_contiguity)
  )

  # ------------------------------------------------------------
  # 11. Validate final object
  # ------------------------------------------------------------

  validate_bscsm_data(
    ans
  )

  class(ans) <- c(
    "bscsm_data",
    "list"
  )

  ans
}


#' Fit a Bayesian Spatially Clustered Survival Model
#'
#' Fits a Weibull proportional-hazards model with a spatially clustered
#' coefficient for `x` and an ICAR spatial frailty:
#'
#' \deqn{
#' h_{ij}(t) =
#' \lambda \gamma t^{\gamma-1}
#' \exp\{x_{ij}\beta_{k(i)} + Z_{ij}^T\alpha + v_i\}.
#' }
#'
#' Posterior exploration uses reversible-jump MCMC. Parallel tempering is
#' enabled by default with the manuscript temperature ladder
#' `c(1, 1.5, 2, 3, 4, 5, 7, 10, 15, 20)` and adjacent swap attempts every
#' 15 iterations. Posterior inference is based only on the T = 1 target chain.
#'
#' @param data A `bscsm_data` object, typically returned by
#'   \code{prepare_bscsm_data()} or \code{simulate_bscsm()}.
#' @param n_iter Total iterations per chain.
#' @param burn Number of burn-in iterations.
#' @param thin Thinning interval.
#' @param n_chains Number of independent MCMC chains.
#' @param parallel_chains Number of independent chains run concurrently.
#' @param K_init Initial number of spatial clusters.
#' @param centers_init Optional vector of initial center locations.
#' @param K_max Maximum allowable number of clusters.
#' @param temperatures Parallel-tempering temperature ladder.
#' @param swap_every Attempt neighboring swaps every `swap_every` iterations.
#' @param seed Base RNG seed.
#' @param hyper Optional prior specification returned by
#'   \code{bscsm_priors()}.
#' @param verbose Print progress.
#' @return An object of class `bscsm_fit`.
#' @export
fit_bscsm <- function(
    data,
    n_iter = 5000L,
    burn = 2500L,
    thin = 5L,
    n_chains = 3L,
    parallel_chains = min(
      as.integer(n_chains),
      max(1L, parallel::detectCores() - 1L)
    ),
    K_init = 3L,
    centers_init = NULL,
    K_max = 5L,
    temperatures = bscsm_temperatures(),
    swap_every = 15L,
    seed = 2026L,
    hyper = NULL,
    verbose = TRUE
) {
  validate_bscsm_data(data)
  validate_mcmc_control(n_iter, burn, thin)

  n_chains <- as.integer(n_chains)
  parallel_chains <- as.integer(parallel_chains)
  K_init <- as.integer(K_init)
  K_max <- as.integer(K_max)

  if (n_chains < 1L) {
    stop("`n_chains` must be >= 1.", call. = FALSE)
  }
  if (parallel_chains < 1L) {
    stop("`parallel_chains` must be >= 1.", call. = FALSE)
  }
  if (K_init < 1L || K_init > K_max) {
    stop("`K_init` must satisfy 1 <= K_init <= K_max.", call. = FALSE)
  }
  if (K_max > data$m) {
    stop("`K_max` cannot exceed the number of locations.", call. = FALSE)
  }

  if (is.null(hyper)) {
    hyper <- bscsm_priors(K_max = K_max)
  } else {
    defaults <- bscsm_priors(K_max = K_max)
    hyper <- utils::modifyList(defaults, hyper)
    hyper$K_max <- K_max
  }

  if (is.null(centers_init)) {
    centers_init <- choose_spread_centers(data, K = K_init)
  } else {
    centers_init <- as.integer(centers_init)
  }

  if (length(centers_init) != K_init) {
    stop("`centers_init` must have length `K_init`.", call. = FALSE)
  }
  if (anyDuplicated(centers_init)) {
    stop("`centers_init` must contain unique locations.", call. = FALSE)
  }

  start_time <- proc.time()[["elapsed"]]

  if (n_chains == 1L) {
    fit <- run_rjmcmc_pt(
      data = data,
      n_iter = n_iter,
      burn = burn,
      thin = thin,
      K_init = K_init,
      centers_init = centers_init,
      temperatures = temperatures,
      swap_every = swap_every,
      seed = seed,
      hyper = hyper,
      verbose = verbose
    )
    fit$multichain_diagnostics <- data.frame()
    fit$acceptance_by_chain <- transform(
      bscsm_acceptance(fit),
      chain = 1L
    )
    chain_id <- 1L

    swap_diag <- bscsm_swap_diagnostics(fit)

    if (nrow(swap_diag) > 0L) {
      swap_diag$chain <- rep.int(
        chain_id,
        nrow(swap_diag)
      )
    } else {
      swap_diag$chain <- integer(0L)
    }

    fit$swap_by_chain <- swap_diag
    fit$chain_seeds <- seed
  } else {
    fit <- run_n_chains(
      data = data,
      n_chains = n_chains,
      parallel_chains = parallel_chains,
      n_iter = n_iter,
      burn = burn,
      thin = thin,
      K_init = K_init,
      centers_init = centers_init,
      base_seed = seed,
      temperatures = temperatures,
      swap_every = swap_every,
      hyper = hyper,
      verbose = verbose
    )
  }

  elapsed <- proc.time()[["elapsed"]] - start_time

  fit$call <- match.call()
  fit$data_info <- list(
    N = data$N %||% sum(vapply(data$t, length, integer(1))),
    m = data$m,
    p = data$p,
    location_levels = data$location_levels %||% seq_len(data$m)
  )
  fit$mcmc <- list(
    n_iter = as.integer(n_iter),
    burn = as.integer(burn),
    thin = as.integer(thin),
    n_chains = n_chains,
    parallel_chains = min(parallel_chains, n_chains),
    temperatures = as.numeric(temperatures),
    swap_every = as.integer(swap_every),
    seed = as.integer(seed)
  )
  fit$hyper <- hyper
  fit$runtime_seconds <- as.numeric(elapsed)

  # Partition summaries are deliberately based on occupied clusters.
  fit$K_mode <- modal_occupied_K(fit)

  dahl <- tryCatch(
    dahl_partition(fit, K = fit$K_mode),
    error = function(e) NULL
  )
  fit$dahl_partition <- dahl

  fit$posterior_similarity <- tryCatch(
    similarity_matrix(fit, m = data$m),
    error = function(e) NULL
  )

  fit$beta_summary <- bscsm_beta_summary(fit)

  class(fit) <- c("bscsm_fit", "list")
  fit
}

#' Fit BSCSM from subject-level vectors
#'
#' Convenience interface that first calls
#' \code{prepare_bscsm_data()} and then
#' [fit_bscsm()].
#'
#' @inheritParams prepare_bscsm_data
#' @param ... Additional arguments passed to [fit_bscsm()].
#' @return A `bscsm_fit`.
#' @export
bscsm <- function(
    time,
    event,
    x,
    Z = NULL,
    location,
    W,
    coords = NULL,
    D_all = NULL,
    enforce_contiguity = TRUE,
    ...
) {
  data <- prepare_bscsm_data(
    time = time,
    event = event,
    x = x,
    Z = Z,
    location = location,
    W = W,
    coords = coords,
    D_all = D_all,
    enforce_contiguity = enforce_contiguity
  )

  fit_bscsm(data = data, ...)
}

#' Print a BSCSM fit
#' @export
print.bscsm_fit <- function(x, ...) {
  cat("Bayesian Spatially Clustered Survival Model\n")
  cat("===========================================\n")

  if (!is.null(x$data_info)) {
    cat("Subjects:", x$data_info$N, "\n")
    cat("Locations:", x$data_info$m, "\n")
  }

  if (!is.null(x$mcmc)) {
    cat("Independent chains:", x$mcmc$n_chains, "\n")
    cat("Saved draws:", length(x$K), "\n")
  }

  cat("Modal occupied K:", x$K_mode %||% modal_occupied_K(x), "\n")

  if (!is.null(x$runtime_seconds)) {
    cat("Runtime (minutes):", round(x$runtime_seconds / 60, 2), "\n")
  }

  invisible(x)
}

#' Summarize a BSCSM fit
#' @export
summary.bscsm_fit <- function(object, ...) {
  ans <- list(
    call = object$call,
    data_info = object$data_info,
    mcmc = object$mcmc,
    K_posterior = prop.table(table(
      vapply(object$k_of_i, function(z) length(unique(z)), integer(1))
    )),
    K_mode = object$K_mode %||% modal_occupied_K(object),
    beta_location = bscsm_beta_summary(object),
    diagnostics = if (!is.null(object$multichain_diagnostics)) {
      object$multichain_diagnostics
    } else {
      bscsm_diagnostics(object)
    },
    acceptance = object$acceptance_by_chain %||% bscsm_acceptance(object),
    swap_acceptance = object$swap_by_chain %||% bscsm_swap_diagnostics(object),
    runtime_seconds = object$runtime_seconds
  )

  class(ans) <- "summary.bscsm_fit"
  ans
}

#' @export
print.summary.bscsm_fit <- function(x, ...) {
  cat("BSCSM posterior summary\n")
  cat("=======================\n")
  cat("Modal occupied K:", x$K_mode, "\n\n")

  cat("Posterior distribution of occupied K:\n")
  print(x$K_posterior)

  if (nrow(x$diagnostics)) {
    cat("\nMCMC diagnostics:\n")
    print(x$diagnostics, row.names = FALSE)
  }

  cat("\nLocation-specific beta summaries:\n")
  print(x$beta_location, row.names = FALSE)

  invisible(x)
}
