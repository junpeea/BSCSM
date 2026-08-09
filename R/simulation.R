# ============================================================
# Grid coordinates
# ============================================================

#' Create Rectangular Lattice Coordinates
#'
#' Creates coordinates for a regular rectangular spatial lattice.
#' Locations are ordered by x-coordinate within y-coordinate according
#' to the ordering returned by [base::expand.grid()].
#'
#' @param nx Positive integer giving the number of columns in the lattice.
#' @param ny Positive integer giving the number of rows in the lattice.
#'
#' @return A data frame with columns `x` and `y` containing
#'   `nx * ny` spatial locations.
#'
#' @examples
#' coords <- make_grid_coords(
#'   nx = 3,
#'   ny = 3
#' )
#'
#' coords
#'
#' @export
make_grid_coords <- function(
    nx = 5L,
    ny = 5L
) {

  nx_raw <- as.numeric(nx)
  ny_raw <- as.numeric(ny)

  if (
    length(nx_raw) != 1L ||
    length(ny_raw) != 1L ||
    !is.finite(nx_raw) ||
    !is.finite(ny_raw) ||
    nx_raw < 1 ||
    ny_raw < 1 ||
    abs(
      nx_raw - round(nx_raw)
    ) > sqrt(.Machine$double.eps) ||
    abs(
      ny_raw - round(ny_raw)
    ) > sqrt(.Machine$double.eps)
  ) {

    stop(
      "`nx` and `ny` must be positive integers.",
      call. = FALSE
    )
  }

  nx <- as.integer(
    round(nx_raw)
  )

  ny <- as.integer(
    round(ny_raw)
  )

  expand.grid(
    x = seq_len(nx),
    y = seq_len(ny)
  )
}


# ============================================================
# ICAR frailty simulation
# ============================================================

#' Simulate ICAR Spatial Frailty
#'
#' Simulates an intrinsic conditional autoregressive (ICAR) spatial
#' frailty vector from a supplied ICAR precision matrix.
#'
#' The ICAR distribution is simulated on the estimable eigenspace of
#' the precision matrix. The resulting frailty vector is centered to
#' satisfy the usual sum-to-zero identifiability constraint.
#'
#' @param C Numeric symmetric positive-semidefinite ICAR precision matrix.
#'   For a connected spatial graph, this matrix typically has rank
#'   `m - 1`, where `m` is the number of spatial areas.
#' @param tau2 Positive finite scalar giving the ICAR frailty variance.
#' @param tol Positive numerical tolerance used to identify zero
#'   eigenvalues of the ICAR precision matrix.
#'
#' @return A numeric vector of length `nrow(C)` containing the simulated
#'   spatial frailties and satisfying a sum-to-zero constraint.
#'
#' @keywords internal
#' @noRd
simulate_icar_frailty <- function(
    C,
    tau2 = 0.1,
    tol = 1e-10
) {

  # ------------------------------------------------------------
  # Input checks
  # ------------------------------------------------------------

  C <- as.matrix(C)

  if (!is.numeric(C)) {
    stop(
      "`C` must be a numeric matrix.",
      call. = FALSE
    )
  }

  if (nrow(C) != ncol(C)) {
    stop(
      "`C` must be a square matrix.",
      call. = FALSE
    )
  }

  if (!isTRUE(
    all.equal(
      C,
      t(C),
      tolerance = sqrt(.Machine$double.eps)
    )
  )) {
    stop(
      "`C` must be symmetric.",
      call. = FALSE
    )
  }

  if (
    !is.numeric(tau2) ||
    length(tau2) != 1L ||
    !is.finite(tau2) ||
    tau2 <= 0
  ) {
    stop(
      "`tau2` must be a positive finite scalar.",
      call. = FALSE
    )
  }

  if (
    !is.numeric(tol) ||
    length(tol) != 1L ||
    !is.finite(tol) ||
    tol <= 0
  ) {
    stop(
      "`tol` must be a positive finite scalar.",
      call. = FALSE
    )
  }

  m <- nrow(C)

  if (m < 2L) {
    stop(
      "`C` must contain at least two spatial areas.",
      call. = FALSE
    )
  }

  # ------------------------------------------------------------
  # Spectral decomposition
  # ------------------------------------------------------------

  eig <- eigen(
    C,
    symmetric = TRUE
  )

  lambda <- eig$values
  U <- eig$vectors

  scale_lambda <- max(
    1,
    max(abs(lambda))
  )

  eig_tol <- tol * scale_lambda

  # Allow tiny negative eigenvalues caused by numerical error.
  if (any(lambda < -eig_tol)) {

    stop(
      paste0(
        "`C` is not positive semidefinite. ",
        "Minimum eigenvalue = ",
        signif(
          min(lambda),
          6
        ),
        "."
      ),
      call. = FALSE
    )
  }

  # ------------------------------------------------------------
  # Retain estimable ICAR directions
  # ------------------------------------------------------------

  positive <- lambda > eig_tol

  r <- sum(positive)

  if (r == 0L) {

    stop(
      paste0(
        "`C` has no positive eigenvalues and therefore does not ",
        "define a usable ICAR precision matrix."
      ),
      call. = FALSE
    )
  }

  U_pos <- U[
    ,
    positive,
    drop = FALSE
  ]

  lambda_pos <- lambda[
    positive
  ]

  # ------------------------------------------------------------
  # Simulate from N(0, tau2 * C^-)
  # ------------------------------------------------------------

  z <- stats::rnorm(r)

  v <- as.vector(
    U_pos %*%
      (
        sqrt(
          tau2 / lambda_pos
        ) * z
      )
  )

  # ------------------------------------------------------------
  # Sum-to-zero constraint
  # ------------------------------------------------------------

  v <- v - mean(v)

  if (any(!is.finite(v))) {

    stop(
      "Non-finite ICAR frailties were generated.",
      call. = FALSE
    )
  }

  names(v) <- NULL

  v
}

#' BSCSM Simulation Scenario
#'
#' Returns the simulation parameters for one of the predefined
#' simulation scenarios used in the BSCSM simulation study.
#'
#' The default manuscript design uses a 5 x 5 rook-contiguous lattice
#' with 80 subjects per spatial area.
#'
#' @param scenario Integer identifying the simulation scenario.
#'   Must be 1, 2, or 3.
#' @param config Optional named list containing values that override
#'   elements of the default simulation configuration. Supported
#'   overrides include `nx`, `ny`, `nrow`, `ncol`, `n_per_area`,
#'   `coords`, `adjacency`, `W`, `centers`, `beta`, `alpha`,
#'   `lambda`, `gamma`, `tau2`, and `censor_rate`.
#'
#' @return A named list containing the simulation configuration,
#'   spatial structure, scenario-specific true parameters, number
#'   of clusters `K`, and area-specific sample sizes `n_i`.
#'
#' @export
bscsm_scenario <- function(
    scenario,
    config = NULL
) {

  # ------------------------------------------------------------
  # 1. Validate scenario
  # ------------------------------------------------------------

  if (
    length(scenario) != 1L ||
    is.na(scenario) ||
    !is.numeric(scenario)
  ) {
    stop(
      "`scenario` must be a single integer equal to 1, 2, or 3.",
      call. = FALSE
    )
  }

  if (
    !is.finite(scenario) ||
    abs(scenario - round(scenario)) >
    sqrt(.Machine$double.eps)
  ) {
    stop(
      "`scenario` must be a single integer equal to 1, 2, or 3.",
      call. = FALSE
    )
  }

  scenario <- as.integer(
    round(scenario)
  )

  if (!scenario %in% 1:3) {
    stop(
      "`scenario` must be one of 1, 2, or 3.",
      call. = FALSE
    )
  }

  # ------------------------------------------------------------
  # 2. Validate optional configuration
  # ------------------------------------------------------------

  if (!is.null(config)) {

    if (!is.list(config)) {
      stop(
        "`config` must be NULL or a named list.",
        call. = FALSE
      )
    }

    if (
      length(config) > 0L &&
      (
        is.null(names(config)) ||
        any(!nzchar(names(config)))
      )
    ) {
      stop(
        "`config` must be a named list.",
        call. = FALSE
      )
    }
  }

  config_names <- if (is.null(config)) {
    character(0)
  } else {
    names(config)
  }

  # ------------------------------------------------------------
  # 3. Default manuscript simulation design
  # ------------------------------------------------------------

  nx_default <- 5L
  ny_default <- 5L

  coords_default <- make_grid_coords(
    nx = nx_default,
    ny = ny_default
  )

  W_default <- rook_adjacency(
    coords_default
  )

  # ------------------------------------------------------------
  # 4. Scenario-specific truth
  # ------------------------------------------------------------

  if (scenario == 1L) {

    centers_default <- 13L

    beta_default <- 1

  } else if (scenario == 2L) {

    centers_default <- c(
      3L,
      23L
    )

    beta_default <- c(
      -1,
      1
    )

  } else {

    centers_default <- c(
      3L,
      13L,
      23L
    )

    beta_default <- c(
      -1,
      1,
      2
    )
  }

  # ------------------------------------------------------------
  # 5. Construct default configuration
  # ------------------------------------------------------------

  out <- list(
    scenario = scenario,

    nx = nx_default,
    ny = ny_default,

    # Legacy aliases retained for compatibility
    nrow = nx_default,
    ncol = ny_default,

    m = nrow(coords_default),

    n_per_area = 80L,

    coords = coords_default,

    adjacency = W_default,
    W = W_default,

    centers = centers_default,
    beta = beta_default,

    alpha = c(
      0.5,
      -0.5
    ),

    lambda = 0.5,
    gamma = 1.5,
    tau2 = 0.10,
    censor_rate = 0.10
  )

  # ------------------------------------------------------------
  # 6. Apply configuration overrides
  # ------------------------------------------------------------

  if (!is.null(config)) {

    for (nm in names(config)) {
      out[[nm]] <- config[[nm]]
    }
  }

  # ------------------------------------------------------------
  # 7. Resolve canonical grid dimensions
  #
  # nx / ny are the canonical names.
  # nrow / ncol are retained as backward-compatible aliases.
  # ------------------------------------------------------------

  if (
    "nrow" %in% config_names &&
    !"nx" %in% config_names
  ) {
    out$nx <- config$nrow
  }

  if (
    "ncol" %in% config_names &&
    !"ny" %in% config_names
  ) {
    out$ny <- config$ncol
  }

  nx_raw <- as.numeric(out$nx)
  ny_raw <- as.numeric(out$ny)

  if (
    length(nx_raw) != 1L ||
    !is.finite(nx_raw) ||
    nx_raw < 1 ||
    abs(nx_raw - round(nx_raw)) >
    sqrt(.Machine$double.eps)
  ) {
    stop(
      "`nx` must be a positive integer.",
      call. = FALSE
    )
  }

  if (
    length(ny_raw) != 1L ||
    !is.finite(ny_raw) ||
    ny_raw < 1 ||
    abs(ny_raw - round(ny_raw)) >
    sqrt(.Machine$double.eps)
  ) {
    stop(
      "`ny` must be a positive integer.",
      call. = FALSE
    )
  }

  out$nx <- as.integer(
    round(nx_raw)
  )

  out$ny <- as.integer(
    round(ny_raw)
  )

  out$nrow <- out$nx
  out$ncol <- out$ny

  # ------------------------------------------------------------
  # 8. Determine which spatial components were explicitly supplied
  # ------------------------------------------------------------

  grid_was_overridden <- any(
    c(
      "nx",
      "ny",
      "nrow",
      "ncol"
    ) %in% config_names
  )

  coords_were_supplied <-
    "coords" %in% config_names

  adjacency_was_supplied <-
    "adjacency" %in% config_names

  W_was_supplied <-
    "W" %in% config_names

  # ------------------------------------------------------------
  # 9. Rebuild coordinates when grid dimensions change
  # ------------------------------------------------------------

  if (
    grid_was_overridden &&
    !coords_were_supplied
  ) {

    out$coords <- make_grid_coords(
      nx = out$nx,
      ny = out$ny
    )
  }

  # ------------------------------------------------------------
  # 10. Validate coordinates
  # ------------------------------------------------------------

  if (is.null(out$coords)) {
    stop(
      "`coords` must be supplied.",
      call. = FALSE
    )
  }

  out$coords <- as.data.frame(
    out$coords
  )

  if (!all(c("x", "y") %in% names(out$coords))) {
    stop(
      "`coords` must contain columns `x` and `y`.",
      call. = FALSE
    )
  }

  if (nrow(out$coords) < 1L) {
    stop(
      "`coords` must contain at least one spatial area.",
      call. = FALSE
    )
  }

  # ------------------------------------------------------------
  # 11. Resolve adjacency matrix
  # ------------------------------------------------------------

  # If W was explicitly supplied but adjacency was not,
  # use W as adjacency.
  if (
    W_was_supplied &&
    !adjacency_was_supplied
  ) {
    out$adjacency <- out$W
  }

  # If adjacency was explicitly supplied but W was not,
  # use adjacency as W.
  if (
    adjacency_was_supplied &&
    !W_was_supplied
  ) {
    out$W <- out$adjacency
  }

  # If the grid/coordinates changed but neither adjacency object
  # was explicitly supplied, rebuild rook adjacency.
  if (
    (
      grid_was_overridden ||
      coords_were_supplied
    ) &&
    !adjacency_was_supplied &&
    !W_was_supplied
  ) {

    W_new <- rook_adjacency(
      out$coords
    )

    out$adjacency <- W_new
    out$W <- W_new
  }

  # ------------------------------------------------------------
  # 12. Validate adjacency
  # ------------------------------------------------------------

  if (is.null(out$adjacency)) {
    stop(
      "`adjacency` must be supplied.",
      call. = FALSE
    )
  }

  if (is.null(out$W)) {
    out$W <- out$adjacency
  }

  adjacency_dense <- as.matrix(
    out$adjacency
  )

  if (
    nrow(adjacency_dense) !=
    ncol(adjacency_dense)
  ) {
    stop(
      "`adjacency` must be a square matrix.",
      call. = FALSE
    )
  }

  if (
    nrow(adjacency_dense) !=
    nrow(out$coords)
  ) {
    stop(
      "The dimensions of `adjacency` must agree with `coords`.",
      call. = FALSE
    )
  }

  if (!isTRUE(
    all.equal(
      adjacency_dense,
      t(adjacency_dense),
      tolerance =
      sqrt(.Machine$double.eps)
    )
  )) {
    stop(
      "`adjacency` must be symmetric.",
      call. = FALSE
    )
  }

  if (any(diag(adjacency_dense) != 0)) {
    diag(adjacency_dense) <- 0
  }

  # Retain sparse matrix representation.
  out$adjacency <- Matrix::Matrix(
    adjacency_dense,
    sparse = TRUE
  )

  out$adjacency <- methods::as(
    out$adjacency,
    "dgCMatrix"
  )

  out$W <- out$adjacency

  # ------------------------------------------------------------
  # 13. Derived spatial quantities
  # ------------------------------------------------------------

  out$m <- nrow(
    out$adjacency
  )

  # ------------------------------------------------------------
  # 14. Validate scenario centers and beta
  # ------------------------------------------------------------

  out$centers <- as.integer(
    out$centers
  )

  out$beta <- as.numeric(
    out$beta
  )

  if (length(out$centers) < 1L) {
    stop(
      "At least one cluster center must be supplied.",
      call. = FALSE
    )
  }

  if (anyDuplicated(out$centers)) {
    stop(
      "`centers` must contain unique spatial-area indices.",
      call. = FALSE
    )
  }

  if (
    any(out$centers < 1L) ||
    any(out$centers > out$m)
  ) {
    stop(
      "All cluster centers must correspond to valid spatial areas.",
      call. = FALSE
    )
  }

  if (
    length(out$centers) !=
    length(out$beta)
  ) {
    stop(
      "`centers` and `beta` must have the same length.",
      call. = FALSE
    )
  }

  if (any(!is.finite(out$beta))) {
    stop(
      "`beta` must contain only finite values.",
      call. = FALSE
    )
  }

  out$K <- length(
    out$centers
  )

  # ------------------------------------------------------------
  # 15. Validate fixed-effect and survival parameters
  # ------------------------------------------------------------

  out$alpha <- as.numeric(
    out$alpha
  )

  if (any(!is.finite(out$alpha))) {
    stop(
      "`alpha` must contain only finite values.",
      call. = FALSE
    )
  }

  if (
    length(out$lambda) != 1L ||
    !is.finite(out$lambda) ||
    out$lambda <= 0
  ) {
    stop(
      "`lambda` must be a positive finite scalar.",
      call. = FALSE
    )
  }

  if (
    length(out$gamma) != 1L ||
    !is.finite(out$gamma) ||
    out$gamma <= 0
  ) {
    stop(
      "`gamma` must be a positive finite scalar.",
      call. = FALSE
    )
  }

  if (
    length(out$tau2) != 1L ||
    !is.finite(out$tau2) ||
    out$tau2 <= 0
  ) {
    stop(
      "`tau2` must be a positive finite scalar.",
      call. = FALSE
    )
  }

  if (
    length(out$censor_rate) != 1L ||
    !is.finite(out$censor_rate) ||
    out$censor_rate <= 0
  ) {
    stop(
      "`censor_rate` must be a positive finite scalar.",
      call. = FALSE
    )
  }

  out$lambda <- as.numeric(
    out$lambda
  )

  out$gamma <- as.numeric(
    out$gamma
  )

  out$tau2 <- as.numeric(
    out$tau2
  )

  out$censor_rate <- as.numeric(
    out$censor_rate
  )

  # ------------------------------------------------------------
  # 16. Resolve area-specific sample sizes
  # ------------------------------------------------------------

  n_per_area_raw <- as.numeric(
    out$n_per_area
  )

  if (
    length(n_per_area_raw) == 0L ||
    any(!is.finite(n_per_area_raw)) ||
    any(n_per_area_raw < 1) ||
    any(
      abs(
        n_per_area_raw -
        round(n_per_area_raw)
      ) >
      sqrt(.Machine$double.eps)
    )
  ) {
    stop(
      "`n_per_area` must contain positive integers.",
      call. = FALSE
    )
  }

  n_per_area_int <- as.integer(
    round(n_per_area_raw)
  )

  if (length(n_per_area_int) == 1L) {

    out$n_per_area <- n_per_area_int

    out$n_i <- rep.int(
      n_per_area_int,
      out$m
    )

  } else {

    if (
      length(n_per_area_int) !=
      out$m
    ) {
      stop(
        paste0(
          "`n_per_area` must be a scalar or have ",
          "one value per spatial area."
        ),
        call. = FALSE
      )
    }

    out$n_per_area <- n_per_area_int
    out$n_i <- n_per_area_int
  }

  # ------------------------------------------------------------
  # 17. Final consistency checks
  # ------------------------------------------------------------

  if (
    length(out$n_i) !=
    out$m
  ) {
    stop(
      "`n_i` must contain one sample size per spatial area.",
      call. = FALSE
    )
  }

  if (
    sum(out$n_i) < out$m
  ) {
    stop(
      "Total simulation sample size is invalid.",
      call. = FALSE
    )
  }

  # ------------------------------------------------------------
  # 18. Return scenario configuration
  # ------------------------------------------------------------

  out
}

#' Simulate Data from the BSCSM
#'
#' Simulates spatial survival data under the Bayesian Spatially
#' Clustered Survival Model.
#'
#' @param scenario Optional simulation scenario.
#' @param seed Random-number seed.
#' @param config Optional configuration list.
#' @param n_per_area Number of subjects per spatial area.
#' @param adjacency Spatial adjacency matrix.
#' @param centers Cluster centers.
#' @param beta Cluster-specific regression coefficients.
#' @param alpha Fixed-effect coefficients.
#' @param lambda Weibull scale parameter.
#' @param gamma Weibull shape parameter.
#' @param tau2 ICAR frailty variance.
#' @param censor_rate Target censoring rate.
#' @param coords Spatial coordinates.
#' @param standardize_x Logical; standardize the clustered covariate.
#' @param standardize_z Logical; standardize adjustment covariates.
#' @param two_sd_scale Logical; use two-SD scaling.
#' @param enforce_contiguity Logical; enforce contiguous clusters.
#'
#' @return An object containing simulated survival data and
#' simulation truth.
#'
#' @export
simulate_bscsm <- function(
    scenario = NULL,
    seed = NULL,
    config = NULL,

    n_per_area = NULL,
    adjacency = NULL,
    centers = NULL,
    beta = NULL,
    alpha = c(0.5, -0.5),
    lambda = 0.5,
    gamma = 1.5,
    tau2 = 0.10,
    censor_rate = 0.10,
    coords = NULL,

    standardize_x = FALSE,
    standardize_z = FALSE,
    two_sd_scale = FALSE,
    enforce_contiguity = TRUE
) {

  ## Scenario-based interface
  if (!is.null(scenario)) {
    sc <- bscsm_scenario(scenario, config = config)

    n_per_area <- sc$n_per_area
    adjacency  <- sc$adjacency
    centers    <- sc$centers
    beta       <- sc$beta
    alpha      <- sc$alpha
    lambda     <- sc$lambda
    gamma      <- sc$gamma
    tau2       <- sc$tau2
    censor_rate <- sc$censor_rate
    coords     <- sc$coords
  }

  # ------------------------------------------------------------------
  # 1. Validate primary inputs
  # ------------------------------------------------------------------
  W <- Matrix::Matrix(adjacency, sparse = TRUE)

  if (nrow(W) != ncol(W)) {
    stop("`adjacency` must be a square matrix.", call. = FALSE)
  }

  m <- nrow(W)

  if (m < 1L) {
    stop("`adjacency` must contain at least one spatial area.",
         call. = FALSE)
  }

  if (!isTRUE(all.equal(as.matrix(W), t(as.matrix(W))))) {
    stop("`adjacency` must be symmetric.", call. = FALSE)
  }

  diag(W) <- 0
  W <- methods::as(W, "dgCMatrix")

  centers <- as.integer(centers)
  beta <- as.numeric(beta)
  alpha <- as.numeric(alpha)

  if (!length(centers)) {
    stop("At least one cluster center must be supplied.", call. = FALSE)
  }

  if (length(beta) != length(centers)) {
    stop("`beta` must have the same length as `centers`.",
         call. = FALSE)
  }

  if (anyDuplicated(centers)) {
    stop("`centers` must contain unique area indices.", call. = FALSE)
  }

  if (any(centers < 1L | centers > m)) {
    stop("All `centers` must index valid spatial areas.",
         call. = FALSE)
  }

  if (!all(is.finite(beta))) {
    stop("`beta` must contain only finite values.", call. = FALSE)
  }

  if (!all(is.finite(alpha))) {
    stop("`alpha` must contain only finite values.", call. = FALSE)
  }

  if (!is.finite(lambda) || lambda <= 0) {
    stop("`lambda` must be positive and finite.", call. = FALSE)
  }

  if (!is.finite(gamma) || gamma <= 0) {
    stop("`gamma` must be positive and finite.", call. = FALSE)
  }

  if (!is.finite(tau2) || tau2 <= 0) {
    stop("`tau2` must be positive and finite.", call. = FALSE)
  }

  if (!is.finite(censor_rate) || censor_rate <= 0) {
    stop("`censor_rate` must be positive and finite.",
         call. = FALSE)
  }

  # ------------------------------------------------------------------
  # 2. Resolve per-area sample sizes
  # ------------------------------------------------------------------
  if (length(n_per_area) == 1L) {
    n_i <- rep(as.integer(n_per_area), m)
  } else {
    n_i <- as.integer(n_per_area)
  }

  if (length(n_i) != m) {
    stop(
      "`n_per_area` must be a single value or have length equal to ",
      "the number of spatial areas.",
      call. = FALSE
    )
  }

  if (any(!is.finite(n_i)) || any(n_i < 1L)) {
    stop("All `n_per_area` values must be positive integers.",
         call. = FALSE)
  }

  # ------------------------------------------------------------------
  # 3. RNG
  # ------------------------------------------------------------------
  if (!is.null(seed)) {
    set_bscsm_seed(seed)
  }

  # ------------------------------------------------------------------
  # 4. Spatial matrices and cluster assignment
  # ------------------------------------------------------------------
  C <- icar_precision(W)

  if (!is.null(coords)) {
    coords <- as.data.frame(coords)

    if (nrow(coords) != m) {
      stop("`coords` must have one row per spatial area.",
           call. = FALSE)
    }

    D_all <- precompute_distances(coords)
  } else {
    g <- igraph::graph_from_adjacency_matrix(
      as.matrix(W),
      mode = "undirected",
      diag = FALSE
    )

    if (!igraph::is_connected(g)) {
      stop(
        "`adjacency` must define a connected graph when `coords` is NULL.",
        call. = FALSE
      )
    }

    D_all <- igraph::distances(g)
  }

  K <- length(centers)
  k_of_i <- assign_to_centers(D_all, centers)

  if (length(unique(k_of_i)) != K) {
    stop(
      "The supplied centers do not induce K occupied clusters. ",
      "Choose more spatially distinct centers.",
      call. = FALSE
    )
  }

  G_true <- split(
    seq_len(m),
    factor(k_of_i, levels = seq_len(K))
  )

  beta_location <- beta[k_of_i]

  # ------------------------------------------------------------------
  # 5. Simulate ICAR frailty
  # ------------------------------------------------------------------
  v <- simulate_icar_frailty(C, tau2)

  # ------------------------------------------------------------------
  # 6. Simulate individual-level covariates
  # ------------------------------------------------------------------
  p <- length(alpha)

  x_list <- vector("list", m)
  Z_list <- vector("list", m)

  for (i in seq_len(m)) {
    ni <- n_i[i]

    x_list[[i]] <- stats::rnorm(ni)

    if (p > 0L) {
      Z_list[[i]] <- matrix(
        stats::rnorm(ni * p),
        nrow = ni,
        ncol = p
      )
    } else {
      Z_list[[i]] <- matrix(
        numeric(0),
        nrow = ni,
        ncol = 0L
      )
    }
  }

  # ------------------------------------------------------------------
  # 7. Optional standardization
  # ------------------------------------------------------------------
  x_center <- 0
  x_scale <- 1

  if (isTRUE(standardize_x)) {
    sx <- standardize_vector_list(
      x_list,
      two_sd = two_sd_scale
    )

    x_list <- sx$value
    x_center <- sx$center
    x_scale <- sx$scale
  }

  z_center <- rep(0, p)
  z_scale <- rep(1, p)

  if (isTRUE(standardize_z) && p > 0L) {
    sz <- standardize_matrix_list(
      Z_list,
      two_sd = two_sd_scale
    )

    Z_list <- sz$value
    z_center <- sz$center
    z_scale <- sz$scale
  }

  # ------------------------------------------------------------------
  # 8. Simulate event and censoring times
  # ------------------------------------------------------------------
  t_list <- vector("list", m)
  delta_list <- vector("list", m)
  logt_list <- vector("list", m)

  event_time_list <- vector("list", m)
  censor_time_list <- vector("list", m)

  for (i in seq_len(m)) {
    eta <- as.numeric(
      x_list[[i]] * beta_location[i] +
        Z_list[[i]] %*% alpha +
        v[i]
    )

    u <- stats::runif(n_i[i])

    event_time <- (
      -log(u) /
        (lambda * safe_exp(eta))
    )^(1 / gamma)

    censor_time <- stats::rexp(
      n_i[i],
      rate = censor_rate
    )

    observed_time <- pmin(
      event_time,
      censor_time
    )

    event <- as.integer(
      event_time <= censor_time
    )

    event_time_list[[i]] <- event_time
    censor_time_list[[i]] <- censor_time

    t_list[[i]] <- observed_time
    delta_list[[i]] <- event
    logt_list[[i]] <- log(
      pmax(observed_time, 1e-12)
    )
  }

  # ------------------------------------------------------------------
  # 9. Construct tutorial-friendly subject-level data frame
  # ------------------------------------------------------------------
  dat_list <- lapply(
    seq_len(m),
    function(i) {
      Zi <- as.data.frame(Z_list[[i]])

      if (p > 0L) {
        names(Zi) <- paste0("z", seq_len(p))
      }

      data.frame(
        area = i,
        time = t_list[[i]],
        event = delta_list[[i]],
        x = x_list[[i]],
        Zi,
        check.names = FALSE
      )
    }
  )

  dat <- do.call(rbind, dat_list)
  rownames(dat) <- NULL

  # ------------------------------------------------------------------
  # 10. Build sampler-ready internal representation
  # ------------------------------------------------------------------

  bscsm_data <- list(

    # Dimensions
    m = m,
    N = sum(n_i),
    n_i = as.integer(n_i),
    p = p,

    # Spatial information
    coords = coords,
    W = W,
    C = C,
    D_all = D_all,
    deg = as.numeric(
      Matrix::rowSums(W)
    ),

    # Subject-level data stored by spatial area
    x = x_list,
    Z = Z_list,
    t = t_list,
    delta = delta_list,
    logt = logt_list,

    # Spatial labels
    location_levels = as.character(
      seq_len(m)
    ),

    # Model controls
    enforce_contiguity =
      isTRUE(enforce_contiguity),

    # ------------------------------------------------------------
    # Simulation truth
    #
    # These are retained in bscsm_data for simulation diagnostics,
    # unit testing, coverage calculations, and comparison of fitted
    # spatial partitions with the true data-generating structure.
    # ------------------------------------------------------------

    K_true = as.integer(K),

    centers_true = as.integer(
      centers
    ),

    k_of_i_true = as.integer(
      k_of_i
    ),

    beta_true = as.numeric(
      beta
    ),

    beta_true_i = as.numeric(
      beta_location
    ),

    alpha_true = as.numeric(
      alpha
    ),

    lambda_true = as.numeric(
      lambda
    ),

    gamma_true = as.numeric(
      gamma
    ),

    tau2_true = as.numeric(
      tau2
    ),

    v_true = as.numeric(
      v
    )
  )

  validate_bscsm_data(
    bscsm_data
  )

  class(bscsm_data) <- c(
    "bscsm_data",
    "list"
  )

  # ------------------------------------------------------------------
  # 11. Separate truth from observed analysis data
  # ------------------------------------------------------------------
  truth <- list(
    K = K,
    centers = centers,
    cluster = as.integer(k_of_i),
    partition = G_true,

    beta = beta,
    beta_location = as.numeric(beta_location),

    alpha = alpha,
    lambda = as.numeric(lambda),
    gamma = as.numeric(gamma),
    tau2 = as.numeric(tau2),
    frailty = as.numeric(v),

    event_time = event_time_list,
    censor_time = censor_time_list,

    censor_rate = as.numeric(censor_rate),
    censoring_fraction =
      1 - mean(unlist(delta_list, use.names = FALSE))
  )

  settings <- list(
    n_per_area = n_i,
    standardize_x = isTRUE(standardize_x),
    standardize_z = isTRUE(standardize_z),
    two_sd_scale = isTRUE(two_sd_scale),
    x_center = x_center,
    x_scale = x_scale,
    z_center = z_center,
    z_scale = z_scale,
    seed = seed,
    enforce_contiguity = isTRUE(enforce_contiguity)
  )

  ans <- list(
    data = dat,
    adjacency = W,
    truth = truth,
    bscsm_data = bscsm_data,
    settings = settings
  )

  class(ans) <- c("bscsm_simulation", "list")
  ans
}

#' Print a BSCSM simulation object
#'
#' @param x A `bscsm_simulation` object.
#' @param ... Unused.
#' @return `x`, invisibly.
#' @export
print.bscsm_simulation <- function(x, ...) {
  cat("BSCSM simulated data\n")
  cat("====================\n")
  cat("Subjects:", nrow(x$data), "\n")
  cat("Spatial areas:", nrow(x$adjacency), "\n")
  cat("True clusters:", x$truth$K, "\n")
  cat(
    "Censoring fraction:",
    sprintf("%.3f", x$truth$censoring_fraction),
    "\n"
  )

  invisible(x)
}

#' Convert a BSCSM simulation to sampler-ready data
#'
#' @param x A `bscsm_simulation` object.
#' @param ... Unused.
#' @return A `bscsm_data` object.
#' @export
as_bscsm_data <- function(x, ...) {
  UseMethod("as_bscsm_data")
}

#' Convert a BSCSM Simulation to a Data Frame
#'
#' Extracts the subject-level simulated data from a
#' `bscsm_simulation` object.
#'
#' @param x An object of class `"bscsm_simulation"`.
#' @param row.names Optional row names.
#' @param optional Logical; retained for compatibility with
#'   [base::as.data.frame()].
#' @param ... Additional arguments. Currently unused.
#'
#' @return A subject-level data frame.
#'
#' @method as.data.frame bscsm_simulation
#' @export
as.data.frame.bscsm_simulation <- function(
    x,
    row.names = NULL,
    optional = FALSE,
    ...
) {

  if (!inherits(x, "bscsm_simulation")) {
    stop(
      "`x` must inherit from class \"bscsm_simulation\".",
      call. = FALSE
    )
  }

  if (is.null(x$data) || !is.data.frame(x$data)) {
    stop(
      "The simulation object does not contain subject-level `data`.",
      call. = FALSE
    )
  }

  out <- x$data

  if (!is.null(row.names)) {
    rownames(out) <- row.names
  }

  out
}

#' Convert BSCSM Data to a Subject-Level Data Frame
#'
#' Converts the area-wise internal representation used by BSCSM
#' into a conventional subject-level data frame.
#'
#' @param x An object of class `"bscsm_data"`.
#' @param row.names Optional row names.
#' @param optional Logical; retained for compatibility with
#'   [base::as.data.frame()].
#' @param ... Additional arguments. Currently unused.
#'
#' @return A subject-level data frame containing `location`,
#'   `time`, `event`, `x`, and the adjustment covariates.
#'
#' @method as.data.frame bscsm_data
#' @export
as.data.frame.bscsm_data <- function(
    x,
    row.names = NULL,
    optional = FALSE,
    ...
) {

  if (!inherits(x, "bscsm_data")) {
    stop(
      "`x` must inherit from class \"bscsm_data\".",
      call. = FALSE
    )
  }

  m <- as.integer(x$m)
  p <- as.integer(x$p)

  if (
    length(m) != 1L ||
    !is.finite(m) ||
    m < 1L
  ) {
    stop(
      "`x$m` must be a positive integer.",
      call. = FALSE
    )
  }

  required_lists <- c(
    "x",
    "Z",
    "t",
    "delta"
  )

  for (nm in required_lists) {

    if (
      is.null(x[[nm]]) ||
      !is.list(x[[nm]]) ||
      length(x[[nm]]) != m
    ) {
      stop(
        paste0(
          "`x$",
          nm,
          "` must be a list with one element per location."
        ),
        call. = FALSE
      )
    }
  }

  out_list <- lapply(
    seq_len(m),
    function(i) {

      ni <- length(
        x$t[[i]]
      )

      if (
        length(x$delta[[i]]) != ni ||
        length(x$x[[i]]) != ni
      ) {
        stop(
          paste0(
            "Subject-level quantities have inconsistent ",
            "lengths at location ",
            i,
            "."
          ),
          call. = FALSE
        )
      }

      Zi <- as.matrix(
        x$Z[[i]]
      )

      if (nrow(Zi) != ni) {
        stop(
          paste0(
            "`Z` has an incorrect number of rows at location ",
            i,
            "."
          ),
          call. = FALSE
        )
      }

      if (ncol(Zi) != p) {
        stop(
          paste0(
            "`Z` has an incorrect number of columns at location ",
            i,
            "."
          ),
          call. = FALSE
        )
      }

      base_df <- data.frame(
        location = rep.int(
          i,
          ni
        ),
        time = as.numeric(
          x$t[[i]]
        ),
        event = as.integer(
          x$delta[[i]]
        ),
        x = as.numeric(
          x$x[[i]]
        ),
        stringsAsFactors = FALSE
      )

      if (p > 0L) {

        Z_df <- as.data.frame(
          Zi,
          optional = TRUE
        )

        names(Z_df) <- paste0(
          "z",
          seq_len(p)
        )

        base_df <- cbind(
          base_df,
          Z_df
        )
      }

      base_df
    }
  )

  out <- do.call(
    rbind,
    out_list
  )

  rownames(out) <- NULL

  if (!is.null(row.names)) {
    rownames(out) <- row.names
  }

  out
}


