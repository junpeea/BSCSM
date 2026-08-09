#' Null-coalescing helper
#'
#' @keywords internal
#' @noRd
`%||%` <- function(x, y) {
  if (is.null(x)) y else x
}

#' Set reproducible RNG state
#' @keywords internal
set_bscsm_seed <- function(seed = 123L) {
  RNGkind(kind = "Mersenne-Twister", normal.kind = "Inversion")
  set.seed(as.integer(seed))
  invisible(seed)
}

#' Numerically safe exponential
#' @keywords internal
safe_exp <- function(x, max_x = 700) {
  exp(pmin(x, max_x))
}

#' Sum-to-zero centering
#' @keywords internal
center_zero <- function(x) {
  x - mean(x)
}

#' Normalize nonnegative weights
#' @keywords internal
safe_prob <- function(w) {
  w <- as.numeric(w)
  w[!is.finite(w) | w < 0] <- 0
  s <- sum(w)
  if (s <= 0) rep(1 / length(w), length(w)) else w / s
}

#' Validate core BSCSM data object
#' @keywords internal
validate_bscsm_data <- function(data) {
  req <- c("m", "W", "C", "D_all", "x", "Z", "t", "delta", "logt", "p")
  miss <- setdiff(req, names(data))
  if (length(miss)) {
    stop("Missing BSCSM data elements: ", paste(miss, collapse = ", "), call. = FALSE)
  }

  m <- as.integer(data$m)
  if (m < 1L) stop("`data$m` must be positive.", call. = FALSE)
  if (nrow(data$W) != m || ncol(data$W) != m) stop("`W` must be m x m.", call. = FALSE)
  if (nrow(data$C) != m || ncol(data$C) != m) stop("`C` must be m x m.", call. = FALSE)
  if (nrow(data$D_all) != m || ncol(data$D_all) != m) stop("`D_all` must be m x m.", call. = FALSE)

  for (nm in c("x", "Z", "t", "delta", "logt")) {
    if (length(data[[nm]]) != m) stop("`data$", nm, "` must have length m.", call. = FALSE)
  }

  ni <- vapply(data$t, length, integer(1))
  if (!all(vapply(data$x, length, integer(1)) == ni)) stop("Lengths of `x` and `t` differ.", call. = FALSE)
  if (!all(vapply(data$delta, length, integer(1)) == ni)) stop("Lengths of `delta` and `t` differ.", call. = FALSE)
  if (!all(vapply(data$logt, length, integer(1)) == ni)) stop("Lengths of `logt` and `t` differ.", call. = FALSE)
  if (!all(vapply(data$Z, nrow, integer(1)) == ni)) stop("Rows of `Z` and lengths of `t` differ.", call. = FALSE)
  if (any(unlist(data$t, use.names = FALSE) <= 0)) stop("All survival times must be > 0.", call. = FALSE)
  if (any(!unlist(data$delta, use.names = FALSE) %in% c(0, 1))) stop("`delta` must be binary.", call. = FALSE)

  invisible(TRUE)
}

#' Validate MCMC controls
#' @keywords internal
validate_mcmc_control <- function(n_iter, burn, thin) {
  n_iter <- as.integer(n_iter)
  burn <- as.integer(burn)
  thin <- as.integer(thin)

  if (n_iter < 2L) stop("`n_iter` must be >= 2.", call. = FALSE)
  if (burn < 0L || burn >= n_iter) stop("`burn` must satisfy 0 <= burn < n_iter.", call. = FALSE)
  if (thin < 1L) stop("`thin` must be >= 1.", call. = FALSE)
  invisible(TRUE)
}

#' Current location-specific clustered coefficient
#' @keywords internal
current_beta_by_location <- function(state, m = length(state$k_of_i)) {
  state$beta[state$k_of_i[seq_len(m)]]
}

#' Compact acceptance rate helper
#' @keywords internal
acceptance_rate <- function(accept, tried) {
  ifelse(tried > 0, accept / tried, NA_real_)
}

#' @keywords internal
standardize_vector_list <- function(
    x,
    two_sd = FALSE
) {

  if (!is.list(x) || length(x) == 0L) {
    stop(
      "`x` must be a non-empty list.",
      call. = FALSE
    )
  }

  values <- unlist(
    x,
    use.names = FALSE
  )

  center <- mean(values)

  scale <- stats::sd(values)

  if (
    !is.finite(scale) ||
    scale <= 0
  ) {
    stop(
      "Cannot standardize a variable with zero or invalid SD.",
      call. = FALSE
    )
  }

  if (isTRUE(two_sd)) {
    scale <- 2 * scale
  }

  value <- lapply(
    x,
    function(z) {
      (z - center) / scale
    }
  )

  list(
    value = value,
    center = center,
    scale = scale
  )
}

#' @keywords internal
standardize_matrix_list <- function(
    x,
    two_sd = FALSE
) {

  if (!is.list(x) || length(x) == 0L) {
    stop(
      "`x` must be a non-empty list.",
      call. = FALSE
    )
  }

  X <- do.call(
    rbind,
    x
  )

  if (!is.matrix(X)) {
    X <- as.matrix(X)
  }

  p <- ncol(X)

  if (p == 0L) {
    return(
      list(
        value = x,
        center = numeric(0),
        scale = numeric(0)
      )
    )
  }

  center <- colMeans(X)

  scale <- apply(
    X,
    2L,
    stats::sd
  )

  if (
    any(!is.finite(scale)) ||
    any(scale <= 0)
  ) {
    stop(
      "Cannot standardize columns with zero or invalid SD.",
      call. = FALSE
    )
  }

  if (isTRUE(two_sd)) {
    scale <- 2 * scale
  }

  value <- lapply(
    x,
    function(z) {

      z <- as.matrix(z)

      sweep(
        sweep(
          z,
          2L,
          center,
          "-"
        ),
        2L,
        scale,
        "/"
      )
    }
  )

  list(
    value = value,
    center = center,
    scale = scale
  )
}
