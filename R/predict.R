#' Posterior summaries of location-specific clustered effects
#'
#' @param object A fitted BSCSM object.
#' @param probs Credible interval probabilities.
#' @return Data frame with location-specific posterior summaries.
#' @export
bscsm_beta_summary <- function(object, probs = c(0.025, 0.5, 0.975)) {
  B <- object$beta_loc
  if (is.null(B)) stop("Fit does not contain `beta_loc`.", call. = FALSE)

  q <- apply(B, 2, stats::quantile, probs = probs, na.rm = TRUE)
  data.frame(
    location = seq_len(ncol(B)),
    mean = colMeans(B, na.rm = TRUE),
    sd = apply(B, 2, stats::sd, na.rm = TRUE),
    lower = q[1, ],
    median = q[2, ],
    upper = q[3, ],
    hazard_ratio_median = exp(q[2, ]),
    row.names = NULL
  )
}

#' Predict relative hazard or survival under posterior draws
#'
#' @param object A fitted BSCSM object.
#' @param newdata Data frame with columns `location`, `x`, and optionally
#'   fixed-effect columns represented by `Z`.
#' @param Z Optional numeric matrix aligned with `newdata`.
#' @param times Optional positive times. If omitted, returns relative hazards.
#' @param type `"relative_hazard"` or `"survival"`.
#' @param summary Return posterior mean/median/interval if TRUE.
#' @return Matrix of draws or summarized data frame.
#' @export
predict_bscsm <- function(
    object,
    newdata,
    Z = NULL,
    times = NULL,
    type = c("relative_hazard", "survival"),
    summary = TRUE
) {
  type <- match.arg(type)
  if (!all(c("location", "x") %in% names(newdata))) {
    stop("`newdata` must contain `location` and `x`.", call. = FALSE)
  }

  loc <- as.integer(newdata$location)
  x <- as.numeric(newdata$x)
  if (any(loc < 1L | loc > ncol(object$beta_loc))) stop("Invalid location.", call. = FALSE)

  nd <- nrow(newdata)
  ns <- nrow(object$beta_loc)

  if (is.null(Z)) {
    Z <- matrix(0, nd, ncol(object$alpha))
  } else {
    Z <- as.matrix(Z)
    if (nrow(Z) != nd || ncol(Z) != ncol(object$alpha)) {
      stop("`Z` dimensions must be nrow(newdata) x number of alpha coefficients.", call. = FALSE)
    }
  }

  eta <- matrix(NA_real_, ns, nd)
  for (s in seq_len(ns)) {
    eta[s, ] <- x * object$beta_loc[s, loc] +
      as.numeric(Z %*% object$alpha[s, ]) +
      object$v[s, loc]
  }

  if (type == "relative_hazard") {
    pred <- safe_exp(eta)
  } else {
    if (is.null(times)) stop("`times` is required for survival prediction.", call. = FALSE)
    if (length(times) == 1L) times <- rep(times, nd)
    if (length(times) != nd || any(times <= 0)) stop("Invalid `times`.", call. = FALSE)

    pred <- matrix(NA_real_, ns, nd)
    for (s in seq_len(ns)) {
      H <- object$lambda[s] * times^object$gamma[s] * safe_exp(eta[s, ])
      pred[s, ] <- exp(-H)
    }
  }

  if (!isTRUE(summary)) return(pred)

  q <- apply(pred, 2, stats::quantile, probs = c(0.025, 0.5, 0.975), na.rm = TRUE)
  data.frame(
    newdata,
    mean = colMeans(pred, na.rm = TRUE),
    lower = q[1, ],
    median = q[2, ],
    upper = q[3, ],
    row.names = NULL
  )
}

#' Predict from a BSCSM Fit
#'
#' @param object A fitted object of class `"bscsm_fit"`.
#' @param newdata Optional new data for prediction.
#' @param ... Additional arguments.
#'
#' @return Prediction object.
#' @export
predict.bscsm_fit <- function(object, newdata, ...) {
  predict_bscsm(object, newdata = newdata, ...)
}
