#' Print a BSCSM Fit
#'
#' @param x An object of class `"bscsm_fit"`.
#' @param ... Additional arguments. Currently unused.
#'
#' @return `x`, invisibly.
#'
#' @method print bscsm_fit
#' @export
print.BSCSM <- function(x, ...) {

  cat("Bayesian Spatially Clustered Survival Model\n")
  cat("===========================================\n\n")

  if (!is.null(x$call)) {
    cat("Call:\n")
    print(x$call)
    cat("\n")
  }

  cat("Observations:", x$n_observations, "\n")
  cat("Spatial areas:", x$n_areas, "\n")
  cat("MCMC chains:", x$n_chains, "\n")

  if (!is.null(x$posterior$modal_K)) {
    cat("Posterior modal K:", x$posterior$modal_K, "\n")
  }

  invisible(x)
}
