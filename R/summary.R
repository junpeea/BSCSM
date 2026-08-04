#' Summarize a fitted BSCSM model
#'
#' @param object A fitted `"BSCSM"` object.
#' @param level Credible interval probability.
#' @param ... Additional arguments.
#'
#' @return An object of class `"summary.BSCSM"`.
#' @export
summary.BSCSM <- function(object, level = 0.95, ...) {

  if (!inherits(object, "BSCSM")) {
    stop("`object` must inherit from class \"BSCSM\".", call. = FALSE)
  }

  ans <- list(
    call = object$call,
    fixed_effects = summarize_fixed_effects(object, level = level),
    number_of_clusters = summarize_K(object),
    clustered_effects = summarize_clustered_effects(
      object,
      level = level
    ),
    acceptance = object$acceptance,
    convergence = object$convergence
  )

  class(ans) <- "summary.BSCSM"

  ans
}

#' @export
print.summary.BSCSM <- function(x, ...) {
  cat("Posterior summary for BSCSM\n\n")
  print(x$fixed_effects)
  cat("\nPosterior distribution of K:\n")
  print(x$number_of_clusters)
  invisible(x)
}
