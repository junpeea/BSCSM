#' Plot a fitted BSCSM object
#'
#' Produces diagnostic and posterior-summary plots while preserving the
#' distinction between marginal and representative-partition inference.
#'
#' @param x A fitted `bscsm_fit`.
#' @param type Plot type: `"K"`, `"effects"`, `"trace"`, `"acf"`, or `"swap"`.
#' @param partition For `type = "effects"`, either `"marginal"` or
#'   `"representative"`.
#' @param K Optional occupied cluster count for representative inference.
#' @param representative_method `"dahl"` or `"spectral"`.
#' @param parameter Parameter used by trace/ACF plots. Supported scalar
#'   parameters include `"K"`, `"loglik"`, `"lambda"`, `"gamma"`, `"tau2"`,
#'   and `"tau_beta"`. Use `"alpha1"`, `"alpha2"`, etc. for alpha coefficients.
#' @param probs Posterior interval probabilities.
#' @param hazard_ratio If TRUE, effect plots are shown on the hazard-ratio
#'   scale; otherwise on the log-hazard coefficient scale.
#' @param ... Additional graphical arguments passed to base graphics.
#' @return Invisibly returns the plotted data.
#' @export
plot.bscsm_fit <- function(
    x,
    type = c("K", "effects", "trace", "acf", "swap"),
    partition = c("marginal", "representative"),
    K = NULL,
    representative_method = c("dahl", "spectral"),
    parameter = "loglik",
    probs = c(0.025, 0.5, 0.975),
    hazard_ratio = FALSE,
    ...
) {
  type <- match.arg(type)
  partition <- match.arg(partition)
  representative_method <- match.arg(representative_method)

  switch(
    type,
    K = plot_bscsm_K(x, ...),
    effects = plot_bscsm_effects(
      x,
      partition = partition,
      K = K,
      representative_method = representative_method,
      probs = probs,
      hazard_ratio = hazard_ratio,
      ...
    ),
    trace = plot_bscsm_trace(x, parameter = parameter, ...),
    acf = plot_bscsm_acf(x, parameter = parameter, ...),
    swap = plot_bscsm_swap(x, ...)
  )
}

#' Plot posterior distribution of occupied K
#' @keywords internal
plot_bscsm_K <- function(object, ...) {
  kocc <- vapply(
    object$k_of_i,
    function(z) length(unique(z)),
    integer(1)
  )

  tab <- prop.table(table(kocc))
  kvals <- as.integer(names(tab))
  probs <- as.numeric(tab)

  graphics::barplot(
    height = probs,
    names.arg = kvals,
    xlab = "Occupied number of clusters (K)",
    ylab = "Posterior probability",
    main = "Posterior distribution of occupied K",
    ylim = c(0, max(probs) * 1.12),
    ...
  )

  invisible(data.frame(K = kvals, probability = probs))
}

#' Plot posterior effects
#' @keywords internal
plot_bscsm_effects <- function(
    object,
    partition = c("marginal", "representative"),
    K = NULL,
    representative_method = c("dahl", "spectral"),
    probs = c(0.025, 0.5, 0.975),
    hazard_ratio = FALSE,
    ...
) {
  partition <- match.arg(partition)
  representative_method <- match.arg(representative_method)

  if (partition == "marginal") {
    tab <- posterior_location_effects(object, probs = probs)
    title <- "Marginal location effects"
    xlab <- "Location"
  } else {
    part <- posterior_partition_effects(
      object,
      K = K,
      method = representative_method,
      probs = probs
    )
    tab <- part$location_effects
    title <- paste0(
      "Representative-partition effects (K = ",
      part$conditioned_on_K,
      ", ",
      part$representative_method,
      ")"
    )
    xlab <- "Location"
  }

  if (hazard_ratio) {
    est <- exp(tab$median)
    lo <- exp(tab$lower)
    hi <- exp(tab$upper)
    ref <- 1
    ylab <- "Hazard ratio"
  } else {
    est <- tab$median
    lo <- tab$lower
    hi <- tab$upper
    ref <- 0
    ylab <- "Log-hazard coefficient"
  }

  ylim <- range(c(lo, hi, ref), finite = TRUE)

  graphics::plot(
    tab$location,
    est,
    type = "n",
    xlab = xlab,
    ylab = ylab,
    main = title,
    ylim = ylim,
    ...
  )

  graphics::abline(h = ref, lty = 2)
  graphics::segments(
    x0 = tab$location,
    y0 = lo,
    x1 = tab$location,
    y1 = hi
  )
  graphics::points(tab$location, est, pch = 19)

  invisible(transform(
    tab,
    plotted_median = est,
    plotted_lower = lo,
    plotted_upper = hi
  ))
}

#' Plot a posterior trace
#' @keywords internal
plot_bscsm_trace <- function(object, parameter = "loglik", ...) {
  vals <- extract_bscsm_parameter(object, parameter)

  graphics::plot(
    seq_along(vals),
    vals,
    type = "l",
    xlab = "Saved posterior draw",
    ylab = parameter,
    main = paste("Trace:", parameter),
    ...
  )

  invisible(data.frame(draw = seq_along(vals), value = vals))
}

#' Plot posterior autocorrelation
#' @keywords internal
plot_bscsm_acf <- function(object, parameter = "loglik", ...) {
  vals <- extract_bscsm_parameter(object, parameter)

  out <- stats::acf(
    vals,
    main = paste("Autocorrelation:", parameter),
    ...
  )

  invisible(out)
}

#' Plot parallel-tempering swap acceptance
#' @keywords internal
plot_bscsm_swap <- function(object, ...) {
  if (!is.null(object$swap_by_chain) && nrow(object$swap_by_chain) > 0L) {
    tab <- object$swap_by_chain

    key <- paste(
      tab$lower_temperature,
      tab$upper_temperature,
      sep = "-"
    )

    aggregate_tab <- stats::aggregate(
      tab$swap_acceptance,
      by = list(pair = key),
      FUN = mean,
      na.rm = TRUE
    )
    names(aggregate_tab)[2L] <- "swap_acceptance"
  } else {
    tab <- bscsm_swap_diagnostics(object)
    if (!nrow(tab)) {
      stop(
        "No parallel-tempering swap diagnostics are available.",
        call. = FALSE
      )
    }

    aggregate_tab <- data.frame(
      pair = paste(
        tab$lower_temperature,
        tab$upper_temperature,
        sep = "-"
      ),
      swap_acceptance = tab$swap_acceptance
    )
  }

  graphics::barplot(
    height = aggregate_tab$swap_acceptance,
    names.arg = aggregate_tab$pair,
    xlab = "Adjacent temperature pair",
    ylab = "Swap acceptance rate",
    main = "Parallel-tempering swap acceptance",
    ylim = c(0, max(1, aggregate_tab$swap_acceptance, na.rm = TRUE)),
    ...
  )

  invisible(aggregate_tab)
}

#' Extract scalar posterior series for plotting
#' @keywords internal
extract_bscsm_parameter <- function(object, parameter) {
  scalar <- c("K", "loglik", "lambda", "gamma", "tau2", "tau_beta")

  if (parameter %in% scalar) {
    out <- object[[parameter]]
    if (is.null(out)) {
      stop("Parameter `", parameter, "` is not stored in the fit.",
           call. = FALSE)
    }
    return(as.numeric(out))
  }

  if (grepl("^alpha[0-9]+$", parameter)) {
    j <- as.integer(sub("^alpha", "", parameter))

    if (
      is.null(object$alpha) ||
        j < 1L ||
        j > ncol(object$alpha)
    ) {
      stop("Requested alpha coefficient is not stored in the fit.",
           call. = FALSE)
    }

    return(as.numeric(object$alpha[, j]))
  }

  stop(
    "Unsupported `parameter`. Use one of: ",
    paste(c(scalar, "alpha1", "alpha2", "..."), collapse = ", "),
    call. = FALSE
  )
}

#' Plot fixed-partition cluster effects
#'
#' Convenience plot that shows one posterior interval per cluster rather than
#' repeating the same interval at every location in that cluster.
#'
#' @param object A fitted `bscsm_fit`.
#' @param K Optional occupied K.
#' @param representative_method `"dahl"` or `"spectral"`.
#' @param probs Posterior interval probabilities.
#' @param hazard_ratio Plot on hazard-ratio scale if TRUE.
#' @param ... Additional base-graphics arguments.
#' @return Invisibly returns cluster-level summary data.
#' @export
plot_partition_effects <- function(
    object,
    K = NULL,
    representative_method = c("dahl", "spectral"),
    probs = c(0.025, 0.5, 0.975),
    hazard_ratio = FALSE,
    ...
) {
  representative_method <- match.arg(representative_method)

  part <- posterior_partition_effects(
    object,
    K = K,
    method = representative_method,
    probs = probs
  )

  tab <- part$cluster_effects

  if (hazard_ratio) {
    est <- exp(tab$median)
    lo <- exp(tab$lower)
    hi <- exp(tab$upper)
    ref <- 1
    ylab <- "Hazard ratio"
  } else {
    est <- tab$median
    lo <- tab$lower
    hi <- tab$upper
    ref <- 0
    ylab <- "Log-hazard coefficient"
  }

  graphics::plot(
    tab$cluster,
    est,
    type = "n",
    xaxt = "n",
    xlab = "Representative cluster",
    ylab = ylab,
    main = paste0(
      "Cluster effects conditional on K = ",
      part$conditioned_on_K
    ),
    ylim = range(c(lo, hi, ref), finite = TRUE),
    ...
  )

  graphics::axis(1, at = tab$cluster, labels = tab$cluster)
  graphics::abline(h = ref, lty = 2)
  graphics::segments(
    tab$cluster,
    lo,
    tab$cluster,
    hi
  )
  graphics::points(tab$cluster, est, pch = 19)

  invisible(tab)
}
