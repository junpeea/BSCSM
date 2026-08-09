# ============================================================
# BSCSM posterior-output comparison utilities
#
# Purpose:
#   Compare posterior output from the frozen manuscript
#   implementation with output from the public BSCSM package.
#
# This script contains no manuscript-specific fitting code.
# ============================================================


# ------------------------------------------------------------
# 1. Small utilities
# ------------------------------------------------------------

`%||%` <- function(x, y) {
  if (is.null(x)) y else x
}


validation_safe_numeric <- function(x) {

  if (is.null(x)) {
    return(numeric(0))
  }

  as.numeric(x)
}


validation_rmse <- function(x, y) {

  ok <- is.finite(x) & is.finite(y)

  if (!any(ok)) {
    return(NA_real_)
  }

  sqrt(
    mean(
      (x[ok] - y[ok])^2
    )
  )
}


validation_max_abs <- function(x, y) {

  ok <- is.finite(x) & is.finite(y)

  if (!any(ok)) {
    return(NA_real_)
  }

  max(
    abs(
      x[ok] - y[ok]
    )
  )
}


validation_relative_difference <- function(
    reference,
    package,
    eps = 1e-12
) {

  abs(package - reference) /
    max(
      abs(reference),
      eps
    )
}


validation_correlation <- function(x, y) {

  ok <- is.finite(x) & is.finite(y)

  if (sum(ok) < 2L) {
    return(NA_real_)
  }

  stats::cor(
    x[ok],
    y[ok]
  )
}


# ------------------------------------------------------------
# 2. Convert partition storage to a list of integer vectors
# ------------------------------------------------------------

as_partition_draw_list <- function(x) {

  if (is.null(x)) {
    stop(
      "Partition draws are missing.",
      call. = FALSE
    )
  }

  if (is.matrix(x)) {

    return(
      lapply(
        seq_len(nrow(x)),
        function(s) {
          as.integer(x[s, ])
        }
      )
    )
  }

  if (is.data.frame(x)) {

    x <- as.matrix(x)

    return(
      lapply(
        seq_len(nrow(x)),
        function(s) {
          as.integer(x[s, ])
        }
      )
    )
  }

  if (is.list(x)) {

    return(
      lapply(
        x,
        as.integer
      )
    )
  }

  stop(
    "Unsupported partition-draw format.",
    call. = FALSE
  )
}


# ------------------------------------------------------------
# 3. Occupied K
# ------------------------------------------------------------

occupied_K_from_partitions <- function(k_of_i) {

  draws <- as_partition_draw_list(
    k_of_i
  )

  vapply(
    draws,
    function(z) {
      length(
        unique(z)
      )
    },
    integer(1)
  )
}


# ------------------------------------------------------------
# 4. Extract occupied K from a fit
# ------------------------------------------------------------

extract_validation_K <- function(fit) {

  if (!is.null(fit$k_of_i)) {

    return(
      occupied_K_from_partitions(
        fit$k_of_i
      )
    )
  }

  if (!is.null(fit$cluster)) {

    return(
      occupied_K_from_partitions(
        fit$cluster
      )
    )
  }

  if (!is.null(fit$K)) {

    warning(
      "Using stored `K` because partition draws were unavailable. ",
      "Occupied K is preferred.",
      call. = FALSE
    )

    return(
      as.integer(fit$K)
    )
  }

  stop(
    "Could not extract K from fitted object.",
    call. = FALSE
  )
}


# ------------------------------------------------------------
# 5. Posterior P(K)
# ------------------------------------------------------------

posterior_K_distribution <- function(fit) {

  K <- extract_validation_K(
    fit
  )

  tab <- table(K)

  data.frame(
    K = as.integer(
      names(tab)
    ),
    probability = as.numeric(
      tab / sum(tab)
    ),
    stringsAsFactors = FALSE
  )
}


# ------------------------------------------------------------
# 6. Compare posterior P(K)
# ------------------------------------------------------------

compare_posterior_K <- function(
    reference_fit,
    package_fit,
    tolerance = 0.05
) {

  ref <- posterior_K_distribution(
    reference_fit
  )

  pkg <- posterior_K_distribution(
    package_fit
  )

  all_K <- sort(
    unique(
      c(
        ref$K,
        pkg$K
      )
    )
  )

  ref_prob <- setNames(
    ref$probability,
    ref$K
  )

  pkg_prob <- setNames(
    pkg$probability,
    pkg$K
  )

  out <- data.frame(
    K = all_K,
    reference = vapply(
      all_K,
      function(k) {
        ref_prob[
          as.character(k)
        ] %||% 0
      },
      numeric(1)
    ),
    package = vapply(
      all_K,
      function(k) {
        pkg_prob[
          as.character(k)
        ] %||% 0
      },
      numeric(1)
    )
  )

  out$reference[
    is.na(out$reference)
  ] <- 0

  out$package[
    is.na(out$package)
  ] <- 0

  out$difference <-
    out$package -
    out$reference

  max_abs <- max(
    abs(out$difference)
  )

  list(
    table = out,
    max_abs_difference = max_abs,
    tolerance = tolerance,
    passed =
      is.finite(max_abs) &&
      max_abs <= tolerance
  )
}


# ------------------------------------------------------------
# 7. Posterior summary helper
# ------------------------------------------------------------

posterior_draw_summary <- function(
    draws,
    probs = c(
      0.025,
      0.50,
      0.975
    )
) {

  draws <- as.matrix(
    draws
  )

  if (!nrow(draws) || !ncol(draws)) {
    stop(
      "`draws` must contain posterior samples.",
      call. = FALSE
    )
  }

  means <- colMeans(
    draws,
    na.rm = TRUE
  )

  sds <- apply(
    draws,
    2,
    stats::sd,
    na.rm = TRUE
  )

  qs <- apply(
    draws,
    2,
    stats::quantile,
    probs = probs,
    na.rm = TRUE,
    names = FALSE
  )

  if (is.null(dim(qs))) {
    qs <- matrix(
      qs,
      nrow = length(probs)
    )
  }

  data.frame(
    parameter = colnames(draws) %||%
      paste0(
        "parameter_",
        seq_len(ncol(draws))
      ),
    mean = means,
    sd = sds,
    lower = qs[1, ],
    median = qs[2, ],
    upper = qs[3, ],
    stringsAsFactors = FALSE
  )
}


# ------------------------------------------------------------
# 8. Extract beta-location draws
# ------------------------------------------------------------

extract_beta_location_draws <- function(fit) {

  candidates <- c(
    "beta_loc",
    "beta_location",
    "beta_i"
  )

  for (nm in candidates) {

    if (!is.null(fit[[nm]])) {

      ans <- as.matrix(
        fit[[nm]]
      )

      if (is.null(colnames(ans))) {
        colnames(ans) <- paste0(
          "location_",
          seq_len(ncol(ans))
        )
      }

      return(ans)
    }
  }

  stop(
    paste(
      "Could not locate location-specific beta draws.",
      "Expected one of:",
      paste(candidates, collapse = ", ")
    ),
    call. = FALSE
  )
}


# ------------------------------------------------------------
# 9. Compare marginal beta-location effects
# ------------------------------------------------------------

compare_beta_location <- function(
    reference_fit,
    package_fit,
    tolerance = 0.05,
    probs = c(
      0.025,
      0.50,
      0.975
    )
) {

  ref_draws <- extract_beta_location_draws(
    reference_fit
  )

  pkg_draws <- extract_beta_location_draws(
    package_fit
  )

  if (ncol(ref_draws) != ncol(pkg_draws)) {
    stop(
      "Reference and package beta-location dimensions differ.",
      call. = FALSE
    )
  }

  ref <- posterior_draw_summary(
    ref_draws,
    probs = probs
  )

  pkg <- posterior_draw_summary(
    pkg_draws,
    probs = probs
  )

  out <- data.frame(
    location = seq_len(
      nrow(ref)
    ),

    reference_mean =
      ref$mean,

    package_mean =
      pkg$mean,

    mean_difference =
      pkg$mean -
      ref$mean,

    reference_sd =
      ref$sd,

    package_sd =
      pkg$sd,

    reference_median =
      ref$median,

    package_median =
      pkg$median,

    reference_lower =
      ref$lower,

    package_lower =
      pkg$lower,

    reference_upper =
      ref$upper,

    package_upper =
      pkg$upper
  )

  rmse <- validation_rmse(
    out$reference_mean,
    out$package_mean
  )

  list(
    table = out,
    mean_rmse = rmse,
    mean_correlation =
      validation_correlation(
        out$reference_mean,
        out$package_mean
      ),
    tolerance = tolerance,
    passed =
      is.finite(rmse) &&
      rmse <= tolerance
  )
}


# ------------------------------------------------------------
# 10. Extract alpha draws
# ------------------------------------------------------------

extract_alpha_draws <- function(fit) {

  if (is.null(fit$alpha)) {
    stop(
      "`alpha` posterior draws are missing.",
      call. = FALSE
    )
  }

  alpha <- as.matrix(
    fit$alpha
  )

  if (is.null(colnames(alpha))) {

    colnames(alpha) <- paste0(
      "alpha_",
      seq_len(ncol(alpha))
    )
  }

  alpha
}


# ------------------------------------------------------------
# 11. Compare alpha
# ------------------------------------------------------------

compare_alpha <- function(
    reference_fit,
    package_fit,
    tolerance = 0.05,
    probs = c(
      0.025,
      0.50,
      0.975
    )
) {

  ref <- posterior_draw_summary(
    extract_alpha_draws(
      reference_fit
    ),
    probs = probs
  )

  pkg <- posterior_draw_summary(
    extract_alpha_draws(
      package_fit
    ),
    probs = probs
  )

  if (nrow(ref) != nrow(pkg)) {
    stop(
      "Reference and package alpha dimensions differ.",
      call. = FALSE
    )
  }

  out <- data.frame(
    parameter = ref$parameter,

    reference_mean =
      ref$mean,

    package_mean =
      pkg$mean,

    mean_difference =
      pkg$mean -
      ref$mean,

    reference_sd =
      ref$sd,

    package_sd =
      pkg$sd,

    reference_median =
      ref$median,

    package_median =
      pkg$median,

    reference_lower =
      ref$lower,

    package_lower =
      pkg$lower,

    reference_upper =
      ref$upper,

    package_upper =
      pkg$upper
  )

  max_abs <- validation_max_abs(
    out$reference_mean,
    out$package_mean
  )

  list(
    table = out,
    max_abs_mean_difference = max_abs,
    tolerance = tolerance,
    passed =
      is.finite(max_abs) &&
      max_abs <= tolerance
  )
}


# ------------------------------------------------------------
# 12. Extract frailty draws
# ------------------------------------------------------------

extract_frailty_draws <- function(fit) {

  candidates <- c(
    "v",
    "frailty"
  )

  for (nm in candidates) {

    if (!is.null(fit[[nm]])) {

      v <- as.matrix(
        fit[[nm]]
      )

      if (is.null(colnames(v))) {

        colnames(v) <- paste0(
          "location_",
          seq_len(ncol(v))
        )
      }

      return(v)
    }
  }

  stop(
    "Could not locate frailty posterior draws.",
    call. = FALSE
  )
}


# ------------------------------------------------------------
# 13. Compare frailties
# ------------------------------------------------------------

compare_frailty <- function(
    reference_fit,
    package_fit,
    correlation_min = 0.95,
    rmse_tolerance = 0.10,
    probs = c(
      0.025,
      0.50,
      0.975
    )
) {

  ref <- posterior_draw_summary(
    extract_frailty_draws(
      reference_fit
    ),
    probs = probs
  )

  pkg <- posterior_draw_summary(
    extract_frailty_draws(
      package_fit
    ),
    probs = probs
  )

  if (nrow(ref) != nrow(pkg)) {
    stop(
      "Reference and package frailty dimensions differ.",
      call. = FALSE
    )
  }

  out <- data.frame(
    location = seq_len(
      nrow(ref)
    ),

    reference_mean =
      ref$mean,

    package_mean =
      pkg$mean,

    difference =
      pkg$mean -
      ref$mean,

    reference_sd =
      ref$sd,

    package_sd =
      pkg$sd,

    reference_lower =
      ref$lower,

    package_lower =
      pkg$lower,

    reference_upper =
      ref$upper,

    package_upper =
      pkg$upper
  )

  corr <- validation_correlation(
    out$reference_mean,
    out$package_mean
  )

  rmse <- validation_rmse(
    out$reference_mean,
    out$package_mean
  )

  list(
    table = out,

    correlation = corr,

    rmse = rmse,

    correlation_min =
      correlation_min,

    rmse_tolerance =
      rmse_tolerance,

    passed =
      is.finite(corr) &&
      is.finite(rmse) &&
      corr >= correlation_min &&
      rmse <= rmse_tolerance
  )
}


# ------------------------------------------------------------
# 14. Generic scalar posterior comparison
# ------------------------------------------------------------

compare_scalar_parameter <- function(
    reference_fit,
    package_fit,
    parameter,
    mean_tolerance = 0.05,
    median_tolerance = 0.05
) {

  ref <- validation_safe_numeric(
    reference_fit[[parameter]]
  )

  pkg <- validation_safe_numeric(
    package_fit[[parameter]]
  )

  if (!length(ref) || !length(pkg)) {

    return(
      list(
        parameter = parameter,
        available = FALSE,
        passed = NA
      )
    )
  }

  ref_mean <- mean(
    ref,
    na.rm = TRUE
  )

  pkg_mean <- mean(
    pkg,
    na.rm = TRUE
  )

  ref_median <- stats::median(
    ref,
    na.rm = TRUE
  )

  pkg_median <- stats::median(
    pkg,
    na.rm = TRUE
  )

  mean_diff <-
    pkg_mean -
    ref_mean

  median_diff <-
    pkg_median -
    ref_median

  list(
    parameter = parameter,
    available = TRUE,

    reference_mean =
      ref_mean,

    package_mean =
      pkg_mean,

    mean_difference =
      mean_diff,

    reference_median =
      ref_median,

    package_median =
      pkg_median,

    median_difference =
      median_diff,

    mean_tolerance =
      mean_tolerance,

    median_tolerance =
      median_tolerance,

    passed =
      abs(mean_diff) <= mean_tolerance &&
      abs(median_diff) <= median_tolerance
  )
}


# ------------------------------------------------------------
# 15. Normalize named rate objects
# ------------------------------------------------------------

normalize_rate_object <- function(x) {

  if (is.null(x)) {
    return(
      data.frame(
        name = character(0),
        rate = numeric(0)
      )
    )
  }

  if (is.data.frame(x)) {

    nm_candidates <- intersect(
      names(x),
      c(
        "move",
        "parameter",
        "name",
        "pair"
      )
    )

    rate_candidates <- intersect(
      names(x),
      c(
        "rate",
        "acceptance_rate",
        "swap_rate"
      )
    )

    if (
      length(nm_candidates) &&
      length(rate_candidates)
    ) {

      return(
        data.frame(
          name = as.character(
            x[[nm_candidates[1]]]
          ),
          rate = as.numeric(
            x[[rate_candidates[1]]]
          )
        )
      )
    }
  }

  if (
    is.numeric(x) &&
    !is.null(names(x))
  ) {

    return(
      data.frame(
        name = names(x),
        rate = as.numeric(x)
      )
    )
  }

  stop(
    "Unsupported acceptance/swap-rate format.",
    call. = FALSE
  )
}


# ------------------------------------------------------------
# 16. Extract acceptance summary
# ------------------------------------------------------------

extract_acceptance_rates <- function(fit) {

  candidates <- c(
    "acceptance_summary",
    "acceptance",
    "acceptance_rates"
  )

  for (nm in candidates) {

    if (!is.null(fit[[nm]])) {

      return(
        normalize_rate_object(
          fit[[nm]]
        )
      )
    }
  }

  data.frame(
    name = character(0),
    rate = numeric(0)
  )
}


# ------------------------------------------------------------
# 17. Compare acceptance rates
# ------------------------------------------------------------

compare_acceptance_rates <- function(
    reference_fit,
    package_fit,
    tolerance = 0.10
) {

  ref <- extract_acceptance_rates(
    reference_fit
  )

  pkg <- extract_acceptance_rates(
    package_fit
  )

  if (!nrow(ref) || !nrow(pkg)) {

    return(
      list(
        table = data.frame(),
        max_abs_difference = NA_real_,
        tolerance = tolerance,
        passed = NA
      )
    )
  }

  names(ref)[2] <- "reference"
  names(pkg)[2] <- "package"

  out <- merge(
    ref,
    pkg,
    by = "name",
    all = TRUE
  )

  out$difference <-
    out$package -
    out$reference

  max_abs <- max(
    abs(out$difference),
    na.rm = TRUE
  )

  if (!is.finite(max_abs)) {
    max_abs <- NA_real_
  }

  list(
    table = out,
    max_abs_difference = max_abs,
    tolerance = tolerance,
    passed =
      if (is.na(max_abs)) {
        NA
      } else {
        max_abs <= tolerance
      }
  )
}


# ------------------------------------------------------------
# 18. Extract swap rates
# ------------------------------------------------------------

extract_swap_rates <- function(fit) {

  candidates <- c(
    "swap_summary",
    "swap_rates",
    "swap_acceptance"
  )

  for (nm in candidates) {

    if (!is.null(fit[[nm]])) {

      return(
        normalize_rate_object(
          fit[[nm]]
        )
      )
    }
  }

  data.frame(
    name = character(0),
    rate = numeric(0)
  )
}


# ------------------------------------------------------------
# 19. Compare swap rates
# ------------------------------------------------------------

compare_swap_rates <- function(
    reference_fit,
    package_fit,
    tolerance = 0.10
) {

  ref <- extract_swap_rates(
    reference_fit
  )

  pkg <- extract_swap_rates(
    package_fit
  )

  if (!nrow(ref) || !nrow(pkg)) {

    return(
      list(
        table = data.frame(),
        max_abs_difference = NA_real_,
        tolerance = tolerance,
        passed = NA
      )
    )
  }

  names(ref)[2] <- "reference"
  names(pkg)[2] <- "package"

  out <- merge(
    ref,
    pkg,
    by = "name",
    all = TRUE
  )

  out$difference <-
    out$package -
    out$reference

  max_abs <- max(
    abs(out$difference),
    na.rm = TRUE
  )

  if (!is.finite(max_abs)) {
    max_abs <- NA_real_
  }

  list(
    table = out,
    max_abs_difference = max_abs,
    tolerance = tolerance,
    passed =
      if (is.na(max_abs)) {
        NA
      } else {
        max_abs <= tolerance
      }
  )
}


# ------------------------------------------------------------
# 20. Extract scalar predictive criterion
# ------------------------------------------------------------

extract_predictive_metric <- function(
    fit,
    metric
) {

  aliases <- switch(
    tolower(metric),

    lppd = c(
      "LPPD",
      "lppd"
    ),

    lpml = c(
      "LPML",
      "lpml"
    ),

    metric
  )

  for (nm in aliases) {

    if (!is.null(fit[[nm]])) {

      val <- as.numeric(
        fit[[nm]]
      )

      if (length(val)) {
        return(val[1])
      }
    }
  }

  NA_real_
}


# ------------------------------------------------------------
# 21. Compare LPML/LPPD
# ------------------------------------------------------------

compare_predictive_metrics <- function(
    reference_fit,
    package_fit,
    lppd_tolerance = 0.005,
    lpml_tolerance = 0.005
) {

  metrics <- c(
    "LPPD",
    "LPML"
  )

  tolerance <- c(
    LPPD = lppd_tolerance,
    LPML = lpml_tolerance
  )

  out <- do.call(
    rbind,
    lapply(
      metrics,
      function(metric) {

        ref <- extract_predictive_metric(
          reference_fit,
          metric
        )

        pkg <- extract_predictive_metric(
          package_fit,
          metric
        )

        rel <- if (
          is.finite(ref) &&
          is.finite(pkg)
        ) {
          validation_relative_difference(
            ref,
            pkg
          )
        } else {
          NA_real_
        }

        data.frame(
          metric = metric,
          reference = ref,
          package = pkg,
          difference = pkg - ref,
          relative_difference = rel,
          tolerance =
            tolerance[[metric]],
          passed =
            if (is.na(rel)) {
              NA
            } else {
              rel <= tolerance[[metric]]
            }
        )
      }
    )
  )

  list(
    table = out,
    passed =
      if (all(is.na(out$passed))) {
        NA
      } else {
        all(
          out$passed[
            !is.na(out$passed)
          ]
        )
      }
  )
}


# ------------------------------------------------------------
# 22. Compare scalar model parameters
# ------------------------------------------------------------

compare_scalar_parameters <- function(
    reference_fit,
    package_fit,
    parameters = c(
      "lambda",
      "gamma",
      "tau2",
      "tau_beta"
    ),
    mean_tolerance = 0.05,
    median_tolerance = 0.05
) {

  ans <- lapply(
    parameters,
    function(parameter) {

      compare_scalar_parameter(
        reference_fit =
          reference_fit,

        package_fit =
          package_fit,

        parameter =
          parameter,

        mean_tolerance =
          mean_tolerance,

        median_tolerance =
          median_tolerance
      )
    }
  )

  rows <- lapply(
    ans,
    function(x) {

      data.frame(
        parameter =
          x$parameter,

        available =
          x$available,

        reference_mean =
          x$reference_mean %||% NA_real_,

        package_mean =
          x$package_mean %||% NA_real_,

        mean_difference =
          x$mean_difference %||% NA_real_,

        reference_median =
          x$reference_median %||% NA_real_,

        package_median =
          x$package_median %||% NA_real_,

        median_difference =
          x$median_difference %||% NA_real_,

        passed =
          x$passed %||% NA
      )
    }
  )

  out <- do.call(
    rbind,
    rows
  )

  list(
    table = out,

    passed =
      if (all(is.na(out$passed))) {
        NA
      } else {
        all(
          out$passed[
            !is.na(out$passed)
          ]
        )
      }
  )
}


# ------------------------------------------------------------
# 23. Main posterior comparison function
# ------------------------------------------------------------

compare_posterior_outputs <- function(
    reference_fit,
    package_fit,
    tolerances,
    probs = c(
      0.025,
      0.50,
      0.975
    )
) {

  K_result <- compare_posterior_K(
    reference_fit,
    package_fit,
    tolerance =
      tolerances$pK_max_abs
  )

  beta_result <- compare_beta_location(
    reference_fit,
    package_fit,
    tolerance =
      tolerances$beta_mean_rmse,
    probs = probs
  )

  alpha_result <- compare_alpha(
    reference_fit,
    package_fit,
    tolerance =
      tolerances$alpha_mean_max_abs,
    probs = probs
  )

  frailty_result <- compare_frailty(
    reference_fit,
    package_fit,
    correlation_min =
      tolerances$frailty_correlation_min,
    rmse_tolerance =
      tolerances$frailty_rmse,
    probs = probs
  )

  scalar_result <-
    compare_scalar_parameters(
      reference_fit,
      package_fit,
      mean_tolerance =
        tolerances$scalar_mean_max_abs,
      median_tolerance =
        tolerances$scalar_median_max_abs
    )

  acceptance_result <-
    compare_acceptance_rates(
      reference_fit,
      package_fit,
      tolerance =
        tolerances$acceptance_max_abs
    )

  swap_result <-
    compare_swap_rates(
      reference_fit,
      package_fit,
      tolerance =
        tolerances$swap_max_abs
    )

  predictive_result <-
    compare_predictive_metrics(
      reference_fit,
      package_fit,
      lppd_tolerance =
        tolerances$lppd_relative,
      lpml_tolerance =
        tolerances$lpml_relative
    )

  required_pass <- c(
    K = K_result$passed,
    beta = beta_result$passed,
    alpha = alpha_result$passed,
    frailty = frailty_result$passed,
    scalar = scalar_result$passed
  )

  optional_pass <- c(
    acceptance =
      acceptance_result$passed,

    swaps =
      swap_result$passed,

    predictive =
      predictive_result$passed
  )

  overall_passed <-
    all(required_pass) &&
    all(
      optional_pass[
        !is.na(optional_pass)
      ]
    )

  list(

    passed =
      overall_passed,

    required_pass =
      required_pass,

    optional_pass =
      optional_pass,

    posterior_K =
      K_result,

    beta =
      beta_result,

    alpha =
      alpha_result,

    frailty =
      frailty_result,

    scalar_parameters =
      scalar_result,

    acceptance =
      acceptance_result,

    swaps =
      swap_result,

    predictive =
      predictive_result
  )
}
