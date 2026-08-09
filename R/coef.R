#' Extract BSCSM posterior coefficient summaries
#'
#' Provides a coefficient-oriented interface while preserving the distinction
#' between marginal inference and fixed representative-partition inference.
#'
#' @param object A fitted `bscsm_fit`.
#' @param partition `"marginal"` or `"representative"`.
#' @param component Which coefficients to return. For marginal inference,
#'   choices are `"location"`, `"alpha"`, or `"all"`. For representative
#'   inference, choices are `"cluster"`, `"location"`, `"alpha"`, or `"all"`.
#' @param K Optional occupied cluster count for representative inference.
#' @param representative_method `"dahl"` or `"spectral"`.
#' @param probs Posterior quantile probabilities.
#' @param ... Reserved for future methods.
#' @return A data frame, or a named list of coefficient tables when
#'   `component = "all"`.
#' @export
coef.bscsm_fit <- function(
    object,
    partition = c("marginal", "representative"),
    component = NULL,
    K = NULL,
    representative_method = c("dahl", "spectral"),
    probs = c(0.025, 0.5, 0.975),
    ...
) {
  if (!inherits(object, "bscsm_fit")) {
    stop("`object` must inherit from class `bscsm_fit`.", call. = FALSE)
  }

  partition <- match.arg(partition)
  representative_method <- match.arg(representative_method)
  probs <- validate_summary_probs(probs)

  if (is.null(component)) {
    component <- if (partition == "marginal") "location" else "cluster"
  }

  allowed <- if (partition == "marginal") {
    c("location", "alpha", "all")
  } else {
    c("cluster", "location", "alpha", "all")
  }

  component <- match.arg(component, allowed)

  alpha_tab <- posterior_alpha_effects(object, probs = probs)

  if (partition == "marginal") {
    loc_tab <- posterior_location_effects(object, probs = probs)

    if (component == "location") return(loc_tab)
    if (component == "alpha") return(alpha_tab)

    return(structure(
      list(
        location = loc_tab,
        alpha = alpha_tab
      ),
      inference = "marginal",
      integrates_over_partition_uncertainty = TRUE
    ))
  }

  part <- posterior_partition_effects(
    object = object,
    K = K,
    method = representative_method,
    probs = probs
  )

  if (component == "cluster") return(part$cluster_effects)
  if (component == "location") return(part$location_effects)
  if (component == "alpha") return(alpha_tab)

  structure(
    list(
      cluster = part$cluster_effects,
      location = part$location_effects,
      alpha = alpha_tab,
      partition = list(
        conditioned_on_K = part$conditioned_on_K,
        representative_method = part$representative_method,
        representative_labels = part$representative_labels,
        n_retained_draws = part$n_retained_draws,
        partition_probability_unconditional =
          part$partition_probability_unconditional,
        partition_probability_given_K =
          part$partition_probability_given_K
      )
    ),
    inference = "representative",
    integrates_over_partition_uncertainty = FALSE
  )
}

#' Summarize global regression coefficients
#'
#' These coefficients are common across spatial locations and are not
#' cluster-specific. Their posterior summaries use all stored target-chain
#' draws and therefore do not require conditioning on a representative
#' spatial partition.
#'
#' @param object A fitted `bscsm_fit`.
#' @param probs Posterior quantile probabilities.
#' @return Data frame with posterior summaries for alpha coefficients.
#' @export
posterior_alpha_effects <- function(
    object,
    probs = c(0.025, 0.5, 0.975)
) {
  if (!inherits(object, "bscsm_fit")) {
    stop("`object` must inherit from class `bscsm_fit`.", call. = FALSE)
  }

  A <- object$alpha
  if (is.null(A) || !is.matrix(A)) {
    stop("The fitted object does not contain posterior `alpha` draws.",
         call. = FALSE)
  }

  probs <- validate_summary_probs(probs)

  if (ncol(A) == 0L) {
    return(data.frame(
      term = character(0),
      mean = numeric(0),
      sd = numeric(0),
      lower = numeric(0),
      median = numeric(0),
      upper = numeric(0),
      probability_positive = numeric(0),
      probability_negative = numeric(0),
      hazard_ratio_mean = numeric(0),
      hazard_ratio_median = numeric(0)
    ))
  }

  q <- apply(
    A,
    2L,
    stats::quantile,
    probs = probs,
    na.rm = TRUE,
    names = FALSE
  )

  if (is.vector(q)) {
    q <- matrix(q, nrow = length(probs))
  }

  med_row <- which.min(abs(probs - 0.5))

  term_names <- colnames(A)
  if (is.null(term_names)) {
    term_names <- paste0("alpha", seq_len(ncol(A)))
  }

  data.frame(
    term = term_names,
    mean = colMeans(A, na.rm = TRUE),
    sd = apply(A, 2L, stats::sd, na.rm = TRUE),
    lower = q[1L, ],
    median = q[med_row, ],
    upper = q[length(probs), ],
    probability_positive = colMeans(A > 0, na.rm = TRUE),
    probability_negative = colMeans(A < 0, na.rm = TRUE),
    hazard_ratio_mean = colMeans(exp(A), na.rm = TRUE),
    hazard_ratio_median = exp(q[med_row, ]),
    row.names = NULL
  )
}
