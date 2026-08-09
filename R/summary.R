#' Summarize posterior location-specific effects
#'
#' Computes the marginal posterior distribution of the spatially varying
#' coefficient at each location. This estimand integrates over posterior
#' uncertainty in both the number of clusters K and the spatial partition.
#'
#' If \eqn{\beta_i^{(s)}} denotes the location-specific coefficient implied by
#' posterior draw \eqn{s}, then this function summarizes
#'
#' \deqn{
#' p(\beta_i \mid y)
#' =
#' \sum_K \sum_{\mathcal P}
#' p(\beta_i \mid K, \mathcal P, y)
#' p(K, \mathcal P \mid y).
#' }
#'
#' @param object A fitted `bscsm_fit` object.
#' @param probs Posterior quantile probabilities.
#' @return A data frame with one row per spatial location.
#' @export
posterior_location_effects <- function(
    object,
    probs = c(0.025, 0.5, 0.975)
) {
  if (!inherits(object, "bscsm_fit")) {
    stop("`object` must inherit from class `bscsm_fit`.", call. = FALSE)
  }

  B <- object$beta_loc
  if (is.null(B) || !is.matrix(B)) {
    stop("The fitted object does not contain posterior `beta_loc` draws.",
         call. = FALSE)
  }

  if (nrow(B) < 1L || ncol(B) < 1L) {
    stop("`beta_loc` contains no posterior draws.", call. = FALSE)
  }

  probs <- validate_summary_probs(probs)

  q <- apply(
    B,
    2L,
    stats::quantile,
    probs = probs,
    na.rm = TRUE,
    names = FALSE
  )

  if (is.vector(q)) {
    q <- matrix(q, nrow = length(probs))
  }

  location_levels <- object$data_info$location_levels %||% seq_len(ncol(B))

  out <- data.frame(
    location = seq_len(ncol(B)),
    location_label = as.character(location_levels),
    mean = colMeans(B, na.rm = TRUE),
    sd = apply(B, 2L, stats::sd, na.rm = TRUE),
    lower = q[1L, ],
    median = q[which.min(abs(probs - 0.5)), ],
    upper = q[length(probs), ],
    probability_positive = colMeans(B > 0, na.rm = TRUE),
    probability_negative = colMeans(B < 0, na.rm = TRUE),
    hazard_ratio_mean = colMeans(exp(B), na.rm = TRUE),
    hazard_ratio_median = exp(q[which.min(abs(probs - 0.5)), ]),
    row.names = NULL
  )

  attr(out, "inference") <- "marginal"
  attr(out, "n_draws") <- nrow(B)
  attr(out, "integrates_over_partition_uncertainty") <- TRUE
  out
}

#' Select a representative posterior partition
#'
#' Selects a representative partition after conditioning on an occupied
#' cluster count K. By default K is the posterior modal occupied number of
#' clusters and the representative partition is selected by Dahl's
#' least-squares criterion.
#'
#' @param object A fitted `bscsm_fit` object.
#' @param K Optional occupied cluster count. Defaults to the posterior mode.
#' @param method `"dahl"` or `"spectral"`.
#' @return A list describing the representative partition.
#' @export
representative_partition <- function(
    object,
    K = NULL,
    method = c("dahl", "spectral")
) {
  if (!inherits(object, "bscsm_fit")) {
    stop("`object` must inherit from class `bscsm_fit`.", call. = FALSE)
  }

  method <- match.arg(method)
  K <- K %||% modal_occupied_K(object)
  K <- as.integer(K)

  occupied_K <- vapply(
    object$k_of_i,
    function(z) length(unique(z)),
    integer(1)
  )

  eligible <- which(occupied_K == K)

  if (!length(eligible)) {
    stop("No posterior draws have occupied K = ", K, ".", call. = FALSE)
  }

  S_K <- similarity_matrix(
    object,
    m = ncol(object$beta_loc),
    subset = eligible
  )

  if (method == "dahl") {
    dahl <- dahl_partition(object, K = K)

    return(list(
      K = K,
      method = "dahl",
      labels = as.integer(dahl$labels),
      representative_draw = as.integer(dahl$draw),
      loss = dahl$loss,
      similarity_matrix = S_K,
      eligible_draws = eligible
    ))
  }

  labels <- spectral_partition(S_K, Khat = K)

  list(
    K = K,
    method = "spectral",
    labels = as.integer(labels),
    representative_draw = NA_integer_,
    loss = NA_real_,
    similarity_matrix = S_K,
    eligible_draws = eligible
  )
}

#' Summarize effects conditional on a representative spatial partition
#'
#' Computes fixed-partition posterior summaries after conditioning on:
#'
#' \enumerate{
#'   \item an occupied number of clusters \eqn{K = \hat K}, and
#'   \item a representative spatial partition, selected using Dahl's
#'         least-squares rule or spectral clustering.
#' }
#'
#' Only posterior draws whose partition is identical to the representative
#' partition up to arbitrary label permutation are retained. Consequently,
#' these summaries do not integrate over partition uncertainty.
#'
#' @param object A fitted `bscsm_fit` object.
#' @param K Optional occupied cluster count. Defaults to posterior modal K.
#' @param method Representative partition method: `"dahl"` or `"spectral"`.
#' @param probs Posterior quantile probabilities.
#' @return A list containing cluster-level effects, location-level mapped
#'   effects, representative partition information, and retained draw indices.
#' @export
posterior_partition_effects <- function(
    object,
    K = NULL,
    method = c("dahl", "spectral"),
    probs = c(0.025, 0.5, 0.975)
) {
  if (!inherits(object, "bscsm_fit")) {
    stop("`object` must inherit from class `bscsm_fit`.", call. = FALSE)
  }

  method <- match.arg(method)
  probs <- validate_summary_probs(probs)

  rep_part <- representative_partition(
    object = object,
    K = K,
    method = method
  )

  labels <- rep_part$labels
  Khat <- rep_part$K

  matching <- draws_matching_partition(
    samples = object,
    labels = labels
  )

  # Enforce occupied-K conditioning explicitly, even though an exact
  # partition match should imply it.
  occupied_K <- vapply(
    object$k_of_i,
    function(z) length(unique(z)),
    integer(1)
  )
  matching <- matching[occupied_K[matching] == Khat]

  if (!length(matching)) {
    stop(
      "No posterior draws exactly match the selected ",
      method,
      " representative partition at occupied K = ",
      Khat,
      ". Consider `method = \"dahl\"` or use marginal inference.",
      call. = FALSE
    )
  }

  B <- object$beta_loc[matching, , drop = FALSE]

  cluster_ids <- sort(unique(labels))
  n_clusters <- length(cluster_ids)

  cluster_draws <- matrix(
    NA_real_,
    nrow = length(matching),
    ncol = n_clusters
  )

  for (j in seq_along(cluster_ids)) {
    members <- which(labels == cluster_ids[j])

    # Under an exact fixed partition, all locations in a cluster should share
    # the same beta in every retained draw. Averaging is label-invariant and
    # robust to harmless floating-point duplication.
    cluster_draws[, j] <- rowMeans(
      B[, members, drop = FALSE],
      na.rm = TRUE
    )
  }

  q_cluster <- apply(
    cluster_draws,
    2L,
    stats::quantile,
    probs = probs,
    na.rm = TRUE,
    names = FALSE
  )

  if (is.vector(q_cluster)) {
    q_cluster <- matrix(q_cluster, nrow = length(probs))
  }

  med_row <- which.min(abs(probs - 0.5))

  cluster_summary <- data.frame(
    cluster = seq_len(n_clusters),
    representative_label = cluster_ids,
    n_locations = vapply(
      cluster_ids,
      function(k) sum(labels == k),
      integer(1)
    ),
    mean = colMeans(cluster_draws, na.rm = TRUE),
    sd = apply(cluster_draws, 2L, stats::sd, na.rm = TRUE),
    lower = q_cluster[1L, ],
    median = q_cluster[med_row, ],
    upper = q_cluster[length(probs), ],
    probability_positive = colMeans(cluster_draws > 0, na.rm = TRUE),
    probability_negative = colMeans(cluster_draws < 0, na.rm = TRUE),
    hazard_ratio_mean = colMeans(exp(cluster_draws), na.rm = TRUE),
    hazard_ratio_median = exp(q_cluster[med_row, ]),
    row.names = NULL
  )

  # Map the fixed-partition cluster summaries back to locations.
  cluster_index <- match(labels, cluster_ids)
  location_levels <- object$data_info$location_levels %||% seq_along(labels)

  location_summary <- data.frame(
    location = seq_along(labels),
    location_label = as.character(location_levels),
    cluster = cluster_index,
    representative_label = labels,
    mean = cluster_summary$mean[cluster_index],
    sd = cluster_summary$sd[cluster_index],
    lower = cluster_summary$lower[cluster_index],
    median = cluster_summary$median[cluster_index],
    upper = cluster_summary$upper[cluster_index],
    probability_positive =
      cluster_summary$probability_positive[cluster_index],
    probability_negative =
      cluster_summary$probability_negative[cluster_index],
    hazard_ratio_mean =
      cluster_summary$hazard_ratio_mean[cluster_index],
    hazard_ratio_median =
      cluster_summary$hazard_ratio_median[cluster_index],
    row.names = NULL
  )

  # Posterior support for exactly this representative partition.
  partition_probability_unconditional <-
    length(matching) / length(object$k_of_i)

  partition_probability_given_K <-
    length(matching) / length(rep_part$eligible_draws)

  out <- list(
    inference = "representative",
    conditioned_on_K = Khat,
    representative_method = method,
    representative_labels = labels,
    representative_draw = rep_part$representative_draw,
    retained_draws = matching,
    n_retained_draws = length(matching),
    n_total_draws = length(object$k_of_i),
    n_draws_at_K = length(rep_part$eligible_draws),
    partition_probability_unconditional =
      partition_probability_unconditional,
    partition_probability_given_K =
      partition_probability_given_K,
    cluster_effects = cluster_summary,
    location_effects = location_summary,
    similarity_matrix = rep_part$similarity_matrix
  )

  class(out) <- c("bscsm_partition_effects", "list")
  out
}

#' Summarize a fitted BSCSM model
#'
#' The `partition` argument determines the inferential target:
#'
#' \describe{
#'   \item{`"marginal"`}{
#'     Integrates over posterior uncertainty in K and the spatial partition.
#'     This is the default and is appropriate for unconditional
#'     location-specific inference.
#'   }
#'   \item{`"representative"`}{
#'     Conditions on an occupied K and a representative Dahl or spectral
#'     partition. This is fixed-partition inference.
#'   }
#' }
#'
#' @param object A fitted `bscsm_fit`.
#' @param partition `"marginal"` or `"representative"`.
#' @param K Optional occupied K used for representative-partition inference.
#' @param representative_method `"dahl"` or `"spectral"`.
#' @param probs Posterior quantile probabilities.
#' @param ... Reserved for future methods.
#' @return An object of class `summary.bscsm_fit`.
#' @export

summary.bscsm_fit <- function(
    object,
    partition = c(
      "marginal",
      "representative"
    ),
    K = NULL,
    representative_method = c(
      "dahl",
      "spectral"
    ),
    probs = c(
      0.025,
      0.5,
      0.975
    ),
    ...
) {

  # ------------------------------------------------------------
  # 1. Validate arguments
  # ------------------------------------------------------------

  if (!inherits(object, "bscsm_fit")) {
    stop(
      "`object` must inherit from class \"bscsm_fit\".",
      call. = FALSE
    )
  }

  partition <- match.arg(
    partition
  )

  representative_method <- match.arg(
    representative_method
  )

  probs <- validate_summary_probs(
    probs
  )

  # ------------------------------------------------------------
  # 2. Posterior distribution of occupied K
  # ------------------------------------------------------------

  if (
    is.null(object$k_of_i) ||
    !is.list(object$k_of_i) ||
    length(object$k_of_i) == 0L
  ) {
    stop(
      "`object$k_of_i` must contain posterior cluster assignments.",
      call. = FALSE
    )
  }

  occupied_K <- vapply(
    object$k_of_i,
    function(z) {

      z <- as.integer(z)

      length(
        unique(z)
      )
    },
    integer(1L)
  )

  K_posterior <- prop.table(
    table(
      occupied_K
    )
  )

  K_mode <- modal_occupied_K(
    object
  )

  # ------------------------------------------------------------
  # 3. Posterior effect summaries
  # ------------------------------------------------------------

  if (partition == "marginal") {

    effects <- posterior_location_effects(
      object = object,
      probs = probs
    )

    conditioning <- list(
      integrates_over_K = TRUE,
      integrates_over_partition = TRUE,
      conditioned_on_K = NULL,
      representative_method = NULL,
      n_retained_draws =
        length(object$k_of_i)
    )

  } else {

    effects <- posterior_partition_effects(
      object = object,
      K = K,
      method = representative_method,
      probs = probs
    )

    conditioning <- list(
      integrates_over_K = FALSE,
      integrates_over_partition = FALSE,
      conditioned_on_K =
        effects$conditioned_on_K,
      representative_method =
        effects$representative_method,
      n_retained_draws =
        effects$n_retained_draws,
      partition_probability_unconditional =
        effects$partition_probability_unconditional,
      partition_probability_given_K =
        effects$partition_probability_given_K
    )
  }

  # ------------------------------------------------------------
  # 4. Extract or construct location-specific beta summaries
  #
  # The summary object must expose a top-level `beta_location`
  # component with one row per spatial location.
  # ------------------------------------------------------------

  beta_location <- NULL

  # Preferred source: effects object returned by the posterior
  # summarization helper.
  if (
    !is.null(effects$beta_location)
  ) {

    beta_location <- effects$beta_location
  }

  # ------------------------------------------------------------
  # 4a. Fall back to other common effects names
  # ------------------------------------------------------------

  if (
    is.null(beta_location) &&
    !is.null(effects$location)
  ) {

    beta_location <- effects$location
  }

  if (
    is.null(beta_location) &&
    !is.null(effects$location_effects)
  ) {

    beta_location <- effects$location_effects
  }

  # ------------------------------------------------------------
  # 4b. Fall back to stored location-specific posterior draws
  # ------------------------------------------------------------

  beta_loc_draws <- NULL

  if (
    is.null(beta_location) &&
    !is.null(object$beta_loc)
  ) {

    beta_loc_draws <- object$beta_loc
  }

  if (
    is.null(beta_location) &&
    is.null(beta_loc_draws) &&
    !is.null(object$samples) &&
    !is.null(object$samples$beta_loc)
  ) {

    beta_loc_draws <- object$samples$beta_loc
  }

  if (
    is.null(beta_location) &&
    is.null(beta_loc_draws) &&
    !is.null(object$beta_location)
  ) {

    beta_loc_draws <- object$beta_location
  }

  # ------------------------------------------------------------
  # 4c. Construct summaries from posterior draws if necessary
  # ------------------------------------------------------------

  if (
    is.null(beta_location) &&
    !is.null(beta_loc_draws)
  ) {

    beta_loc_draws <- as.matrix(
      beta_loc_draws
    )

    m_expected <- object$data_info$m

    # Accept either draws x locations or locations x draws.
    if (
      ncol(beta_loc_draws) == m_expected
    ) {

      beta_draw_matrix <- beta_loc_draws

    } else if (
      nrow(beta_loc_draws) == m_expected
    ) {

      beta_draw_matrix <- t(
        beta_loc_draws
      )

    } else {

      stop(
        paste0(
          "Location-specific beta draws do not match ",
          "`object$data_info$m`."
        ),
        call. = FALSE
      )
    }

    beta_location <- data.frame(
      location = seq_len(
        m_expected
      ),

      mean = apply(
        beta_draw_matrix,
        2L,
        mean,
        na.rm = TRUE
      ),

      sd = apply(
        beta_draw_matrix,
        2L,
        stats::sd,
        na.rm = TRUE
      ),

      q_lower = apply(
        beta_draw_matrix,
        2L,
        stats::quantile,
        probs = probs[1L],
        na.rm = TRUE,
        names = FALSE
      ),

      median = apply(
        beta_draw_matrix,
        2L,
        stats::quantile,
        probs = probs[2L],
        na.rm = TRUE,
        names = FALSE
      ),

      q_upper = apply(
        beta_draw_matrix,
        2L,
        stats::quantile,
        probs = probs[3L],
        na.rm = TRUE,
        names = FALSE
      ),

      row.names = NULL
    )
  }

  # ------------------------------------------------------------
  # 4d. Final validation of beta_location
  # ------------------------------------------------------------

  if (!is.null(beta_location)) {

    beta_location <- as.data.frame(
      beta_location
    )

    m_expected <- object$data_info$m

    if (
      nrow(beta_location) !=
      m_expected
    ) {
      stop(
        paste0(
          "`beta_location` must contain exactly ",
          m_expected,
          " rows, one per spatial location."
        ),
        call. = FALSE
      )
    }

    rownames(beta_location) <- NULL
  }

  # ------------------------------------------------------------
  # 5. Diagnostics
  # ------------------------------------------------------------

  diagnostics <- if (
    !is.null(object$multichain_diagnostics) &&
    is.data.frame(object$multichain_diagnostics) &&
    nrow(object$multichain_diagnostics) > 0L
  ) {

    object$multichain_diagnostics

  } else {

    bscsm_diagnostics(
      object
    )
  }

  # ------------------------------------------------------------
  # 6. Acceptance summaries
  # ------------------------------------------------------------

  acceptance <- if (
    !is.null(object$acceptance_by_chain)
  ) {

    object$acceptance_by_chain

  } else {

    bscsm_acceptance(
      object
    )
  }

  swap_acceptance <- if (
    !is.null(object$swap_by_chain)
  ) {

    object$swap_by_chain

  } else {

    bscsm_swap_diagnostics(
      object
    )
  }

  # ------------------------------------------------------------
  # 7. Construct summary object
  # ------------------------------------------------------------

  out <- list(
    call = object$call,

    inference = partition,

    conditioning = conditioning,

    data_info = object$data_info,

    mcmc = object$mcmc,

    K_posterior = K_posterior,

    K_mode = K_mode,

    effects = effects,

    # Top-level location-specific coefficient summary.
    beta_location = beta_location,

    diagnostics = diagnostics,

    acceptance = acceptance,

    swap_acceptance =
      swap_acceptance,

    runtime_seconds =
      object$runtime_seconds
  )

  # ------------------------------------------------------------
  # 8. Class
  # ------------------------------------------------------------

  class(out) <- c(
    "summary.bscsm_fit",
    "list"
  )

  out
}


#' Print a BSCSM Summary
#'
#' @param x An object of class `"summary.bscsm_fit"`.
#' @param ... Additional arguments. Currently unused.
#'
#' @return `x`, invisibly.
#'
#' @method print summary.bscsm_fit
#' @export
print.summary.bscsm_fit <- function(x, ...) {
  cat("BSCSM posterior summary\n")
  cat("=======================\n")

  if (identical(x$inference, "marginal")) {
    cat("Inference: marginal over K and partition uncertainty\n")
  } else {
    cat("Inference: conditional on representative partition\n")
    cat("Conditioned occupied K:", x$conditioning$conditioned_on_K, "\n")
    cat(
      "Representative partition:",
      x$conditioning$representative_method,
      "\n"
    )
    cat(
      "Retained matching draws:",
      x$conditioning$n_retained_draws,
      "\n"
    )
    cat(
      "Pr(representative partition | K):",
      format(
        x$conditioning$partition_probability_given_K,
        digits = 4
      ),
      "\n"
    )
  }

  cat("Posterior modal occupied K:", x$K_mode, "\n\n")

  cat("Posterior distribution of occupied K:\n")
  print(x$K_posterior)

  if (identical(x$inference, "marginal")) {
    cat("\nMarginal location-specific effects:\n")
    print(x$effects, row.names = FALSE)
  } else {
    cat("\nFixed-partition cluster-specific effects:\n")
    print(x$effects$cluster_effects, row.names = FALSE)

    cat("\nFixed-partition location mapping:\n")
    print(x$effects$location_effects, row.names = FALSE)
  }

  if (!is.null(x$diagnostics) && nrow(x$diagnostics) > 0L) {
    cat("\nMCMC diagnostics:\n")
    print(x$diagnostics, row.names = FALSE)
  }

  invisible(x)
}

#' Validate summary quantile probabilities
#' @keywords internal
validate_summary_probs <- function(probs) {
  probs <- as.numeric(probs)

  if (
    length(probs) < 3L ||
    any(!is.finite(probs)) ||
    any(probs <= 0 | probs >= 1) ||
    is.unsorted(probs)
  ) {
    stop(
      "`probs` must be an increasing numeric vector inside (0, 1).",
      call. = FALSE
    )
  }

  if (!any(abs(probs - 0.5) < sqrt(.Machine$double.eps))) {
    stop("`probs` must include 0.5 for the posterior median.",
         call. = FALSE)
  }

  probs
}
