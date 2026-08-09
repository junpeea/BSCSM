#' Posterior similarity matrix
#'
#' @param samples BSCSM posterior draws containing `k_of_i`.
#' @param m Number of spatial units.
#' @param subset Optional draw indices.
#' @return m x m posterior co-clustering probability matrix.
#' @export
similarity_matrix <- function(samples, m = ncol(samples$beta_loc), subset = NULL) {
  ids <- subset %||% seq_along(samples$k_of_i)
  if (!length(ids)) stop("No posterior draws selected.", call. = FALSE)

  S <- matrix(0, m, m)
  for (s in ids) {
    z <- as.integer(samples$k_of_i[[s]])
    if (length(z) != m) stop("A stored partition has the wrong length.", call. = FALSE)
    S <- S + outer(z, z, "==")
  }
  S / length(ids)
}

#' Posterior modal occupied number of clusters
#'
#' @param samples BSCSM posterior draws.
#' @return Integer modal number of occupied clusters.
#' @export
modal_occupied_K <- function(samples) {
  kocc <- vapply(samples$k_of_i, function(z) length(unique(z)), integer(1))
  as.integer(names(sort(table(kocc), decreasing = TRUE))[1L])
}

#' Spectral partition from a similarity matrix
#'
#' @param S Posterior similarity matrix.
#' @param Khat Desired number of clusters.
#' @return Integer cluster labels.
#' @export
spectral_partition <- function(S, Khat) {
  Khat <- as.integer(Khat)
  if (Khat == 1L) return(rep(1L, nrow(S)))

  eig <- eigen(S, symmetric = TRUE)
  X <- eig$vectors[, seq_len(Khat), drop = FALSE]
  X <- X / pmax(sqrt(rowSums(X^2)), 1e-12)

  km <- stats::kmeans(X, centers = Khat, nstart = 50)
  as.integer(km$cluster)
}

#' Dahl least-squares representative partition
#'
#' @param samples BSCSM posterior draws.
#' @param K Optional conditioning value for occupied K.
#' @return List with selected draw, labels and loss.
#' @export
dahl_partition <- function(samples, K = NULL) {
  ids <- seq_along(samples$k_of_i)
  if (!is.null(K)) {
    occ <- vapply(samples$k_of_i, function(z) length(unique(z)), integer(1))
    ids <- ids[occ == as.integer(K)]
  }
  if (!length(ids)) stop("No draws satisfy the requested K.", call. = FALSE)

  m <- length(samples$k_of_i[[ids[1L]]])
  S <- similarity_matrix(samples, m = m, subset = ids)

  loss <- vapply(ids, function(s) {
    z <- samples$k_of_i[[s]]
    A <- outer(z, z, "==") * 1
    sum((A - S)^2)
  }, numeric(1))

  best <- ids[which.min(loss)]
  list(draw = best, labels = as.integer(samples$k_of_i[[best]]), loss = min(loss), S = S)
}

#' Compare two partitions up to arbitrary label permutation
#' @keywords internal
same_partition <- function(a, b) {
  a <- as.integer(a); b <- as.integer(b)
  if (length(a) != length(b)) return(FALSE)
  all(outer(a, a, "==") == outer(b, b, "=="))
}

#' Retain posterior draws matching a representative partition
#'
#' @param samples BSCSM posterior draws.
#' @param labels Reference partition labels.
#' @return Integer draw indices.
#' @export
draws_matching_partition <- function(samples, labels) {
  which(vapply(samples$k_of_i, same_partition, logical(1), b = labels))
}
