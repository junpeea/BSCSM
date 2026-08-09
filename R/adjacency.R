#' Construct rook adjacency for rectangular coordinates
#'
#' @param coords Data frame or matrix with columns `x` and `y`.
#' @return Sparse symmetric adjacency matrix.
#' @export
rook_adjacency <- function(coords) {

  coords <- as.data.frame(coords)

  if (!all(c("x", "y") %in% names(coords))) {
    stop(
      "`coords` must contain columns `x` and `y`.",
      call. = FALSE
    )
  }

  m <- nrow(coords)

  W <- Matrix::Matrix(
    0,
    m,
    m,
    sparse = TRUE
  )

  for (i in seq_len(m)) {

    nbr <- which(
      abs(coords$x - coords$x[i]) +
        abs(coords$y - coords$y[i]) == 1
    )

    if (length(nbr)) {
      W[i, nbr] <- 1
    }
  }

  W <- Matrix::forceSymmetric(
    W,
    uplo = "U"
  )

  diag(W) <- 0

  W <- methods::as(
    W,
    "generalMatrix"
  )

  W <- methods::as(
    W,
    "CsparseMatrix"
  )

  W
}

#' ICAR precision matrix
#'
#' @param W Adjacency matrix.
#' @return Sparse intrinsic CAR precision matrix D-W.
#' @export
icar_precision <- function(W) {
  W <- methods::as(Matrix::Matrix(W, sparse = TRUE), "dgCMatrix")
  if (nrow(W) != ncol(W)) stop("`W` must be square.", call. = FALSE)
  D <- Matrix::Diagonal(nrow(W), x = Matrix::rowSums(W))
  methods::as(D - W, "dgCMatrix")
}

#' Precompute pairwise Euclidean distances
#'
#' @param coords Coordinate data frame or matrix.
#' @return Dense distance matrix.
#' @export
precompute_distances <- function(coords) {
  M <- as.matrix(coords)
  D <- as.matrix(stats::dist(M))
  storage.mode(D) <- "double"
  D
}

#' Assign areas to nearest centers
#' @keywords internal
assign_to_centers <- function(D_all, centers) {
  centers <- as.integer(centers)
  if (!length(centers)) stop("At least one center is required.", call. = FALSE)
  if (anyDuplicated(centers)) stop("Centers must be unique.", call. = FALSE)
  if (any(centers < 1L | centers > nrow(D_all))) stop("Invalid center index.", call. = FALSE)

  Dcp <- D_all[centers, , drop = FALSE]
  max.col(-t(Dcp), ties.method = "first")
}

#' Convert center assignment to cluster membership lists
#' @keywords internal
assign_clusters <- function(m, D_all, centers) {
  k_of_i <- assign_to_centers(D_all, centers)
  split(seq_len(m), factor(k_of_i, levels = seq_along(centers)))
}

#' Refresh a state's spatial partition
#' @keywords internal
refresh_partition <- function(data, state) {
  state$k_of_i <- assign_to_centers(data$D_all, state$centers)
  state$G <- split(seq_len(data$m), factor(state$k_of_i, levels = seq_len(state$K)))
  state
}

#' Check whether one cluster is spatially connected
#' @keywords internal
is_connected_cluster <- function(W, members) {
  members <- as.integer(members)
  if (length(members) <= 1L) return(TRUE)

  Wsub <- as.matrix(W[members, members, drop = FALSE])
  g <- igraph::graph_from_adjacency_matrix(Wsub, mode = "undirected", diag = FALSE)
  igraph::is_connected(g)
}

#' Check all clusters for contiguity
#' @keywords internal
all_clusters_connected <- function(data, state) {
  if (!isTRUE(data$enforce_contiguity %||% TRUE)) return(TRUE)
  all(vapply(state$G, function(g) is_connected_cluster(data$W, g), logical(1)))
}
