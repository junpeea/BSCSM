validate_bscsm_inputs <- function(
    formula,
    data,
    area,
    adjacency,
    varying,
    n_chains,
    n_iter,
    burn,
    thin) {

  if (!inherits(formula, "formula")) {
    stop("`formula` must be an R formula.", call. = FALSE)
  }

  if (!is.data.frame(data)) {
    stop("`data` must be a data frame.", call. = FALSE)
  }

  if (!is.character(area) || length(area) != 1L) {
    stop("`area` must be a single character string.", call. = FALSE)
  }

  if (!area %in% names(data)) {
    stop("The area variable was not found in `data`.", call. = FALSE)
  }

  if (!is.character(varying) || length(varying) != 1L) {
    stop("`varying` must be a single character string.", call. = FALSE)
  }

  if (!varying %in% names(data)) {
    stop("The varying-coefficient variable was not found in `data`.",
         call. = FALSE)
  }

  adjacency <- as.matrix(adjacency)

  if (nrow(adjacency) != ncol(adjacency)) {
    stop("`adjacency` must be a square matrix.", call. = FALSE)
  }

  if (!isTRUE(all.equal(adjacency, t(adjacency)))) {
    stop("`adjacency` must be symmetric.", call. = FALSE)
  }

  if (any(diag(adjacency) != 0)) {
    stop("The diagonal of `adjacency` must contain zeros.", call. = FALSE)
  }

  if (n_chains < 1L) {
    stop("`n_chains` must be at least 1.", call. = FALSE)
  }

  if (burn >= n_iter) {
    stop("`burn` must be smaller than `n_iter`.", call. = FALSE)
  }

  if (thin < 1L) {
    stop("`thin` must be at least 1.", call. = FALSE)
  }

  invisible(TRUE)
}
