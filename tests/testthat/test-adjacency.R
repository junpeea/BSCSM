test_that("rook_adjacency constructs the expected 3 x 3 lattice", {
  coords <- make_grid_coords(3, 3)
  W <- rook_adjacency(coords)

  expect_s4_class(W, "dgCMatrix")
  expect_equal(dim(W), c(9L, 9L))
  expect_equal(as.matrix(W), t(as.matrix(W)))
  expect_equal(diag(as.matrix(W)), rep(0, 9))

  deg <- as.numeric(Matrix::rowSums(W))
  expect_equal(sort(deg), sort(c(2, 3, 2, 3, 4, 3, 2, 3, 2)))
})

test_that("icar_precision equals D minus W", {
  coords <- make_grid_coords(3, 3)
  W <- rook_adjacency(coords)
  C <- icar_precision(W)

  expected <- diag(as.numeric(Matrix::rowSums(W))) - as.matrix(W)
  expect_equal(as.matrix(C), expected)
  expect_equal(as.numeric(Matrix::rowSums(C)), rep(0, 9), tolerance = 1e-12)
})

test_that("distance-based center assignment is deterministic", {
  coords <- make_grid_coords(3, 3)
  D <- precompute_distances(coords)

  z <- assign_to_centers(D, c(1L, 9L))
  expect_length(z, 9L)
  expect_true(all(z %in% c(1L, 2L)))
  expect_equal(z[1], 1L)
  expect_equal(z[9], 2L)

  G <- assign_clusters(9L, D, c(1L, 9L))
  expect_length(G, 2L)
  expect_equal(sort(unlist(G, use.names = FALSE)), 1:9)
})

test_that("cluster connectivity detects disconnected membership", {
  coords <- make_grid_coords(3, 3)
  W <- rook_adjacency(coords)

  expect_true(is_connected_cluster(W, c(1L, 2L, 5L)))
  expect_false(is_connected_cluster(W, c(1L, 9L)))
  expect_true(is_connected_cluster(W, 4L))
})
