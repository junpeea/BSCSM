# ============================================================
# Generate packaged example data for BSCSM
#
# This script is used only by package developers to create:
#
#   data/bscsm_example.rda
#
# The resulting object is a small simulated spatial survival
# dataset intended for examples, tutorials, and vignettes.
# ============================================================

# ------------------------------------------------------------
# 1. Construct a small 3 x 3 spatial lattice
# ------------------------------------------------------------

coords <- make_grid_coords(
  nx = 3L,
  ny = 3L
)

W <- rook_adjacency(
  coords
)


# ------------------------------------------------------------
# 2. Simulate a small two-cluster BSCSM dataset
# ------------------------------------------------------------

sim <- simulate_bscsm(
  n_per_area = 12L,
  adjacency = W,
  coords = coords,

  # Two spatial clusters
  centers = c(1L, 9L),
  beta = c(-0.75, 0.75),

  # Global regression effects
  alpha = c(0.5, -0.5),

  # Weibull baseline hazard
  lambda = 0.5,
  gamma = 1.5,

  # ICAR frailty variance
  tau2 = 0.10,

  # Exponential censoring
  censor_rate = 0.10,

  # Fixed seed ensures that the packaged dataset is reproducible
  seed = 765L,

  standardize_x = FALSE,
  standardize_z = FALSE,
  enforce_contiguity = TRUE,

  # Latent event/censoring times are unnecessary for the
  # public example dataset.
  keep_latent = FALSE
)


# ------------------------------------------------------------
# 3. Construct the public packaged-data object
# ------------------------------------------------------------

bscsm_example <- list(
  data = sim$data,
  adjacency = sim$adjacency,
  coordinates = coords,
  truth = sim$truth
)


# ------------------------------------------------------------
# 4. Basic integrity checks before saving
# ------------------------------------------------------------

stopifnot(
  is.data.frame(bscsm_example$data),
  nrow(bscsm_example$data) == 9L * 12L,
  nrow(bscsm_example$adjacency) == 9L,
  ncol(bscsm_example$adjacency) == 9L,
  nrow(bscsm_example$coordinates) == 9L,
  bscsm_example$truth$K == 2L,
  length(bscsm_example$truth$cluster) == 9L,
  length(bscsm_example$truth$beta_location) == 9L
)


# ------------------------------------------------------------
# 5. Save to data/bscsm_example.rda
# ------------------------------------------------------------

usethis::use_data(
  bscsm_example,
  overwrite = TRUE,
  compress = "xz"
)


# ------------------------------------------------------------
# 6. Clean temporary objects from the development workspace
# ------------------------------------------------------------

rm(
  coords,
  W,
  sim
)
