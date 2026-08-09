# Prepare subject-level survival data for BSCSM

Prepare subject-level survival data for BSCSM

## Usage

``` r
prepare_bscsm_data(
  time,
  event,
  x,
  Z = NULL,
  location,
  W,
  coords = NULL,
  D_all = NULL,
  enforce_contiguity = TRUE
)
```

## Arguments

- time:

  Positive observed survival times.

- event:

  Event indicator (0/1).

- x:

  Covariate whose coefficient may vary across latent spatial clusters.

- Z:

  Matrix/data frame of globally shared regression covariates.

- location:

  Integer or factor spatial-unit identifier.

- W:

  Spatial adjacency matrix.

- coords:

  Optional spatial coordinates. Required if `D_all` is not supplied.

- D_all:

  Optional precomputed pairwise distance matrix.

- enforce_contiguity:

  Require contiguous latent clusters.

## Value

Internal `bscsm_data` object.
