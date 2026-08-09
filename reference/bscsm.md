# Fit BSCSM from subject-level vectors

Convenience interface that first calls
[`prepare_bscsm_data()`](https://junpeea.github.io/BSCSM/reference/prepare_bscsm_data.md)
and then
[`fit_bscsm()`](https://junpeea.github.io/BSCSM/reference/fit_bscsm.md).

## Usage

``` r
bscsm(
  time,
  event,
  x,
  Z = NULL,
  location,
  W,
  coords = NULL,
  D_all = NULL,
  enforce_contiguity = TRUE,
  ...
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

- ...:

  Additional arguments passed to
  [`fit_bscsm()`](https://junpeea.github.io/BSCSM/reference/fit_bscsm.md).

## Value

A `bscsm_fit`.
