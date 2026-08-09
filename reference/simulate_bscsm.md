# Simulate Data from the BSCSM

Simulates spatial survival data under the Bayesian Spatially Clustered
Survival Model.

## Usage

``` r
simulate_bscsm(
  scenario = NULL,
  seed = NULL,
  config = NULL,
  n_per_area = NULL,
  adjacency = NULL,
  centers = NULL,
  beta = NULL,
  alpha = c(0.5, -0.5),
  lambda = 0.5,
  gamma = 1.5,
  tau2 = 0.1,
  censor_rate = 0.1,
  coords = NULL,
  standardize_x = FALSE,
  standardize_z = FALSE,
  two_sd_scale = FALSE,
  enforce_contiguity = TRUE
)
```

## Arguments

- scenario:

  Optional simulation scenario.

- seed:

  Random-number seed.

- config:

  Optional configuration list.

- n_per_area:

  Number of subjects per spatial area.

- adjacency:

  Spatial adjacency matrix.

- centers:

  Cluster centers.

- beta:

  Cluster-specific regression coefficients.

- alpha:

  Fixed-effect coefficients.

- lambda:

  Weibull scale parameter.

- gamma:

  Weibull shape parameter.

- tau2:

  ICAR frailty variance.

- censor_rate:

  Target censoring rate.

- coords:

  Spatial coordinates.

- standardize_x:

  Logical; standardize the clustered covariate.

- standardize_z:

  Logical; standardize adjustment covariates.

- two_sd_scale:

  Logical; use two-SD scaling.

- enforce_contiguity:

  Logical; enforce contiguous clusters.

## Value

An object containing simulated survival data and simulation truth.
