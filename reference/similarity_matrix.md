# Posterior similarity matrix

Posterior similarity matrix

## Usage

``` r
similarity_matrix(samples, m = ncol(samples$beta_loc), subset = NULL)
```

## Arguments

- samples:

  BSCSM posterior draws containing `k_of_i`.

- m:

  Number of spatial units.

- subset:

  Optional draw indices.

## Value

m x m posterior co-clustering probability matrix.
