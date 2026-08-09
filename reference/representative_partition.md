# Select a representative posterior partition

Selects a representative partition after conditioning on an occupied
cluster count K. By default K is the posterior modal occupied number of
clusters and the representative partition is selected by Dahl's
least-squares criterion.

## Usage

``` r
representative_partition(object, K = NULL, method = c("dahl", "spectral"))
```

## Arguments

- object:

  A fitted `bscsm_fit` object.

- K:

  Optional occupied cluster count. Defaults to the posterior mode.

- method:

  `"dahl"` or `"spectral"`.

## Value

A list describing the representative partition.
