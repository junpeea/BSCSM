# Summarize effects conditional on a representative spatial partition

Computes fixed-partition posterior summaries after conditioning on:

## Usage

``` r
posterior_partition_effects(
  object,
  K = NULL,
  method = c("dahl", "spectral"),
  probs = c(0.025, 0.5, 0.975)
)
```

## Arguments

- object:

  A fitted `bscsm_fit` object.

- K:

  Optional occupied cluster count. Defaults to posterior modal K.

- method:

  Representative partition method: `"dahl"` or `"spectral"`.

- probs:

  Posterior quantile probabilities.

## Value

A list containing cluster-level effects, location-level mapped effects,
representative partition information, and retained draw indices.

## Details

1.  an occupied number of clusters \\K = \hat K\\, and

2.  a representative spatial partition, selected using Dahl's
    least-squares rule or spectral clustering.

Only posterior draws whose partition is identical to the representative
partition up to arbitrary label permutation are retained. Consequently,
these summaries do not integrate over partition uncertainty.
