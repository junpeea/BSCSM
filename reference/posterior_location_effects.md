# Summarize posterior location-specific effects

Computes the marginal posterior distribution of the spatially varying
coefficient at each location. This estimand integrates over posterior
uncertainty in both the number of clusters K and the spatial partition.

## Usage

``` r
posterior_location_effects(object, probs = c(0.025, 0.5, 0.975))
```

## Arguments

- object:

  A fitted `bscsm_fit` object.

- probs:

  Posterior quantile probabilities.

## Value

A data frame with one row per spatial location.

## Details

If \\\beta_i^{(s)}\\ denotes the location-specific coefficient implied
by posterior draw \\s\\, then this function summarizes

\$\$ p(\beta_i \mid y) = \sum_K \sum\_{\mathcal P} p(\beta_i \mid K,
\mathcal P, y) p(K, \mathcal P \mid y). \$\$
