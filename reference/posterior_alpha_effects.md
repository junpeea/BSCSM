# Summarize global regression coefficients

These coefficients are common across spatial locations and are not
cluster-specific. Their posterior summaries use all stored target-chain
draws and therefore do not require conditioning on a representative
spatial partition.

## Usage

``` r
posterior_alpha_effects(object, probs = c(0.025, 0.5, 0.975))
```

## Arguments

- object:

  A fitted `bscsm_fit`.

- probs:

  Posterior quantile probabilities.

## Value

Data frame with posterior summaries for alpha coefficients.
