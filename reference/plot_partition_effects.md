# Plot fixed-partition cluster effects

Convenience plot that shows one posterior interval per cluster rather
than repeating the same interval at every location in that cluster.

## Usage

``` r
plot_partition_effects(
  object,
  K = NULL,
  representative_method = c("dahl", "spectral"),
  probs = c(0.025, 0.5, 0.975),
  hazard_ratio = FALSE,
  ...
)
```

## Arguments

- object:

  A fitted `bscsm_fit`.

- K:

  Optional occupied K.

- representative_method:

  `"dahl"` or `"spectral"`.

- probs:

  Posterior interval probabilities.

- hazard_ratio:

  Plot on hazard-ratio scale if TRUE.

- ...:

  Additional base-graphics arguments.

## Value

Invisibly returns cluster-level summary data.
