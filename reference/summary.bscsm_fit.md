# Summarize a BSCSM fit

The `partition` argument determines the inferential target:

## Usage

``` r
# S3 method for class 'bscsm_fit'
summary(
  object,
  partition = c("marginal", "representative"),
  K = NULL,
  representative_method = c("dahl", "spectral"),
  probs = c(0.025, 0.5, 0.975),
  ...
)

# S3 method for class 'bscsm_fit'
summary(
  object,
  partition = c("marginal", "representative"),
  K = NULL,
  representative_method = c("dahl", "spectral"),
  probs = c(0.025, 0.5, 0.975),
  ...
)
```

## Arguments

- object:

  A fitted `bscsm_fit`.

- partition:

  `"marginal"` or `"representative"`.

- K:

  Optional occupied K used for representative-partition inference.

- representative_method:

  `"dahl"` or `"spectral"`.

- probs:

  Posterior quantile probabilities.

- ...:

  Reserved for future methods.

## Value

An object of class `summary.bscsm_fit`.

## Details

- `"marginal"`:

  Integrates over posterior uncertainty in K and the spatial partition.
  This is the default and is appropriate for unconditional
  location-specific inference.

- `"representative"`:

  Conditions on an occupied K and a representative Dahl or spectral
  partition. This is fixed-partition inference.
