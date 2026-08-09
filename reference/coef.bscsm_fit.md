# Extract BSCSM posterior coefficient summaries

Provides a coefficient-oriented interface while preserving the
distinction between marginal inference and fixed
representative-partition inference.

## Usage

``` r
# S3 method for class 'bscsm_fit'
coef(
  object,
  partition = c("marginal", "representative"),
  component = NULL,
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

- component:

  Which coefficients to return. For marginal inference, choices are
  `"location"`, `"alpha"`, or `"all"`. For representative inference,
  choices are `"cluster"`, `"location"`, `"alpha"`, or `"all"`.

- K:

  Optional occupied cluster count for representative inference.

- representative_method:

  `"dahl"` or `"spectral"`.

- probs:

  Posterior quantile probabilities.

- ...:

  Reserved for future methods.

## Value

A data frame, or a named list of coefficient tables when
`component = "all"`.
