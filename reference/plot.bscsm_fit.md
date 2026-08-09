# Plot a fitted BSCSM object

Produces diagnostic and posterior-summary plots while preserving the
distinction between marginal and representative-partition inference.

## Usage

``` r
# S3 method for class 'bscsm_fit'
plot(
  x,
  type = c("K", "effects", "trace", "acf", "swap"),
  partition = c("marginal", "representative"),
  K = NULL,
  representative_method = c("dahl", "spectral"),
  parameter = "loglik",
  probs = c(0.025, 0.5, 0.975),
  hazard_ratio = FALSE,
  ...
)
```

## Arguments

- x:

  A fitted `bscsm_fit`.

- type:

  Plot type: `"K"`, `"effects"`, `"trace"`, `"acf"`, or `"swap"`.

- partition:

  For `type = "effects"`, either `"marginal"` or `"representative"`.

- K:

  Optional occupied cluster count for representative inference.

- representative_method:

  `"dahl"` or `"spectral"`.

- parameter:

  Parameter used by trace/ACF plots. Supported scalar parameters include
  `"K"`, `"loglik"`, `"lambda"`, `"gamma"`, `"tau2"`, and `"tau_beta"`.
  Use `"alpha1"`, `"alpha2"`, etc. for alpha coefficients.

- probs:

  Posterior interval probabilities.

- hazard_ratio:

  If TRUE, effect plots are shown on the hazard-ratio scale; otherwise
  on the log-hazard coefficient scale.

- ...:

  Additional graphical arguments passed to base graphics.

## Value

Invisibly returns the plotted data.
