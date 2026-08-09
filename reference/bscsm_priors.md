# BSCSM Prior Specification

Constructs prior hyperparameters for fitting a Bayesian Spatially
Clustered Survival Model.

## Usage

``` r
bscsm_priors(
  D_alpha = 100,
  a_lambda = 1,
  b_lambda = 1,
  a_gamma = 1,
  b_gamma = 1,
  a_tau = 1,
  b_tau = 1,
  nu_beta = 2,
  nu_tau_beta = 3,
  scale_tau_beta = 5,
  lambda_K = 1,
  K_max = 5L
)
```

## Arguments

- D_alpha:

  Prior covariance or scale matrix for the global regression
  coefficients.

- a_lambda:

  Shape hyperparameter for the Weibull rate parameter.

- b_lambda:

  Rate hyperparameter for the Weibull rate parameter.

- a_gamma:

  Shape hyperparameter for the Weibull shape parameter.

- b_gamma:

  Rate hyperparameter for the Weibull shape parameter.

- a_tau:

  Shape hyperparameter for the spatial frailty variance or precision
  prior.

- b_tau:

  Rate hyperparameter for the spatial frailty variance or precision
  prior.

- nu_beta:

  Degrees-of-freedom hyperparameter for the cluster-specific coefficient
  prior.

- nu_tau_beta:

  Degrees-of-freedom hyperparameter for the cluster-effect scale prior.

- scale_tau_beta:

  Scale hyperparameter governing variability in cluster-specific
  coefficients.

- lambda_K:

  Rate parameter for the prior distribution on the number of clusters.

- K_max:

  Maximum allowable number of spatial clusters.

## Value

A named list of prior hyperparameters.
