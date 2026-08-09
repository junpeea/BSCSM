# Fit a Bayesian Spatially Clustered Survival Model

Fits a Weibull proportional-hazards model with a spatially clustered
coefficient for `x` and an ICAR spatial frailty:

## Usage

``` r
fit_bscsm(
  data,
  n_iter = 5000L,
  burn = 2500L,
  thin = 5L,
  n_chains = 3L,
  parallel_chains = min(as.integer(n_chains), max(1L, parallel::detectCores() - 1L)),
  K_init = 3L,
  centers_init = NULL,
  K_max = 5L,
  temperatures = bscsm_temperatures(),
  swap_every = 15L,
  seed = 2026L,
  hyper = NULL,
  verbose = TRUE
)
```

## Arguments

- data:

  A `bscsm_data` object, typically returned by
  [`prepare_bscsm_data()`](https://junpeea.github.io/BSCSM/reference/prepare_bscsm_data.md)
  or
  [`simulate_bscsm()`](https://junpeea.github.io/BSCSM/reference/simulate_bscsm.md).

- n_iter:

  Total iterations per chain.

- burn:

  Number of burn-in iterations.

- thin:

  Thinning interval.

- n_chains:

  Number of independent MCMC chains.

- parallel_chains:

  Number of independent chains run concurrently.

- K_init:

  Initial number of spatial clusters.

- centers_init:

  Optional vector of initial center locations.

- K_max:

  Maximum allowable number of clusters.

- temperatures:

  Parallel-tempering temperature ladder.

- swap_every:

  Attempt neighboring swaps every `swap_every` iterations.

- seed:

  Base RNG seed.

- hyper:

  Optional prior specification returned by
  [`bscsm_priors()`](https://junpeea.github.io/BSCSM/reference/bscsm_priors.md).

- verbose:

  Print progress.

## Value

An object of class `bscsm_fit`.

## Details

\$\$ h\_{ij}(t) = \lambda \gamma t^{\gamma-1}
\exp\\x\_{ij}\beta\_{k(i)} + Z\_{ij}^T\alpha + v_i\\. \$\$

Posterior exploration uses reversible-jump MCMC. Parallel tempering is
enabled by default with the manuscript temperature ladder
`c(1, 1.5, 2, 3, 4, 5, 7, 10, 15, 20)` and adjacent swap attempts every
15 iterations. Posterior inference is based only on the T = 1 target
chain.
