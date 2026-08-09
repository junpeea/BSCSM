# Run one parallel-tempered BSCSM chain

Run one parallel-tempered BSCSM chain

## Usage

``` r
run_rjmcmc_pt(
  data,
  n_iter = 5000L,
  burn = 2500L,
  thin = 5L,
  K_init = 3L,
  centers_init = NULL,
  temperatures = bscsm_temperatures(),
  swap_every = 15L,
  seed = 2026L,
  hyper = bscsm_priors(),
  verbose = FALSE
)
```

## Arguments

- data:

  BSCSM data object.

- n_iter:

  Total iterations.

- burn:

  Burn-in.

- thin:

  Thinning interval.

- K_init:

  Initial number of clusters.

- centers_init:

  Initial centers.

- temperatures:

  Temperature ladder. Default is the manuscript ladder.

- swap_every:

  Attempt adjacent swaps every this many iterations.

- seed:

  RNG seed.

- hyper:

  Prior settings.

- verbose:

  Print progress.

## Value

Posterior draws from the T=1 chain.
