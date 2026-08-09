# Run multiple independent BSCSM chains

Each independent chain can itself use the full parallel-tempering
ladder.

## Usage

``` r
run_n_chains(
  data,
  n_chains = 3L,
  parallel_chains = min(n_chains, max(1L, parallel::detectCores() - 1L)),
  n_iter = 5000L,
  burn = 2500L,
  thin = 5L,
  K_init = 3L,
  centers_init = NULL,
  base_seed = 2026L,
  temperatures = bscsm_temperatures(),
  swap_every = 15L,
  hyper = bscsm_priors(),
  verbose = TRUE
)
```

## Arguments

- data:

  BSCSM data object.

- n_chains:

  Number of independent chains.

- parallel_chains:

  Number of chains to execute concurrently.

- n_iter, burn, thin:

  MCMC controls.

- K_init:

  Initial number of clusters.

- centers_init:

  Initial centers, or NULL.

- base_seed:

  Base RNG seed.

- temperatures:

  PT ladder.

- swap_every:

  PT swap interval.

- hyper:

  Prior settings.

- verbose:

  Print progress.

## Value

Combined `bscsm_fit` with per-chain diagnostics attached.
