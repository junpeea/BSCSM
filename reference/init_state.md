# Initialize a BSCSM MCMC state

Initialize a BSCSM MCMC state

## Usage

``` r
init_state(
  data,
  K = 3L,
  centers = NULL,
  seed = 1L,
  move_probs = c(birth = 0.2, death = 0.3, shift = 0.5)
)
```

## Arguments

- data:

  BSCSM data object.

- K:

  Initial number of clusters.

- centers:

  Initial cluster centers.

- seed:

  RNG seed.

- move_probs:

  Named vector/list with birth, death, shift probabilities.

## Value

Internal MCMC state.
