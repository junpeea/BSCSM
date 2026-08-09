# Choose spatially separated initial centers

Choose spatially separated initial centers

## Usage

``` r
choose_spread_centers(data, K = 3L, candidate_ids = seq_len(data$m))
```

## Arguments

- data:

  BSCSM data object containing `D_all`.

- K:

  Number of centers.

- candidate_ids:

  Optional candidate area indices.

## Value

Integer vector of center indices.
