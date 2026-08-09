# Convert a BSCSM Simulation to a Data Frame

Extracts the subject-level simulated data from a `bscsm_simulation`
object.

## Usage

``` r
# S3 method for class 'bscsm_simulation'
as.data.frame(x, row.names = NULL, optional = FALSE, ...)
```

## Arguments

- x:

  An object of class `"bscsm_simulation"`.

- row.names:

  Optional row names.

- optional:

  Logical; retained for compatibility with
  [`base::as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html).

- ...:

  Additional arguments. Currently unused.

## Value

A subject-level data frame.
