# Convert BSCSM Data to a Subject-Level Data Frame

Converts the area-wise internal representation used by BSCSM into a
conventional subject-level data frame.

## Usage

``` r
# S3 method for class 'bscsm_data'
as.data.frame(x, row.names = NULL, optional = FALSE, ...)
```

## Arguments

- x:

  An object of class `"bscsm_data"`.

- row.names:

  Optional row names.

- optional:

  Logical; retained for compatibility with
  [`base::as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html).

- ...:

  Additional arguments. Currently unused.

## Value

A subject-level data frame containing `location`, `time`, `event`, `x`,
and the adjustment covariates.
