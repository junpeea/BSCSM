# Create Rectangular Lattice Coordinates

Creates coordinates for a regular rectangular spatial lattice. Locations
are ordered by x-coordinate within y-coordinate according to the
ordering returned by
[`base::expand.grid()`](https://rdrr.io/r/base/expand.grid.html).

## Usage

``` r
make_grid_coords(nx = 5L, ny = 5L)
```

## Arguments

- nx:

  Positive integer giving the number of columns in the lattice.

- ny:

  Positive integer giving the number of rows in the lattice.

## Value

A data frame with columns `x` and `y` containing `nx * ny` spatial
locations.

## Examples

``` r
coords <- make_grid_coords(
  nx = 3,
  ny = 3
)

coords
#>   x y
#> 1 1 1
#> 2 2 1
#> 3 3 1
#> 4 1 2
#> 5 2 2
#> 6 3 2
#> 7 1 3
#> 8 2 3
#> 9 3 3
```
