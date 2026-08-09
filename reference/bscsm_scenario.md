# BSCSM Simulation Scenario

Returns the simulation parameters for one of the predefined simulation
scenarios used in the BSCSM simulation study.

## Usage

``` r
bscsm_scenario(scenario, config = NULL)
```

## Arguments

- scenario:

  Integer identifying the simulation scenario. Must be 1, 2, or 3.

- config:

  Optional named list containing values that override elements of the
  default simulation configuration. Supported overrides include `nx`,
  `ny`, `nrow`, `ncol`, `n_per_area`, `coords`, `adjacency`, `W`,
  `centers`, `beta`, `alpha`, `lambda`, `gamma`, `tau2`, and
  `censor_rate`.

## Value

A named list containing the simulation configuration, spatial structure,
scenario-specific true parameters, number of clusters `K`, and
area-specific sample sizes `n_i`.

## Details

The default manuscript design uses a 5 x 5 rook-contiguous lattice with
80 subjects per spatial area.
