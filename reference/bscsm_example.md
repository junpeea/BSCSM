# Example Simulated BSCSM Dataset

A simulated spatial survival dataset for illustrating the Bayesian
Spatially Clustered Survival Model (BSCSM). The dataset contains 500
observations from 25 spatial areas arranged on a 5-by-5 regular lattice
with rook contiguity.

## Usage

``` r
bscsm_example
```

## Format

An object of class `"bscsm_simulation"` containing five components:

- data:

  A data frame with 500 observations and six variables:

  area

  :   Spatial area identifier.

  time

  :   Observed survival or censoring time.

  event

  :   Event indicator, equal to 1 for an observed event and 0 for
      censoring.

  x

  :   Covariate with a spatially clustered regression effect.

  z1

  :   First covariate with a global regression effect.

  z2

  :   Second covariate with a global regression effect.

- adjacency:

  A 25-by-25 sparse rook-contiguity adjacency matrix.

- truth:

  A list containing the true simulation quantities, including the number
  of clusters, cluster centers, spatial partition, cluster-specific
  coefficients, global coefficients, Weibull parameters, spatial
  variance, frailties, event times, censoring times, and censoring
  fraction.

- bscsm_data:

  An object of class `"bscsm_data"` containing the area-specific
  survival outcomes, covariates, spatial adjacency and precision
  matrices, coordinates, and related quantities in the format used by
  BSCSM fitting functions.

- settings:

  A list containing the settings used to generate the example, including
  sample sizes, standardization options, random seed, and
  spatial-contiguity setting.

## Details

The data were generated under two spatial clusters with centers at areas
3 and 23 and cluster-specific regression coefficients -1 and 1,
respectively.

The example was generated with 20 observations per spatial area, giving
a total sample size of 500. The true model contains two spatial clusters
with cluster-specific coefficients \\\beta_1=-1\\ and \\\beta_2=1\\. The
global regression coefficients are \\\alpha=(0.5,-0.5)\\, the Weibull
scale and shape parameters are 0.5 and 1.5, respectively, and the ICAR
spatial variance parameter is 0.1.

This dataset is intended for examples, demonstrations, tests, and
introductory vignettes. It is not a real clinical or epidemiologic
dataset.

## Examples

``` r
data("bscsm_example")

str(bscsm_example, max.level = 1)
#> List of 5
#>  $ data      :'data.frame':  500 obs. of  6 variables:
#>  $ adjacency :
#> Loading required namespace: Matrix
#> Formal class 'dgCMatrix' [package "Matrix"] with 6 slots
#>  $ truth     :List of 15
#>  $ bscsm_data:List of 16
#>   ..- attr(*, "class")= chr [1:2] "bscsm_data" "list"
#>  $ settings  :List of 10
#>  - attr(*, "class")= chr [1:2] "bscsm_simulation" "list"
head(bscsm_example$data)
#>   area      time event          x         z1         z2
#> 1    1 0.4283560     1 0.04820681 -0.8336585 -1.7343970
#> 2    1 1.2814859     1 1.90808383  1.4181412 -0.2727283
#> 3    1 1.4532626     1 1.73094453  0.7117861 -1.7999295
#> 4    1 2.1133139     1 0.05814584 -0.4024977  1.1527410
#> 5    1 1.1964660     1 0.64532816  0.7993622 -1.0033195
#> 6    1 0.6252587     1 1.72562899  0.4264844  0.1482100

# True number of spatial clusters
bscsm_example$truth$K
#> [1] 2

# True cluster-specific coefficients
bscsm_example$truth$beta
#> [1] -1  1

# Data object suitable for BSCSM analysis
dat <- bscsm_example$bscsm_data
```
