# Introduction to BSCSM

## Overview

`BSCSM` implements Bayesian Spatially Clustered Survival Models for
settings in which the effect of a selected covariate may vary across
geographically coherent regions while residual spatial dependence
remains after adjustment for observed predictors.

The central idea is to distinguish two forms of spatial heterogeneity:

``` math
\beta_{k(i)}
```

represents a cluster-specific regression effect for a selected
covariate, whereas

``` math
v_i
```

represents a location-specific spatial frailty.

Thus, BSCSM separates spatial heterogeneity in a covariate–survival
association from residual geographic variation in survival risk.

This vignette introduces the model, simulation interface, fitting
workflow, posterior cluster summaries, clustered covariate effects,
spatial frailties, and basic MCMC diagnostics.

## 1. Why spatially clustered survival effects?

Many spatial survival models assume a regression coefficient is constant
across all geographic regions:

``` math
\beta_i = \beta.
```

That assumption may be unrealistic if the association between an
exposure and survival differs across regions because of local healthcare
systems, socioeconomic conditions, environmental exposures, or other
spatially structured factors.

A continuously varying coefficient model instead assumes

``` math
\beta_i = \beta(s_i),
```

where the effect changes smoothly over space.

BSCSM takes a different approach:

``` math
\beta_i = \beta_{k(i)},
```

where $`k(i)`$ denotes the latent cluster containing location $`i`$.

This piecewise-constant representation can be useful when neighboring
locations share similar effects but relatively sharp boundaries separate
regions with distinct covariate–survival relationships.

The clustered coefficient should not be confused with the spatial
frailty. In BSCSM,

- $`\beta_{k(i)}`$ captures spatial heterogeneity in the effect of the
  selected covariate;
- $`v_i`$ captures residual spatial heterogeneity after the modeled
  covariate effects are accounted for.

## 2. Model specification

For subject $`j`$ in spatial location $`i`$, BSCSM assumes a Weibull
proportional-hazards model

``` math
h_{ij}(t)
=
\lambda \gamma t^{\gamma-1}
\exp\left\{
x_{ij}\beta_{k(i)}
+
\mathbf z_{ij}^{\top}\boldsymbol\alpha
+
v_i
\right\}.
```

The components are:

| Quantity              | Interpretation                             |
|-----------------------|--------------------------------------------|
| $`x_{ij}`$            | covariate whose effect may vary spatially  |
| $`\beta_{k(i)}`$      | cluster-specific log-hazard coefficient    |
| $`\mathbf z_{ij}`$    | covariates with spatially constant effects |
| $`\boldsymbol\alpha`$ | global regression coefficients             |
| $`v_i`$               | ICAR spatial frailty                       |
| $`K`$                 | number of occupied spatial clusters        |
| $`k(i)`$              | latent cluster membership of area $`i`$    |
| $`\lambda`$           | Weibull scale/rate parameter               |
| $`\gamma`$            | Weibull shape parameter                    |

The latent spatial partition and $`K`$ are unknown and inferred jointly
with the regression parameters and frailties.

## 3. Packaged example data

The package contains a small fully simulated dataset for tutorials.

``` r

library(BSCSM)

data("bscsm_example")

str(
  bscsm_example,
  max.level = 1
)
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
```

The subject-level data are stored in:

``` r

head(
  bscsm_example$data
)
#>   area      time event          x         z1         z2
#> 1    1 0.4283560     1 0.04820681 -0.8336585 -1.7343970
#> 2    1 1.2814859     1 1.90808383  1.4181412 -0.2727283
#> 3    1 1.4532626     1 1.73094453  0.7117861 -1.7999295
#> 4    1 2.1133139     1 0.05814584 -0.4024977  1.1527410
#> 5    1 1.1964660     1 0.64532816  0.7993622 -1.0033195
#> 6    1 0.6252587     1 1.72562899  0.4264844  0.1482100
```

The spatial structure is available through:

``` r

bscsm_example$adjacency
#> 25 x 25 sparse Matrix of class "dgCMatrix"
#>                                                        
#>  [1,] . 1 . . . 1 . . . . . . . . . . . . . . . . . . .
#>  [2,] 1 . 1 . . . 1 . . . . . . . . . . . . . . . . . .
#>  [3,] . 1 . 1 . . . 1 . . . . . . . . . . . . . . . . .
#>  [4,] . . 1 . 1 . . . 1 . . . . . . . . . . . . . . . .
#>  [5,] . . . 1 . . . . . 1 . . . . . . . . . . . . . . .
#>  [6,] 1 . . . . . 1 . . . 1 . . . . . . . . . . . . . .
#>  [7,] . 1 . . . 1 . 1 . . . 1 . . . . . . . . . . . . .
#>  [8,] . . 1 . . . 1 . 1 . . . 1 . . . . . . . . . . . .
#>  [9,] . . . 1 . . . 1 . 1 . . . 1 . . . . . . . . . . .
#> [10,] . . . . 1 . . . 1 . . . . . 1 . . . . . . . . . .
#> [11,] . . . . . 1 . . . . . 1 . . . 1 . . . . . . . . .
#> [12,] . . . . . . 1 . . . 1 . 1 . . . 1 . . . . . . . .
#> [13,] . . . . . . . 1 . . . 1 . 1 . . . 1 . . . . . . .
#> [14,] . . . . . . . . 1 . . . 1 . 1 . . . 1 . . . . . .
#> [15,] . . . . . . . . . 1 . . . 1 . . . . . 1 . . . . .
#> [16,] . . . . . . . . . . 1 . . . . . 1 . . . 1 . . . .
#> [17,] . . . . . . . . . . . 1 . . . 1 . 1 . . . 1 . . .
#> [18,] . . . . . . . . . . . . 1 . . . 1 . 1 . . . 1 . .
#> [19,] . . . . . . . . . . . . . 1 . . . 1 . 1 . . . 1 .
#> [20,] . . . . . . . . . . . . . . 1 . . . 1 . . . . . 1
#> [21,] . . . . . . . . . . . . . . . 1 . . . . . 1 . . .
#> [22,] . . . . . . . . . . . . . . . . 1 . . . 1 . 1 . .
#> [23,] . . . . . . . . . . . . . . . . . 1 . . . 1 . 1 .
#> [24,] . . . . . . . . . . . . . . . . . . 1 . . . 1 . 1
#> [25,] . . . . . . . . . . . . . . . . . . . 1 . . . 1 .
bscsm_example$coordinates
#> NULL
```

Because the dataset is simulated, the true generating values are also
available:

``` r

bscsm_example$truth$K
#> [1] 2
bscsm_example$truth$centers
#> [1]  3 23
bscsm_example$truth$cluster
#>  [1] 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 2 2 2 2 2 2 2 2 2 2
bscsm_example$truth$beta
#> [1] -1  1
bscsm_example$truth$beta_location
#>  [1] -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1  1  1  1  1  1  1  1  1  1  1
```

## 4. Simulating BSCSM data

The general simulator accepts an adjacency matrix, cluster centers, and
cluster-specific coefficients directly.

``` r

coords <- make_grid_coords(
  nx = 5,
  ny = 5
)

W <- rook_adjacency(
  coords
)

sim <- simulate_bscsm(
  n_per_area = 80,
  adjacency = W,
  coords = coords,
  centers = c(3, 13, 23),
  beta = c(-1, 1, 2),
  alpha = c(0.5, -0.5),
  lambda = 0.5,
  gamma = 1.5,
  tau2 = 0.10,
  censor_rate = 0.10,
  seed = 2026
)
```

The returned object deliberately separates observed data from truth and
internal computational objects:

``` r

sim$data
sim$adjacency
sim$truth
sim$bscsm_data
sim$settings
```

The main simulation truth includes:

``` r

sim$truth$K
sim$truth$centers
sim$truth$cluster
sim$truth$beta
sim$truth$beta_location
sim$truth$alpha
sim$truth$lambda
sim$truth$gamma
sim$truth$tau2
sim$truth$frailty
```

For reproducing the manuscript scenarios, use:

``` r

sim1 <- simulate_bscsm_scenario(
  scenario = 1,
  seed = 2026
)

sim2 <- simulate_bscsm_scenario(
  scenario = 2,
  seed = 2026
)

sim3 <- simulate_bscsm_scenario(
  scenario = 3,
  seed = 2026
)
```

## 5. Preparing data for the sampler

The lower-level sampler uses a location-specific list representation.

``` r

dat <- bscsm_example$data

bscsm_dat <- prepare_bscsm_data(
  time = dat$time,
  event = dat$event,
  x = dat$x,
  Z = as.matrix(
    dat[, c("z1", "z2")]
  ),
  location = dat$location,
  W = bscsm_example$adjacency,
  coords = bscsm_example$coordinates
)
```

The prepared object contains:

``` r

bscsm_dat$m
bscsm_dat$N
bscsm_dat$p
bscsm_dat$W
bscsm_dat$C
bscsm_dat$D_all
```

## 6. Fitting BSCSM

A model can be fit with multiple independent MCMC chains and parallel
tempering.

The following code is intentionally not executed when the vignette is
built because a proper RJMCMC analysis is computationally expensive.

``` r

fit <- fit_bscsm(
  data = bscsm_dat,
  n_iter = 5000,
  burn = 2500,
  thin = 5,
  n_chains = 3,
  parallel_chains = 3,
  K_init = 2,
  K_max = 5,
  temperatures = bscsm_temperatures(),
  swap_every = 15,
  seed = 2026,
  verbose = TRUE
)
```

At a high level:

1.  RJMCMC explores different values of $`K`$ and different spatial
    partitions.
2.  Fixed-dimensional MCMC updates regression coefficients, Weibull
    parameters, and ICAR frailties.
3.  Parallel tempering improves exploration of competing posterior
    modes.
4.  Independent chains support convergence assessment.
5.  Posterior inference uses only draws from the target temperature
    $`T=1`$.

## 7. Posterior number of clusters

The posterior distribution of the number of occupied clusters can be
visualized with:

``` r

plot(
  fit,
  type = "K"
)
```

The posterior modal occupied number of clusters is:

``` r

modal_occupied_K(
  fit
)
```

BSCSM summarizes the number of *occupied* clusters from the actual
sampled location labels:

``` math
K_{\mathrm{occupied}}^{(s)}
=
\left|
\left\{
k_i^{(s)}:
i=1,\ldots,m
\right\}
\right|.
```

This is preferable to relying only on a nominal trans-dimensional state
variable because posterior inference should correspond to the clustering
configuration actually represented in each draw.

## 8. Posterior similarity matrix

Cluster labels themselves are arbitrary. For example,

``` math
(1,1,2,2)
```

and

``` math
(5,5,3,3)
```

describe the same partition.

A label-invariant summary is the posterior similarity matrix:

``` math
S_{ij}
=
P\left\{
k(i)=k(j)
\mid y
\right\}.
```

It can be computed using:

``` r

S <- similarity_matrix(
  fit
)
```

Each entry gives the posterior probability that locations $`i`$ and
$`j`$ belong to the same cluster.

## 9. Representative spatial partition

A representative partition can be useful for geographic interpretation.

The default recommendation is Dahl’s least-squares partition:

``` r

rep_part <- representative_partition(
  fit,
  method = "dahl"
)

rep_part$K
rep_part$labels
```

A spectral alternative is also available:

``` r

rep_part_spectral <- representative_partition(
  fit,
  method = "spectral"
)
```

The representative partition should be interpreted as a summary of a
posterior distribution over partitions, not as a replacement for the
full posterior clustering uncertainty.

## 10. Clustered covariate effects

A key inferential distinction in BSCSM is between marginal inference and
representative-partition inference.

### 10.1 Marginal location-specific effects

Marginal inference integrates over both $`K`$ and partition uncertainty:

``` math
p(\beta_i \mid y)
=
\sum_K
\sum_{\mathcal P}
p(
\beta_i
\mid
K,\mathcal P,y
)
p(
K,\mathcal P
\mid y
).
```

Use:

``` r

summary(
  fit,
  partition = "marginal"
)
```

or:

``` r

marginal_effects <- posterior_location_effects(
  fit
)

marginal_effects
```

These are the preferred summaries when the inferential target is the
full posterior uncertainty in a location-specific effect.

### 10.2 Representative-partition effects

Representative-partition inference conditions on a selected occupied
cluster count and a representative partition:

``` math
p\left(
\beta_k
\mid
K=\widehat K,
\mathcal P=\widehat{\mathcal P},
y
\right).
```

Use:

``` r

summary(
  fit,
  partition = "representative",
  representative_method = "dahl"
)
```

or:

``` r

conditional_effects <- posterior_partition_effects(
  fit,
  method = "dahl"
)

conditional_effects$cluster_effects
conditional_effects$location_effects
```

The conditional object also reports the posterior support for the
selected partition:

``` r

conditional_effects$n_retained_draws

conditional_effects$partition_probability_unconditional

conditional_effects$partition_probability_given_K
```

Representative-partition credible intervals are conditional intervals
and should not be interpreted as incorporating the full uncertainty in
$`K`$ and the partition.

## 11. Coefficient extraction

The [`coef()`](https://rdrr.io/r/stats/coef.html) interface preserves
the same distinction.

Marginal location effects:

``` r

coef(
  fit,
  partition = "marginal"
)
```

Representative cluster effects:

``` r

coef(
  fit,
  partition = "representative",
  component = "cluster",
  representative_method = "dahl"
)
```

Global regression coefficients:

``` r

posterior_alpha_effects(
  fit
)
```

## 12. Spatial frailties

Posterior spatial frailties can be summarized from:

``` r

frailty_mean <- colMeans(
  fit$v
)

frailty_mean
```

For location $`i`$,

- $`v_i > 0`$ corresponds to higher residual hazard after accounting for
  the modeled covariates;
- $`v_i < 0`$ corresponds to lower residual hazard.

The clustered covariate contribution and frailty contribution should be
interpreted separately:

``` math
x_{ij}\beta_{k(i)}
+
v_i.
```

Two locations can have similar total linear predictors but very
different decompositions into clustered covariate effects and residual
spatial frailty.

## 13. Plotting clustered effects

Marginal effects:

``` r

plot(
  fit,
  type = "effects",
  partition = "marginal"
)
```

On the hazard-ratio scale:

``` r

plot(
  fit,
  type = "effects",
  partition = "marginal",
  hazard_ratio = TRUE
)
```

Representative-partition effects:

``` r

plot(
  fit,
  type = "effects",
  partition = "representative",
  representative_method = "dahl"
)
```

Cluster-level fixed-partition intervals can be shown with:

``` r

plot_partition_effects(
  fit,
  representative_method = "dahl"
)
```

## 14. MCMC diagnostics

Responsible inference requires evaluation of both conventional MCMC
behavior and trans-dimensional exploration.

Trace plots:

``` r

plot(
  fit,
  type = "trace",
  parameter = "loglik"
)

plot(
  fit,
  type = "trace",
  parameter = "K"
)

plot(
  fit,
  type = "trace",
  parameter = "gamma"
)
```

Autocorrelation:

``` r

plot(
  fit,
  type = "acf",
  parameter = "loglik"
)
```

Scalar diagnostics:

``` r

bscsm_diagnostics(
  fit
)
```

Multiple-chain diagnostics:

``` r

fit$multichain_diagnostics
```

Move acceptance:

``` r

bscsm_acceptance(
  fit
)
```

Parallel-tempering swap acceptance:

``` r

bscsm_swap_diagnostics(
  fit
)

plot(
  fit,
  type = "swap"
)
```

## 15. Practical interpretation workflow

A practical BSCSM analysis can proceed in the following order:

1.  Inspect conventional scalar traces and convergence diagnostics.
2.  Examine traces and posterior probabilities of occupied $`K`$.
3.  Evaluate RJMCMC birth, death, and shift acceptance.
4.  Evaluate parallel-tempering swap behavior.
5.  Inspect the posterior similarity matrix.
6.  Summarize marginal location-specific effects.
7.  If a geographic clustering summary is scientifically useful, obtain
    a representative partition.
8.  Report representative-partition effects explicitly as conditional
    summaries.
9.  Interpret clustered covariate effects separately from ICAR
    frailties.

## 16. Next steps

The companion vignette, *MCMC and Posterior Inference in BSCSM*,
provides a more technical discussion of:

- RJMCMC moves;
- parallel tempering;
- multiple independent chains;
- posterior similarity matrices;
- uncertainty in $`K`$;
- representative partitions;
- label-invariant partition matching;
- marginal versus partition-conditioned posterior estimands;
- convergence diagnostics for trans-dimensional sampling.
