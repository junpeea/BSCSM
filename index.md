# BSCSM

- [BSCSM](#bscsm)
  - [Bayesian Spatially Clustered Survival
    Models](#bayesian-spatially-clustered-survival-models)
  - [Installation](#installation)
  - [Model](#model)
  - [Quick start with packaged example
    data](#quick-start-with-packaged-example-data)
  - [Preparing data](#preparing-data)
  - [Fitting BSCSM](#fitting-bscsm)
  - [Basic fitted-model output](#basic-fitted-model-output)
- [Posterior inference](#posterior-inference)
  - [Marginal inference](#marginal-inference)
  - [Representative-partition
    inference](#representative-partition-inference)
  - [Dahl versus spectral representative
    partitions](#dahl-versus-spectral-representative-partitions)
- [Coefficient extraction](#coefficient-extraction)
  - [Marginal location-specific
    coefficients](#marginal-location-specific-coefficients)
  - [Representative cluster
    coefficients](#representative-cluster-coefficients)
  - [Global coefficients](#global-coefficients)
- [Posterior partition summaries](#posterior-partition-summaries)
  - [Posterior modal occupied K](#posterior-modal-occupied-k)
  - [Posterior similarity matrix](#posterior-similarity-matrix)
  - [Dahl representative partition](#dahl-representative-partition)
- [Plotting](#plotting)
  - [Posterior distribution of occupied
    K](#posterior-distribution-of-occupied-k)
  - [Marginal spatial effects](#marginal-spatial-effects)
  - [Representative-partition
    effects](#representative-partition-effects)
- [MCMC diagnostics](#mcmc-diagnostics)
  - [Trace plots](#trace-plots)
  - [Autocorrelation](#autocorrelation)
  - [Effective sample size](#effective-sample-size)
  - [MCMC acceptance rates](#mcmc-acceptance-rates)
- [Parallel tempering](#parallel-tempering)
- [Prediction](#prediction)
- [Simulating data](#simulating-data)
  - [Simulation truth](#simulation-truth)
  - [Graph versus Euclidean distance](#graph-versus-euclidean-distance)
  - [Retaining latent quantities](#retaining-latent-quantities)
- [Reproducing the manuscript simulation
  scenarios](#reproducing-the-manuscript-simulation-scenarios)
- [Spatial utilities](#spatial-utilities)
  - [Rook adjacency](#rook-adjacency)
  - [ICAR precision matrix](#icar-precision-matrix)
  - [Pairwise spatial distances](#pairwise-spatial-distances)
- [Interpretation of clustered and frailty
  effects](#interpretation-of-clustered-and-frailty-effects)
- [Why marginal and representative summaries
  differ](#why-marginal-and-representative-summaries-differ)
- [Example analysis workflow](#example-analysis-workflow)
- [Package organization](#package-organization)
- [Testing](#testing)
- [Development](#development)
- [Data availability](#data-availability)
- [Authors](#authors)
- [License](#license)
- [Reporting issues](#reporting-issues)

## Bayesian Spatially Clustered Survival Models

`BSCSM` implements Bayesian spatial survival models in which the effect
of a selected covariate may vary across latent, spatially contiguous
clusters while residual geographic dependence is modeled through an
intrinsic conditional autoregressive (ICAR) frailty.

The package is designed for survival applications in which a globally
constant regression coefficient may be scientifically unrealistic, but a
continuously varying spatial coefficient surface may be difficult to
interpret. Instead, BSCSM represents the spatially varying effect as
piecewise constant across latent geographic clusters.

The model combines:

- a Weibull proportional-hazards survival model;
- cluster-specific regression coefficients for a selected covariate;
- spatially contiguous latent clustering;
- ICAR spatial frailties for residual geographic dependence;
- reversible-jump Markov chain Monte Carlo (RJMCMC) for uncertainty in
  the number and configuration of clusters;
- parallel tempering to improve exploration of multimodal posterior
  distributions;
- posterior similarity matrix and representative-partition summaries;
- marginal inference that integrates over uncertainty in both the number
  of clusters and the partition;
- fixed-partition inference conditional on a representative clustering
  configuration.

The package is intended for methodological research, spatial survival
analysis, simulation studies, reproducible examples, and development of
spatially heterogeneous survival models.

------------------------------------------------------------------------

## Installation

You can install the development version of `BSCSM` from GitHub with:

``` r

# install.packages("remotes")

remotes::install_github(
  "junpeea/BSCSM"
)
```

Then load the package:

``` r

library(BSCSM)
library(survival)
```

------------------------------------------------------------------------

## Model

For subject \$\`j\`\$ in spatial location \$\`i\`\$, BSCSM assumes a
Weibull proportional-hazards model of the form

``` math

h_{ij}(t)
=
\lambda \gamma t^{\gamma-1}
\exp\left\{
x_{ij}\beta_{k(i)}
+
\mathbf{z}_{ij}^{\top}\boldsymbol{\alpha}
+
v_i
\right\},
```

where

- \$\`x\_{ij}\`\$ is the covariate whose effect may vary spatially;
- \$\`\beta\_{k(i)}\`\$ is the regression coefficient associated with
  the latent spatial cluster containing location \$\`i\`\$;
- \$\`\mathbf{z}\_{ij}\`\$ contains covariates with spatially constant
  effects;
- \$\`\boldsymbol{\alpha}\`\$ is the vector of global regression
  coefficients;
- \$\`v_i\`\$ is a location-specific ICAR frailty;
- \$\`\lambda \> 0\`\$ is the Weibull scale/rate parameter;
- \$\`\gamma \> 0\`\$ is the Weibull shape parameter.

Locations sharing the same latent cluster have the same value of
\$\`\beta\_{k(i)}\`\$, while the ICAR frailty captures residual spatial
dependence not explained by the clustered covariate effect.

------------------------------------------------------------------------

## Quick start with packaged example data

`BSCSM` includes a small simulated dataset for examples and tutorials.

``` r

data("bscsm_example")

str(
  bscsm_example,
  max.level = 1
)
```

The object contains:

``` r

bscsm_example$data
bscsm_example$adjacency
bscsm_example$coordinates
bscsm_example$truth
```

The subject-level data can be inspected with:

``` r

head(
  bscsm_example$data
)
```

The main variables are:

- `location`: spatial location identifier;
- `time`: observed survival or censoring time;
- `event`: event indicator;
- `x`: covariate with a potentially spatially varying coefficient;
- `z1`, `z2`: covariates with spatially constant coefficients.

The simulated truth is also available:

``` r

bscsm_example$truth$K

bscsm_example$truth$centers

bscsm_example$truth$cluster

bscsm_example$truth$beta

bscsm_example$truth$beta_location
```

Because the example is fully simulated, it can be used to compare
posterior estimates directly with the true generating values.

------------------------------------------------------------------------

## Preparing data

The lower-level BSCSM sampler uses an internal area-specific list
representation.

Subject-level survival data can be converted using
[`prepare_bscsm_data()`](https://junpeea.github.io/BSCSM/reference/prepare_bscsm_data.md).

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

The resulting object contains the spatial adjacency structure, ICAR
precision matrix, pairwise distances, subject-level covariates organized
by location, survival outcomes, and other quantities required by the
MCMC sampler.

``` r

class(
  bscsm_dat
)

bscsm_dat$m

bscsm_dat$N

bscsm_dat$p
```

------------------------------------------------------------------------

## Fitting BSCSM

A model can be fit using the sampler-ready object.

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
  seed = 2026
)
```

The current default parallel-tempering temperature ladder is

``` r

bscsm_temperatures()
```

which returns

``` text
1, 1.5, 2, 3, 4, 5, 7, 10, 15, 20
```

Adjacent temperature swaps are attempted every 15 iterations by default.

Posterior inference is based on samples from the target chain with
temperature \$\`T=1\`\$.

------------------------------------------------------------------------

## Basic fitted-model output

Print the fitted object with:

``` r

fit
```

The fitted object stores posterior samples including:

``` r

fit$K

fit$beta_loc

fit$alpha

fit$v

fit$lambda

fit$gamma

fit$tau2

fit$loglik
```

where `beta_loc` contains the location-specific clustered regression
coefficient implied by every retained posterior draw.

------------------------------------------------------------------------

# Posterior inference

A particularly important feature of BSCSM is the explicit distinction
between:

1.  marginal inference that integrates over uncertainty in both
    \$\`K\`\$ and the spatial partition; and
2.  representative-partition inference that conditions on a selected
    \$\`K\`\$ and a fixed representative partition.

These answer different inferential questions and should not be
interpreted interchangeably.

------------------------------------------------------------------------

## Marginal inference

Marginal inference uses all retained posterior draws.

For location \$\`i\`\$,

``` math

p(\beta_i \mid y)
=
\sum_K
\sum_{\mathcal{P}}
p(
\beta_i
\mid
K,\mathcal{P},y
)
p(
K,\mathcal{P}
\mid
y
).
```

This therefore incorporates uncertainty in:

- the number of clusters;
- the spatial partition;
- the cluster-specific regression coefficients.

Use:

``` r

summary(
  fit,
  partition = "marginal"
)
```

or directly:

``` r

marginal_effects <-
  posterior_location_effects(
    fit
  )

head(
  marginal_effects
)
```

Typical output includes:

- posterior mean;
- posterior standard deviation;
- posterior median;
- lower and upper credible limits;
- posterior probability that the coefficient is positive;
- posterior probability that the coefficient is negative;
- corresponding hazard-ratio summaries.

Marginal inference is generally the preferred summary when the
scientific target is the overall posterior uncertainty about the
location-specific effect.

------------------------------------------------------------------------

## Representative-partition inference

In some settings, a fixed spatial clustering configuration is useful for
interpretation.

Representative-partition inference conditions on:

``` math

K = \widehat K
```

and a representative partition

``` math

\mathcal{P}
=
\widehat{\mathcal{P}}.
```

By default, \$\`\widehat K\`\$ is the posterior modal occupied number of
clusters.

A Dahl representative partition can then be selected using posterior
co-clustering probabilities.

``` r

summary(
  fit,
  partition = "representative",
  representative_method = "dahl"
)
```

The corresponding direct function is:

``` r

partition_effects <-
  posterior_partition_effects(
    fit,
    method = "dahl"
  )
```

Cluster-specific summaries are available through:

``` r

partition_effects$cluster_effects
```

and the same fixed-partition effects mapped back to locations are
available through:

``` r

partition_effects$location_effects
```

The returned object also reports:

``` r

partition_effects$conditioned_on_K

partition_effects$representative_method

partition_effects$representative_labels

partition_effects$n_retained_draws

partition_effects$partition_probability_unconditional

partition_effects$partition_probability_given_K
```

These quantities make the conditioning explicit.

Because representative-partition intervals condition on a selected
clustering configuration, they may be narrower than fully marginal
intervals. They should therefore be interpreted as conditional summaries
rather than as summaries of total posterior uncertainty.

------------------------------------------------------------------------

## Dahl versus spectral representative partitions

The package currently supports:

``` r

representative_partition(
  fit,
  method = "dahl"
)

representative_partition(
  fit,
  method = "spectral"
)
```

The Dahl partition selects an observed posterior partition minimizing
squared distance from the posterior similarity matrix.

The spectral option applies spectral clustering to the posterior
similarity matrix after conditioning on the selected number of occupied
clusters.

For most fixed-partition summaries, `"dahl"` is the recommended default
because the resulting representative configuration corresponds to an
actually sampled posterior partition.

------------------------------------------------------------------------

# Coefficient extraction

The standard [`coef()`](https://rdrr.io/r/stats/coef.html) interface
also preserves the distinction between marginal and
representative-partition inference.

## Marginal location-specific coefficients

``` r

coef(
  fit,
  partition = "marginal"
)
```

This is equivalent to:

``` r

coef(
  fit,
  partition = "marginal",
  component = "location"
)
```

------------------------------------------------------------------------

## Representative cluster coefficients

``` r

coef(
  fit,
  partition = "representative",
  component = "cluster",
  representative_method = "dahl"
)
```

To map those cluster effects to locations:

``` r

coef(
  fit,
  partition = "representative",
  component = "location",
  representative_method = "dahl"
)
```

------------------------------------------------------------------------

## Global coefficients

The spatially constant coefficients can be summarized using:

``` r

posterior_alpha_effects(
  fit
)
```

or:

``` r

coef(
  fit,
  partition = "marginal",
  component = "alpha"
)
```

------------------------------------------------------------------------

# Posterior partition summaries

## Posterior modal occupied K

The number of occupied clusters is summarized from the actual sampled
location labels rather than relying only on the nominal RJMCMC state
dimension.

``` r

modal_occupied_K(
  fit
)
```

This distinction is useful when diagnosing trans-dimensional sampler
output.

------------------------------------------------------------------------

## Posterior similarity matrix

The posterior similarity matrix contains pairwise co-clustering
probabilities:

``` math

S_{ij}
=
P\{
k(i)=k(j)
\mid y
\}.
```

Compute it with:

``` r

S <- similarity_matrix(
  fit
)
```

The diagonal entries are equal to one, while off-diagonal entries
represent posterior probabilities that two locations belong to the same
latent cluster.

------------------------------------------------------------------------

## Dahl representative partition

``` r

dahl <- dahl_partition(
  fit,
  K = modal_occupied_K(fit)
)

dahl$labels
```

------------------------------------------------------------------------

# Plotting

The fitted model has a standard
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) interface.

## Posterior distribution of occupied K

``` r

plot(
  fit,
  type = "K"
)
```

------------------------------------------------------------------------

## Marginal spatial effects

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

------------------------------------------------------------------------

## Representative-partition effects

``` r

plot(
  fit,
  type = "effects",
  partition = "representative",
  representative_method = "dahl"
)
```

Cluster-level rather than location-level intervals can be plotted with:

``` r

plot_partition_effects(
  fit,
  representative_method = "dahl"
)
```

or on the hazard-ratio scale:

``` r

plot_partition_effects(
  fit,
  representative_method = "dahl",
  hazard_ratio = TRUE
)
```

------------------------------------------------------------------------

# MCMC diagnostics

## Trace plots

``` r

plot(
  fit,
  type = "trace",
  parameter = "loglik"
)
```

Other available examples include:

``` r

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

plot(
  fit,
  type = "trace",
  parameter = "alpha1"
)
```

------------------------------------------------------------------------

## Autocorrelation

``` r

plot(
  fit,
  type = "acf",
  parameter = "loglik"
)
```

------------------------------------------------------------------------

## Effective sample size

``` r

bscsm_diagnostics(
  fit
)
```

For multiple independent chains, BSCSM also reports multi-chain
diagnostics such as:

- \$\`\widehat R\`\$;
- bulk effective sample size;
- tail effective sample size.

These are stored in:

``` r

fit$multichain_diagnostics
```

------------------------------------------------------------------------

## MCMC acceptance rates

``` r

bscsm_acceptance(
  fit
)
```

Acceptance summaries are available for parameters and RJMCMC moves such
as:

- `beta`;
- `alpha`;
- `v`;
- `gamma`;
- `birth`;
- `death`;
- `shift`;
- `tau_beta`.

------------------------------------------------------------------------

# Parallel tempering

BSCSM uses parallel tempering to improve exploration of spatial cluster
configurations.

The default temperature ladder is:

``` r

bscsm_temperatures()
```

Adjacent-temperature swap diagnostics can be examined with:

``` r

bscsm_swap_diagnostics(
  fit
)
```

or plotted with:

``` r

plot(
  fit,
  type = "swap"
)
```

Posterior inference always uses the target temperature chain
\$\`T=1\`\$.

------------------------------------------------------------------------

# Prediction

Posterior relative hazards can be obtained using
[`predict()`](https://rdrr.io/r/stats/predict.html).

For example:

``` r

newdat <- data.frame(
  location = c(1L, 5L, 9L),
  x = c(-1, 0, 1)
)

Znew <- matrix(
  0,
  nrow = 3,
  ncol = 2
)

predict(
  fit,
  newdata = newdat,
  Z = Znew,
  type = "relative_hazard"
)
```

Posterior survival probabilities at specified times can be obtained
with:

``` r

predict(
  fit,
  newdata = newdat,
  Z = Znew,
  times = c(1, 2, 3),
  type = "survival"
)
```

The returned summaries include posterior means, medians, and credible
intervals.

------------------------------------------------------------------------

# Simulating data

A major feature of the package is the general-purpose
[`simulate_bscsm()`](https://junpeea.github.io/BSCSM/reference/simulate_bscsm.md)
function.

First create an adjacency structure:

``` r

coords <- make_grid_coords(
  5,
  5
)

W <- rook_adjacency(
  coords
)
```

Then simulate:

``` r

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

The returned object is organized as:

``` r

sim$data

sim$adjacency

sim$truth

sim$bscsm_data

sim$settings
```

------------------------------------------------------------------------

## Simulation truth

The data-generating quantities are retained separately:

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

This makes simulation studies and posterior recovery assessments
straightforward.

------------------------------------------------------------------------

## Graph versus Euclidean distance

When spatial coordinates are supplied:

``` r

simulate_bscsm(
  ...,
  coords = coords
)
```

cluster assignment is based on Euclidean distance to the supplied
centers.

When `coords = NULL`, assignment is based on shortest-path distance in
the supplied adjacency graph.

The method used is recorded in:

``` r

sim$settings$distance_method
```

------------------------------------------------------------------------

## Retaining latent quantities

For simulation validation, latent event times, censoring times, and
subject-level linear predictors can optionally be retained:

``` r

sim <- simulate_bscsm(
  n_per_area = 20,
  adjacency = W,
  coords = coords,
  centers = c(3, 13, 23),
  beta = c(-1, 1, 2),
  seed = 2026,
  keep_latent = TRUE
)

sim$truth$event_time

sim$truth$censor_time

sim$truth$linear_predictor
```

------------------------------------------------------------------------

# Reproducing the manuscript simulation scenarios

The package contains convenience settings for the final simulation study
used in the BSCSM manuscript.

``` r

bscsm_scenario(
  1
)

bscsm_scenario(
  2
)

bscsm_scenario(
  3
)
```

The scenarios are:

### Scenario 1

``` math

K=1,
\qquad
\beta_1=1.
```

Center:

``` text
13
```

### Scenario 2

``` math

K=2,
\qquad
(\beta_1,\beta_2)
=
(-1,1).
```

Centers:

``` text
3, 23
```

### Scenario 3

``` math

K=3,
\qquad
(\beta_1,\beta_2,\beta_3)
=
(-1,1,2).
```

Centers:

``` text
3, 13, 23
```

All scenarios use:

``` math

m=25,
\qquad
n_i=80,
\qquad
N=2000,
```

``` math

\boldsymbol{\alpha}
=
(0.5,-0.5)^\top,
```

``` math

\lambda=0.5,
\qquad
\gamma=1.5,
\qquad
\tau^2=0.10.
```

A scenario can be generated directly with:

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

------------------------------------------------------------------------

# Spatial utilities

## Rook adjacency

``` r

coords <- make_grid_coords(
  5,
  5
)

W <- rook_adjacency(
  coords
)
```

------------------------------------------------------------------------

## ICAR precision matrix

``` r

C <- icar_precision(
  W
)
```

------------------------------------------------------------------------

## Pairwise spatial distances

``` r

D <- precompute_distances(
  coords
)
```

------------------------------------------------------------------------

# Interpretation of clustered and frailty effects

BSCSM deliberately separates two forms of geographic heterogeneity.

The clustered coefficient

``` math

\beta_{k(i)}
```

describes spatial heterogeneity in the association between the selected
covariate and survival.

The ICAR frailty

``` math

v_i
```

captures residual spatial variation in survival risk after accounting
for measured covariates and the clustered covariate effect.

These should not be interpreted as interchangeable spatial terms.

A location may have:

- a positive clustered covariate coefficient but a negative residual
  frailty;
- a negative clustered coefficient but a positive residual frailty;
- similar total linear predictors arising from very different
  decompositions.

This decomposition is one of the principal interpretive features of
BSCSM.

------------------------------------------------------------------------

# Why marginal and representative summaries differ

Suppose the posterior assigns appreciable probability to several values
of \$\`K\`\$ and several competing spatial partitions.

Marginal inference averages across these possibilities and therefore
reflects full clustering uncertainty.

Representative-partition inference first selects a particular clustering
structure and then conditions on it.

Consequently:

- marginal intervals usually represent the more complete inferential
  uncertainty;
- fixed-partition intervals may be narrower;
- representative-partition summaries are useful for maps, cluster
  descriptions, and interpretable geographic reporting;
- conditional intervals should not be presented as if they integrated
  over clustering uncertainty.

The package therefore makes this distinction explicit in
[`summary()`](https://rdrr.io/r/base/summary.html),
[`coef()`](https://rdrr.io/r/stats/coef.html), and plotting functions.

------------------------------------------------------------------------

# Example analysis workflow

A complete simulation-analysis workflow can be organized as follows.

``` r

library(BSCSM)
library(survival)

# ------------------------------------------------------------
# 1. Create spatial structure
# ------------------------------------------------------------

coords <- make_grid_coords(
  5,
  5
)

W <- rook_adjacency(
  coords
)

# ------------------------------------------------------------
# 2. Simulate data
# ------------------------------------------------------------

sim <- simulate_bscsm(
  n_per_area = 80,
  adjacency = W,
  coords = coords,
  centers = c(3, 13, 23),
  beta = c(-1, 1, 2),
  seed = 2026
)

# ------------------------------------------------------------
# 3. Prepare sampler input
# ------------------------------------------------------------

dat <- sim$data

bscsm_dat <- prepare_bscsm_data(
  time = dat$time,
  event = dat$event,
  x = dat$x,
  Z = as.matrix(
    dat[, c("z1", "z2")]
  ),
  location = dat$location,
  W = sim$adjacency,
  coords = coords
)

# ------------------------------------------------------------
# 4. Fit the model
# ------------------------------------------------------------

fit <- fit_bscsm(
  data = bscsm_dat,
  n_iter = 5000,
  burn = 2500,
  thin = 5,
  n_chains = 3,
  parallel_chains = 3,
  seed = 2026
)

# ------------------------------------------------------------
# 5. Marginal inference
# ------------------------------------------------------------

summary(
  fit,
  partition = "marginal"
)

# ------------------------------------------------------------
# 6. Representative-partition inference
# ------------------------------------------------------------

summary(
  fit,
  partition = "representative",
  representative_method = "dahl"
)

# ------------------------------------------------------------
# 7. Diagnostics
# ------------------------------------------------------------

plot(
  fit,
  type = "trace",
  parameter = "loglik"
)

plot(
  fit,
  type = "K"
)

plot(
  fit,
  type = "swap"
)

# ------------------------------------------------------------
# 8. Compare estimates with simulation truth
# ------------------------------------------------------------

marginal <-
  posterior_location_effects(
    fit
  )

comparison <- data.frame(
  location =
    marginal$location,
  true_beta =
    sim$truth$beta_location,
  posterior_median =
    marginal$median,
  lower =
    marginal$lower,
  upper =
    marginal$upper
)

comparison
```

------------------------------------------------------------------------

# Package organization

The package source is organized approximately as:

``` text
BSCSM/
├── R/
│   ├── adjacency.R
│   ├── coef.R
│   ├── diagnostics.R
│   ├── fit-bscsm.R
│   ├── initialization.R
│   ├── loglikelihood.R
│   ├── mcmc-updates.R
│   ├── multichain.R
│   ├── parallel-tempering.R
│   ├── plot.R
│   ├── posterior-partition.R
│   ├── predict.R
│   ├── priors.R
│   ├── rjmcmc-moves.R
│   ├── simulation.R
│   ├── summary.R
│   └── utils.R
│
├── data/
│   └── bscsm_example.rda
│
├── data-raw/
│   └── bscsm_example.R
│
├── tests/
│   └── testthat/
│
├── man/
│
├── DESCRIPTION
├── NAMESPACE
├── README.Rmd
└── README.md
```

------------------------------------------------------------------------

# Testing

The package uses `testthat`.

Run the unit tests with:

``` r

devtools::test()
```

For a full package check:

``` r

devtools::check()
```

The test suite includes checks for:

- adjacency construction;
- ICAR precision matrices;
- input validation;
- Weibull log-likelihood calculations;
- initialization;
- MCMC parameter updates;
- RJMCMC birth, death, and shift moves;
- parallel tempering;
- simulation;
- model fitting;
- posterior summaries;
- prediction;
- marginal versus representative-partition inference.

------------------------------------------------------------------------

# Development

After modifying roxygen documentation:

``` r

devtools::document()
```

After changing packaged data:

``` r

source(
  "data-raw/bscsm_example.R"
)

devtools::document()
```

Rebuild the README with:

``` r

rmarkdown::render(
  "README.Rmd"
)
```

or, if `devtools` is available:

``` r

devtools::build_readme()
```

------------------------------------------------------------------------

# Data availability

The package does not distribute SEER patient-level data.

The real-data analysis motivating BSCSM uses restricted cancer-registry
information subject to applicable data-use requirements. To avoid
licensing, privacy, and redistribution concerns, only fully simulated
example data are included in the package.

The included `bscsm_example` dataset is generated entirely by
[`simulate_bscsm()`](https://junpeea.github.io/BSCSM/reference/simulate_bscsm.md)
and contains no patient information.

------------------------------------------------------------------------

------------------------------------------------------------------------

# Authors

**Yoonbae Jun**  
School of Public Health  
University of Nevada, Reno  
Reno, Nevada, USA

**Chae Young Lim**  
Department of Statistics  
Seoul National University  
Seoul, Republic of Korea

------------------------------------------------------------------------

# License

See the package `DESCRIPTION` and `LICENSE` files for licensing
information.

------------------------------------------------------------------------

# Reporting issues

Bug reports, feature requests, and reproducible examples can be
submitted through the GitHub issue tracker:

``` text
https://github.com/junpeea/BSCSM/issues
```
