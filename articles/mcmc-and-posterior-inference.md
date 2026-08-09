# MCMC and Posterior Inference in BSCSM

## Overview

BSCSM uses trans-dimensional Bayesian computation because both the
number of spatial clusters and the spatial partition are unknown.

This vignette focuses on the computational and inferential structure
underlying the package:

- the posterior state;
- reversible-jump MCMC;
- birth, death, and shift moves;
- parallel tempering;
- multiple independent chains;
- posterior similarity matrices;
- uncertainty in the number of occupied clusters;
- Dahl and spectral representative partitions;
- label-invariant partition matching;
- marginal and partition-conditioned posterior inference;
- convergence diagnostics.

The purpose is not only to describe implementation details, but also to
make explicit which posterior quantities are being summarized.

## 1. Posterior state

For a BSCSM model, a posterior state can be written schematically as

``` math
\Theta
=
\left\{
K,
\mathcal P,
\boldsymbol\beta,
\boldsymbol\alpha,
\mathbf v,
\lambda,
\gamma,
\tau^2,
\tau_\beta
\right\},
```

where:

- $`K`$ is the number of latent spatial clusters;
- $`\mathcal P`$ is the spatial partition;
- $`\boldsymbol\beta=(\beta_1,\ldots,\beta_K)`$ contains
  cluster-specific coefficients;
- $`\boldsymbol\alpha`$ contains global regression coefficients;
- $`\mathbf v=(v_1,\ldots,v_m)`$ contains ICAR frailties;
- $`\lambda`$ and $`\gamma`$ are Weibull baseline parameters;
- $`\tau^2`$ controls ICAR frailty variability;
- $`\tau_\beta`$ controls the prior scale of cluster-specific
  coefficients.

The important computational feature is that the dimension of
$`\boldsymbol\beta`$ changes when $`K`$ changes.

A fixed-dimensional MCMC algorithm is therefore not sufficient.

## 2. Reversible-jump MCMC

BSCSM uses reversible-jump Markov chain Monte Carlo (RJMCMC) to explore
models with different numbers of clusters.

The package implements three structural moves:

``` r

propose_birth()
propose_death()
propose_shift()
```

These functions are internal computational components rather than the
primary user interface.

### 2.1 Birth move

A birth move proposes

``` math
K \longrightarrow K+1.
```

Conceptually:

1.  select a new candidate center;
2.  add a cluster-specific coefficient;
3.  reassign locations according to the center rule;
4.  verify spatial contiguity;
5.  recompute affected posterior quantities;
6.  evaluate the RJMCMC acceptance probability;
7.  accept or reject.

### 2.2 Death move

A death move proposes

``` math
K \longrightarrow K-1.
```

Conceptually:

1.  select an existing center;
2.  remove that center and its coefficient;
3.  reconstruct the induced partition;
4.  verify spatial contiguity;
5.  evaluate the reverse birth/death proposal contribution;
6.  accept or reject.

### 2.3 Shift move

A shift move keeps the dimension fixed:

``` math
K \longrightarrow K.
```

An existing center is proposed to move to a neighboring spatial unit.

Because the number of available neighboring proposals may differ between
the old and new center locations, the implementation includes a Hastings
correction for asymmetric neighbor counts.

This is especially relevant near spatial boundaries.

## 3. Spatial contiguity

BSCSM is designed to produce geographically coherent clusters.

After a proposed structural move, each induced cluster is checked for
connectivity under the supplied adjacency graph.

A proposal producing a non-contiguous partition can be rejected before
the full posterior calculation is used.

This restriction distinguishes the latent clustering problem from an
unconstrained mixture model in which cluster labels need not respect
geography.

## 4. Fixed-dimensional MCMC updates

Conditional on the current spatial partition, the sampler updates
quantities such as:

``` r

update_beta()
update_alpha()
update_v()
update_lambda()
update_gamma()
update_tau2()
update_tau_beta()
```

These updates are organized separately from the RJMCMC structural moves.

The separation is useful conceptually:

- RJMCMC updates the dimension and clustering structure;
- fixed-dimensional MCMC updates model parameters conditional on the
  current structure.

## 5. Cached likelihood contributions

The implementation maintains district/location-specific log-likelihood
contributions.

For area $`i`$,

``` math
\ell_i(\Theta)
```

is computed separately, and the full log likelihood is

``` math
\ell(\Theta)
=
\sum_{i=1}^m
\ell_i(\Theta).
```

This enables structural and coefficient updates to recompute only
affected location-level likelihood contributions when possible.

The corresponding implementation uses:

``` r

district_loglik_contrib()
recompute_ll_cache()
```

This design reduces unnecessary repeated likelihood evaluation during
long trans-dimensional runs.

## 6. Parallel tempering

Spatial partition posteriors can be highly multimodal. Different
geographically coherent clusterings may be separated by low-posterior
regions, making local RJMCMC exploration difficult.

BSCSM therefore supports parallel tempering.

The default ladder is:

``` r

library(BSCSM)

bscsm_temperatures()
#>  [1]  1.0  1.5  2.0  3.0  4.0  5.0  7.0 10.0 15.0 20.0
```

The intended default is

``` math
T
=
\{1,1.5,2,3,4,5,7,10,15,20\}.
```

For temperature $`T`$,

``` math
\pi_T(\Theta)
\propto
\pi(\Theta\mid y)^{1/T}.
```

At $`T=1`$, the chain targets the desired posterior.

For $`T>1`$, the posterior is progressively flattened, making it easier
to move between separated modes.

## 7. Temperature swaps

Suppose adjacent temperature chains $`a`$ and $`b`$ currently contain
states $`\Theta_a`$ and $`\Theta_b`$.

A proposed swap has log acceptance ratio

``` math
\log r_{\mathrm{swap}}
=
\left(
\frac{1}{T_a}
-
\frac{1}{T_b}
\right)
\left[
\log\pi(\Theta_b\mid y)
-
\log\pi(\Theta_a\mid y)
\right].
```

The swap is accepted with probability

``` math
\min\{1,\exp(\log r_{\mathrm{swap}})\}.
```

The implementation attempts adjacent swaps periodically.

The current manuscript implementation uses a swap interval of 15
iterations.

``` r

fit <- fit_bscsm(
  data = bscsm_dat,
  temperatures = c(
    1, 1.5, 2, 3, 4,
    5, 7, 10, 15, 20
  ),
  swap_every = 15
)
```

Only draws from the $`T=1`$ chain are used for posterior inference.

## 8. Temperature chains versus independent chains

Two different uses of the word *chain* need to be distinguished.

### Temperature chains

Within one parallel-tempering run, several states evolve at different
temperatures.

For example:

``` text
T = 1
T = 1.5
T = 2
...
T = 20
```

Their purpose is posterior exploration.

### Independent MCMC chains

Separately initialized MCMC runs are used for convergence assessment.

For example:

``` r

n_chains = 3
```

with ten temperatures means conceptually:

``` text
3 independent MCMC runs
x
10 temperature levels per run
```

The temperature dimension improves exploration.

The independent-chain dimension supports convergence assessment.

They should not be interpreted as the same computational object.

## 9. Multiple-chain fitting

A multi-chain fit can be requested with:

``` r

fit <- fit_bscsm(
  data = bscsm_dat,
  n_iter = 5000,
  burn = 2500,
  thin = 5,
  n_chains = 3,
  parallel_chains = 3,
  temperatures = bscsm_temperatures(),
  swap_every = 15,
  seed = 2026
)
```

The package combines target-temperature draws while retaining
chain-level information for diagnostics.

``` r

fit$chains
fit$multichain_diagnostics
fit$acceptance_by_chain
fit$swap_by_chain
```

## 10. Label switching and partition-valued inference

Cluster labels are not scientifically meaningful.

For example,

``` math
(1,1,2,2,3)
```

and

``` math
(7,7,4,4,9)
```

represent exactly the same partition.

Therefore a quantity such as

``` r

mean(k_of_i)
```

has no useful clustering interpretation.

Posterior partition summaries must be invariant to label permutations.

## 11. Posterior similarity matrix

A central label-invariant object is the posterior similarity matrix
(PSM).

For locations $`i`$ and $`j`$,

``` math
S_{ij}
=
P\left\{
k_i=k_j
\mid y
\right\}.
```

With $`S`$ posterior draws,

``` math
\widehat S_{ij}
=
\frac{1}{S}
\sum_{s=1}^{S}
I\left\{
k_i^{(s)}
=
k_j^{(s)}
\right\}.
```

Compute it with:

``` r

S <- similarity_matrix(
  fit
)
```

The diagonal is one.

Off-diagonal values near one indicate strong posterior support that two
locations belong to the same cluster.

Values near zero indicate strong support for separation.

Values near 0.5 indicate clustering uncertainty.

## 12. Uncertainty in K

The posterior distribution of the number of clusters is another major
inferential quantity:

``` math
P(K=k\mid y).
```

However, BSCSM distinguishes between a nominal trans-dimensional state
variable and the number of clusters actually occupied by spatial
locations.

For posterior draw $`s`$,

``` math
K_{\mathrm{occupied}}^{(s)}
=
\left|
\left\{
k_i^{(s)}
:
i=1,\ldots,m
\right\}
\right|.
```

The package uses:

``` r

modal_occupied_K(
  fit
)
```

for the posterior modal occupied $`K`$.

This safeguards posterior summaries against possible inconsistencies
between a stored nominal model dimension and the clustering
configuration actually represented by `k_of_i`.

## 13. Representative partitions

A representative partition is useful when a single clustering
configuration is needed for mapping or interpretation.

BSCSM supports Dahl and spectral summaries.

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

### 13.1 Dahl least-squares partition

Let

``` math
A_{ij}^{(s)}
=
I\left\{
k_i^{(s)}=k_j^{(s)}
\right\}
```

denote the co-membership matrix for posterior draw $`s`$.

Dahl’s representative draw is

``` math
s^\star
=
\arg\min_s
\sum_{i,j}
\left(
A_{ij}^{(s)}
-
\widehat S_{ij}
\right)^2.
```

One advantage is that the selected partition corresponds to an actually
sampled posterior configuration.

### 13.2 Spectral partition

Alternatively, the posterior similarity matrix can be treated as a
similarity structure and partitioned using spectral clustering.

This may provide a useful summary, but the resulting partition need not
correspond exactly to one sampled MCMC state.

## 14. Conditioning on K before choosing a partition

Representative-partition inference should make the conditioning
structure explicit.

A common approach is:

1.  estimate the posterior modal occupied number of clusters
    $`\widehat K`$;
2.  retain posterior draws with occupied $`K=\widehat K`$;
3.  construct the posterior similarity matrix within those draws;
4.  choose a Dahl or spectral representative partition;
5.  retain draws matching that representative partition up to label
    permutation;
6.  summarize cluster-specific coefficients.

This is intentionally different from fully marginal posterior inference.

## 15. Matching partitions up to label permutation

Two partitions should be considered identical if they induce the same
pairwise co-membership relation.

The package uses:

``` r

same_partition(
  c(1, 1, 2, 2, 3),
  c(7, 7, 4, 4, 9)
)
```

which evaluates to `TRUE`.

Draws matching a representative partition can be identified with:

``` r

draws_matching_partition(
  fit,
  labels = representative_labels
)
```

This avoids errors caused by arbitrary numeric label switching.

## 16. Two different posterior estimands

One of the most important inferential distinctions in BSCSM is between
marginal and representative-partition inference.

### 16.1 Marginal location-specific inference

For location $`i`$,

``` math
p(\beta_i\mid y)
=
\sum_K
\sum_{\mathcal P}
p(
\beta_i
\mid K,\mathcal P,y
)
p(
K,\mathcal P
\mid y
).
```

This integrates over uncertainty in both $`K`$ and the partition.

In the package:

``` r

posterior_location_effects(
  fit
)

summary(
  fit,
  partition = "marginal"
)
```

This is the appropriate estimand when the scientific objective is the
overall posterior uncertainty in the effect at each location.

### 16.2 Representative-partition inference

A different estimand is:

``` math
p\left(
\beta_k
\mid
K=\widehat K,
\mathcal P=\widehat{\mathcal P},
y
\right).
```

In the package:

``` r

posterior_partition_effects(
  fit,
  method = "dahl"
)

summary(
  fit,
  partition = "representative",
  representative_method = "dahl"
)
```

This is useful when the scientific output requires an interpretable
cluster map and cluster-specific effect estimates.

However, it is conditional inference.

Its credible intervals do not incorporate the full uncertainty in
alternative values of $`K`$ or alternative partitions.

## 17. Posterior support for the representative partition

The package reports both:

``` math
P(
\mathcal P=\widehat{\mathcal P}
\mid y
)
```

and

``` math
P(
\mathcal P=\widehat{\mathcal P}
\mid
K=\widehat K,
y
).
```

These can be examined through:

``` r

pe <- posterior_partition_effects(
  fit,
  method = "dahl"
)

pe$partition_probability_unconditional
pe$partition_probability_given_K
pe$n_retained_draws
pe$n_draws_at_K
```

These quantities provide important context for how strongly the
posterior supports the representative configuration.

## 18. Why conditional intervals may be narrower

Suppose several competing partitions have non-negligible posterior
probability.

Marginal location-specific effects average over those configurations.

Their posterior variability therefore includes uncertainty arising from:

- regression parameters;
- cluster-specific coefficients;
- $`K`$;
- spatial partition membership.

Representative-partition summaries remove the last two sources by
conditioning on a specific $`K`$ and partition.

Consequently, their credible intervals may be appreciably narrower.

That narrowing is not necessarily evidence of a more precise
unconditional estimator. It is a direct consequence of conditioning on a
selected clustering structure.

## 19. Convergence diagnostics

Convergence assessment in trans-dimensional models is more nuanced than
checking only scalar parameters.

### 19.1 Scalar traces

Examples include:

``` r

plot(
  fit,
  type = "trace",
  parameter = "loglik"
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

### 19.2 Autocorrelation and ESS

``` r

plot(
  fit,
  type = "acf",
  parameter = "loglik"
)

bscsm_diagnostics(
  fit
)
```

### 19.3 Multiple-chain R-hat and ESS

``` r

fit$multichain_diagnostics
```

These diagnostics are useful for scalar parameters but do not completely
characterize convergence of the partition-valued posterior.

## 20. Diagnostics for partition exploration

Partition convergence should additionally consider:

- traces of occupied $`K`$;
- posterior distributions of $`K`$ across independent chains;
- birth/death/shift acceptance;
- posterior similarity matrices;
- stability of representative partitions;
- temperature-swap acceptance;
- consistency of location-level marginal effects across chains.

A trace of occupied $`K`$ can be examined with:

``` r

plot(
  fit,
  type = "trace",
  parameter = "K"
)
```

The posterior distribution is:

``` r

plot(
  fit,
  type = "K"
)
```

## 21. RJMCMC acceptance diagnostics

Move-specific acceptance rates can be inspected using:

``` r

bscsm_acceptance(
  fit
)
```

Relevant structural moves include:

``` text
birth
death
shift
```

Acceptance rates that are essentially zero may indicate poor
trans-dimensional exploration, although there is no single universally
optimal acceptance target for RJMCMC moves.

Their interpretation should be combined with traces of $`K`$, partition
summaries, and between-chain consistency.

## 22. Parallel-tempering diagnostics

Adjacent-temperature swap rates can be examined with:

``` r

bscsm_swap_diagnostics(
  fit
)

plot(
  fit,
  type = "swap"
)
```

If adjacent temperatures almost never exchange states, the temperature
ladder may be too widely spaced.

If exchanges occur adequately across the ladder, higher-temperature
chains can help transport alternative clustering configurations toward
the target chain.

## 23. Practical convergence workflow

For a substantive BSCSM analysis, a useful diagnostic sequence is:

1.  Examine scalar parameter traces.
2.  Examine $`\widehat R`$, bulk ESS, and tail ESS across independent
    chains.
3.  Inspect traces of occupied $`K`$.
4.  Compare posterior distributions of $`K`$ across chains.
5.  Inspect birth, death, and shift acceptance rates.
6.  Inspect parallel-tempering swap rates.
7.  Examine the posterior similarity matrix.
8.  Evaluate the stability of representative partitions.
9.  Compare marginal location-specific effects across chains if
    necessary.
10. Only then report cluster-specific or fixed-partition summaries.

## 24. Reproducibility and stored posterior objects

A fitted object stores target-temperature posterior draws such as:

``` r

fit$K
fit$centers
fit$k_of_i
fit$beta
fit$beta_loc
fit$alpha
fit$v
fit$lambda
fit$gamma
fit$tau2
fit$tau_beta
fit$loglik
```

This explicit storage makes it possible to reconstruct:

- occupied $`K`$;
- location-specific effects;
- posterior similarity matrices;
- representative partitions;
- marginal summaries;
- fixed-partition summaries.

## 25. Recommended reporting language

When presenting marginal summaries, language such as the following is
appropriate:

> Location-specific posterior effects were summarized marginally over
> uncertainty in both the number of clusters and the spatial partition.

When presenting representative-partition effects:

> For interpretability, cluster-specific effects were additionally
> summarized conditional on the posterior modal occupied number of
> clusters and the Dahl representative partition. These conditional
> intervals do not incorporate uncertainty across alternative clustering
> configurations.

Making this distinction explicit prevents conditional summaries from
being interpreted as though they represented total posterior
uncertainty.

## 26. Summary

The BSCSM computational strategy combines:

``` math
\text{RJMCMC}
+
\text{ICAR frailty updates}
+
\text{parallel tempering}
+
\text{multiple independent chains}
```

to explore a posterior distribution over both continuous parameters and
spatial partitions.

Posterior interpretation then requires label-invariant summaries:

``` math
\text{occupied }K
\rightarrow
\text{posterior similarity matrix}
\rightarrow
\text{representative partition if desired}.
```

Finally, BSCSM distinguishes two estimands:

``` math
\text{marginal inference}
```

which integrates over clustering uncertainty, and

``` math
\text{representative-partition inference}
```

which conditions on a selected clustering configuration.

That distinction is fundamental to interpreting BSCSM posterior
summaries correctly.
