BSCSM vignette files
====================

1. vignettes/introduction-to-bscsm.Rmd
   Applied methodological tutorial covering motivation, model specification,
   simulation, fitting, posterior K, representative partitions, clustered
   effects, frailties, plots, and basic diagnostics.

2. vignettes/mcmc-and-posterior-inference.Rmd
   Technical tutorial covering RJMCMC, parallel tempering, independent chains,
   PSMs, occupied K, representative partitions, label invariance, marginal
   versus fixed-partition inference, and convergence diagnostics.

Recommended DESCRIPTION entries:

Suggests:
    knitr,
    rmarkdown

VignetteBuilder: knitr
