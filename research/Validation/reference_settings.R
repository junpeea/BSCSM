# ============================================================
# BSCSM reference-implementation validation settings
#
# Purpose:
#   Define a single source of truth for validation settings
#   shared by the frozen manuscript implementation and the
#   public BSCSM package implementation.
#
# This file should be sourced by:
#   validate_reference_implementation.R
#
# IMPORTANT:
#   Do not maintain separate MCMC settings in the reference
#   and package validation runs.
# ============================================================


# ------------------------------------------------------------
# 1. Validation metadata
# ------------------------------------------------------------

validation_name <- "BSCSM reference implementation validation"

validation_version <- "1.0"

validation_date <- as.character(Sys.Date())


# ------------------------------------------------------------
# 2. Directory structure
# ------------------------------------------------------------

validation_dir <- file.path(
  "research",
  "validation"
)

reference_dir <- file.path(
  validation_dir,
  "reference"
)

output_dir <- file.path(
  validation_dir,
  "output"
)

dir.create(
  reference_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# ------------------------------------------------------------
# 3. Reference files
# ------------------------------------------------------------

reference_files <- list(

  # Frozen data used by both implementations
  data = file.path(
    reference_dir,
    "validation_data.rds"
  ),

  # Frozen initial state
  initialization = file.path(
    reference_dir,
    "initialization.rds"
  ),

  # Saved output from the original manuscript implementation
  fit = file.path(
    reference_dir,
    "reference_fit.rds"
  ),

  # Optional metadata describing the reference run
  metadata = file.path(
    reference_dir,
    "reference_metadata.rds"
  )
)


# ------------------------------------------------------------
# 4. Validation seeds
# ------------------------------------------------------------

# Primary matched-seed validation.
validation_seed <- 2026L

# Optional repeated validation seeds for statistical
# equivalence checks.
validation_seeds <- c(
  101L,
  202L,
  303L,
  404L,
  505L
)


# ------------------------------------------------------------
# 5. MCMC settings
# ------------------------------------------------------------

validation_mcmc <- list(

  n_iter = 5000L,

  burn = 2500L,

  thin = 5L,

  n_chains = 3L,

  parallel_chains = 3L,

  K_init = 3L,

  K_max = 5L,

  temperatures = c(
    1,
    1.5,
    2,
    3,
    4,
    5,
    7,
    10,
    15,
    20
  ),

  swap_every = 15L,

  seed = validation_seed
)


# ------------------------------------------------------------
# 6. Manuscript simulation settings
# ------------------------------------------------------------

manuscript_simulation <- list(

  nx = 5L,

  ny = 5L,

  m = 25L,

  n_per_area = 80L,

  alpha = c(
    0.5,
    -0.5
  ),

  lambda = 0.5,

  gamma = 1.5,

  tau2 = 0.10
)


# ------------------------------------------------------------
# 7. Manuscript scenarios
# ------------------------------------------------------------

manuscript_scenarios <- list(

  scenario_1 = list(
    K = 1L,
    centers = 13L,
    beta = 1
  ),

  scenario_2 = list(
    K = 2L,
    centers = c(
      3L,
      23L
    ),
    beta = c(
      -1,
      1
    )
  ),

  scenario_3 = list(
    K = 3L,
    centers = c(
      3L,
      13L,
      23L
    ),
    beta = c(
      -1,
      1,
      2
    )
  )
)


# ------------------------------------------------------------
# 8. Deterministic tolerances
# ------------------------------------------------------------

deterministic_tolerance <- list(

  numeric = 1e-10,

  loglik = 1e-8,

  matrix = 1e-10
)


# ------------------------------------------------------------
# 9. Statistical validation tolerances
# ------------------------------------------------------------
#
# These are initial engineering tolerances.
#
# They should be reviewed after empirical Monte Carlo
# variability has been quantified from repeated runs.
#
# MCSE-based comparisons are preferable whenever possible.
# ------------------------------------------------------------

validation_tolerances <- list(

  # Maximum absolute difference in posterior P(K)
  pK_max_abs = 0.05,

  # RMSE between marginal location-specific posterior means
  beta_mean_rmse = 0.05,

  # Maximum absolute difference between global coefficient
  # posterior means
  alpha_mean_max_abs = 0.05,

  # Minimum correlation between posterior mean frailties
  frailty_correlation_min = 0.95,

  # RMSE between posterior mean frailties
  frailty_rmse = 0.10,

  # Maximum absolute difference in MCMC acceptance rates
  acceptance_max_abs = 0.10,

  # Maximum absolute difference in adjacent-temperature
  # swap acceptance rates
  swap_max_abs = 0.10,

  # Relative differences for predictive criteria
  lppd_relative = 0.005,

  lpml_relative = 0.005,

  # Generic posterior scalar comparison
  scalar_mean_max_abs = 0.05,

  scalar_median_max_abs = 0.05
)


# ------------------------------------------------------------
# 10. MCSE validation settings
# ------------------------------------------------------------

mcse_settings <- list(

  # Difference in posterior means divided by combined MCSE.
  max_standardized_difference = 3,

  # Minimum ESS required before trusting an MCSE comparison.
  min_ess = 100
)


# ------------------------------------------------------------
# 11. Quantiles used throughout validation
# ------------------------------------------------------------

validation_probs <- c(
  0.025,
  0.50,
  0.975
)


# ------------------------------------------------------------
# 12. Output files
# ------------------------------------------------------------

validation_output_files <- list(

  validation_rds = file.path(
    output_dir,
    "reference_validation.rds"
  ),

  summary_csv = file.path(
    output_dir,
    "validation_summary.csv"
  ),

  K_csv = file.path(
    output_dir,
    "posterior_K_comparison.csv"
  ),

  beta_csv = file.path(
    output_dir,
    "beta_comparison.csv"
  ),

  alpha_csv = file.path(
    output_dir,
    "alpha_comparison.csv"
  ),

  frailty_csv = file.path(
    output_dir,
    "frailty_comparison.csv"
  ),

  acceptance_csv = file.path(
    output_dir,
    "acceptance_comparison.csv"
  ),

  swap_csv = file.path(
    output_dir,
    "swap_comparison.csv"
  ),

  predictive_csv = file.path(
    output_dir,
    "predictive_comparison.csv"
  ),

  settings_rds = file.path(
    output_dir,
    "validation_settings.rds"
  ),

  session_info = file.path(
    output_dir,
    "sessionInfo.txt"
  )
)


# ------------------------------------------------------------
# 13. Save settings used for the validation
# ------------------------------------------------------------

validation_settings <- list(

  name = validation_name,

  version = validation_version,

  date = validation_date,

  seed = validation_seed,

  seeds = validation_seeds,

  mcmc = validation_mcmc,

  simulation = manuscript_simulation,

  scenarios = manuscript_scenarios,

  deterministic_tolerance =
    deterministic_tolerance,

  validation_tolerances =
    validation_tolerances,

  mcse = mcse_settings,

  probs = validation_probs
)

saveRDS(
  validation_settings,
  validation_output_files$settings_rds
)
