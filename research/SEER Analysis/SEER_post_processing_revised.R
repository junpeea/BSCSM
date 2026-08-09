# ============================================================
# POST-PROCESSING SCRIPT
#
# New Mexico SEER lung cancer analysis:
# geographically varying age >= 75 mortality association
#
# Creates:
#
#   Table 1.
#   County-specific age >= 75 coefficients from BSCSM
#
#   Figure 1.
#   Posterior fixed-effect estimates from:
#     1. Bayesian non-spatial Weibull PH
#     2. Bayesian spatial CAR Weibull PH
#     3. BSCSM
#
# Important:
#   - Age >= 75 is excluded from Figure 1 because it is a
#     global coefficient in the first two models and a
#     county-specific coefficient in BSCSM.
#
#   - Figure 1 is presented on the hazard-ratio scale.
#
#   - Posterior medians and equal-tailed 95% credible
#     intervals are reported throughout.
# ============================================================

nonspatial_beta_override <- NULL
car_beta_override <- NULL

# ============================================================
# 2. General helper functions
# ============================================================

safe_numeric <- function(x) {
  suppressWarnings(
    as.numeric(
      as.character(x)
    )
  )
}


normalize_term_name <- function(x) {
  x %>%
    as.character() %>%
    str_replace_all("`", "") %>%
    str_replace_all("\\s+", "") %>%
    str_replace_all("\\.", "") %>%
    str_to_lower()
}


posterior_summary_vector <- function(
    draws,
    credible_level = 0.95
) {
  draws <- safe_numeric(draws)
  
  draws <- draws[
    is.finite(draws)
  ]
  
  if (length(draws) == 0L) {
    return(
      tibble(
        posterior_mean = NA_real_,
        posterior_sd = NA_real_,
        posterior_median = NA_real_,
        lower = NA_real_,
        upper = NA_real_,
        probability_positive = NA_real_
      )
    )
  }
  
  alpha <- 1 - credible_level
  
  tibble(
    posterior_mean =
      mean(draws),
    
    posterior_sd =
      stats::sd(draws),
    
    posterior_median =
      median(draws),
    
    lower =
      unname(
        quantile(
          draws,
          probs = alpha / 2,
          na.rm = TRUE
        )
      ),
    
    upper =
      unname(
        quantile(
          draws,
          probs = 1 - alpha / 2,
          na.rm = TRUE
        )
      ),
    
    probability_positive =
      mean(draws > 0)
  )
}


as_draw_matrix <- function(
    object,
    label,
    expected_n_parameters = NULL
) {
  if (is.null(object)) {
    stop(
      label,
      " is NULL."
    )
  }
  
  # ----------------------------------------------------------
  # Atomic vector
  # ----------------------------------------------------------
  
  if (
    is.atomic(object) &&
    is.null(dim(object))
  ) {
    values <- suppressWarnings(
      as.numeric(object)
    )
    
    if (
      !is.null(expected_n_parameters) &&
      expected_n_parameters > 0L &&
      length(values) %% expected_n_parameters == 0L
    ) {
      out <- matrix(
        values,
        ncol = expected_n_parameters,
        byrow = TRUE
      )
      
      storage.mode(out) <- "double"
      
      return(out)
    }
    
    out <- matrix(
      values,
      ncol = 1L
    )
    
    storage.mode(out) <- "double"
    
    return(out)
  }
  
  # ----------------------------------------------------------
  # Matrix or data frame
  # ----------------------------------------------------------
  
  if (
    is.matrix(object) ||
    is.data.frame(object)
  ) {
    out <- as.matrix(object)
    
    storage.mode(out) <- "double"
    
    if (!is.null(expected_n_parameters)) {
      # Desired final orientation:
      #
      #   rows    = posterior draws
      #   columns = regression coefficients
      
      if (
        ncol(out) == expected_n_parameters
      ) {
        # Already draws x parameters.
        return(out)
      }
      
      if (
        nrow(out) == expected_n_parameters
      ) {
        # Stored as parameters x draws.
        return(
          t(out)
        )
      }
      
      stop(
        paste0(
          label,
          " has dimensions ",
          paste(
            dim(out),
            collapse = " x "
          ),
          ", but neither dimension equals the expected ",
          "number of parameters (",
          expected_n_parameters,
          ")."
        )
      )
    }
    
    # If the expected number is unknown, assume that the
    # smaller dimension indexes coefficients.
    if (nrow(out) < ncol(out)) {
      out <- t(out)
    }
    
    return(out)
  }
  
  # ----------------------------------------------------------
  # List
  # ----------------------------------------------------------
  
  if (is.list(object)) {
    if (length(object) == 0L) {
      stop(
        label,
        " is an empty list."
      )
    }
    
    # List of numeric vectors, commonly one vector per draw.
    all_atomic <- all(
      vapply(
        object,
        function(x) {
          is.atomic(x) &&
            is.null(dim(x))
        },
        logical(1)
      )
    )
    
    if (all_atomic) {
      object_lengths <- lengths(object)
      
      if (
        length(
          unique(object_lengths)
        ) == 1L
      ) {
        out <- do.call(
          rbind,
          lapply(
            object,
            function(x) {
              suppressWarnings(
                as.numeric(x)
              )
            }
          )
        )
        
        storage.mode(out) <- "double"
        
        if (!is.null(expected_n_parameters)) {
          if (
            ncol(out) == expected_n_parameters
          ) {
            return(out)
          }
          
          if (
            nrow(out) == expected_n_parameters
          ) {
            return(
              t(out)
            )
          }
          
          if (
            length(out) %%
            expected_n_parameters == 0L
          ) {
            return(
              matrix(
                as.numeric(out),
                ncol =
                  expected_n_parameters,
                byrow = TRUE
              )
            )
          }
          
          stop(
            paste0(
              label,
              " could not be oriented to ",
              expected_n_parameters,
              " parameters. Its reconstructed dimensions are ",
              paste(
                dim(out),
                collapse = " x "
              ),
              "."
            )
          )
        }
        
        return(out)
      }
    }
    
    # List of matrices, commonly one matrix per MCMC chain.
    matrix_candidates <- lapply(
      object,
      function(x) {
        if (
          is.matrix(x) ||
          is.data.frame(x)
        ) {
          candidate <- as.matrix(x)
          storage.mode(candidate) <- "double"
          candidate
        } else {
          NULL
        }
      }
    )
    
    matrix_candidates <- Filter(
      Negate(is.null),
      matrix_candidates
    )
    
    if (length(matrix_candidates) > 0L) {
      matrix_candidates <- lapply(
        matrix_candidates,
        function(candidate) {
          if (!is.null(expected_n_parameters)) {
            if (
              ncol(candidate) ==
              expected_n_parameters
            ) {
              return(candidate)
            }
            
            if (
              nrow(candidate) ==
              expected_n_parameters
            ) {
              return(
                t(candidate)
              )
            }
            
            stop(
              paste0(
                "A chain-level component of ",
                label,
                " has dimensions ",
                paste(
                  dim(candidate),
                  collapse = " x "
                ),
                ", and neither dimension equals ",
                expected_n_parameters,
                "."
              )
            )
          }
          
          if (
            nrow(candidate) <
            ncol(candidate)
          ) {
            candidate <- t(candidate)
          }
          
          candidate
        }
      )
      
      column_counts <- vapply(
        matrix_candidates,
        ncol,
        integer(1)
      )
      
      if (
        length(
          unique(column_counts)
        ) != 1L
      ) {
        stop(
          "Chain-level coefficient matrices for ",
          label,
          " do not have the same number of columns."
        )
      }
      
      out <- do.call(
        rbind,
        matrix_candidates
      )
      
      storage.mode(out) <- "double"
      
      return(out)
    }
  }
  
  stop(
    "Could not standardize ",
    label,
    " as a posterior-draw matrix."
  )
}


find_component_recursive <- function(
    object,
    candidate_names,
    max_depth = 4L,
    current_depth = 0L,
    current_path = "fit"
) {
  if (
    current_depth > max_depth ||
    !is.list(object)
  ) {
    return(NULL)
  }
  
  object_names <- names(object)
  
  if (!is.null(object_names)) {
    normalized_object_names <-
      normalize_term_name(
        object_names
      )
    
    normalized_candidates <-
      normalize_term_name(
        candidate_names
      )
    
    for (candidate_index in seq_along(candidate_names)) {
      hit <- which(
        normalized_object_names ==
          normalized_candidates[candidate_index]
      )
      
      if (length(hit) > 0L) {
        selected_index <- hit[1L]
        
        return(
          list(
            object =
              object[[selected_index]],
            
            path =
              paste0(
                current_path,
                "$",
                object_names[selected_index]
              )
          )
        )
      }
    }
  }
  
  if (is.null(object_names)) {
    object_names <- as.character(
      seq_along(object)
    )
  }
  
  for (j in seq_along(object)) {
    child <- object[[j]]
    
    if (!is.list(child)) {
      next
    }
    
    result <- find_component_recursive(
      object = child,
      candidate_names = candidate_names,
      max_depth = max_depth,
      current_depth = current_depth + 1L,
      current_path = paste0(
        current_path,
        "$",
        object_names[j]
      )
    )
    
    if (!is.null(result)) {
      return(result)
    }
  }
  
  NULL
}


extract_posterior_coefficient_matrix <- function(
    fit,
    expected_terms,
    model_label,
    candidate_names,
    override = NULL
) {
  expected_terms <- as.character(
    expected_terms
  )
  
  expected_n_parameters <-
    length(expected_terms)
  
  if (!is.null(override)) {
    coefficient_object <- override
    extraction_path <- "manual override"
  } else {
    extracted <- find_component_recursive(
      object = fit,
      candidate_names = candidate_names,
      max_depth = 4L
    )
    
    if (is.null(extracted)) {
      stop(
        "Could not locate posterior coefficient draws for ",
        model_label,
        ".\n",
        "Candidate component names examined:\n",
        paste(
          candidate_names,
          collapse = ", "
        ),
        "\n\nTop-level fit components:\n",
        paste(
          names(fit),
          collapse = ", "
        ),
        "\n\nUse the corresponding manual override object at ",
        "the beginning of this script."
      )
    }
    
    coefficient_object <- extracted$object
    extraction_path <- extracted$path
  }
  
  coefficient_matrix <- as_draw_matrix(
    object = coefficient_object,
    label = paste0(
      model_label,
      " coefficient draws from ",
      extraction_path
    ),
    expected_n_parameters =
      expected_n_parameters
  )
  
  if (
    ncol(coefficient_matrix) !=
    expected_n_parameters
  ) {
    stop(
      model_label,
      " posterior coefficient matrix has ",
      ncol(coefficient_matrix),
      " columns, but ",
      expected_n_parameters,
      " coefficients were expected.\n",
      "Expected terms:\n",
      paste(
        expected_terms,
        collapse = ", "
      ),
      "\nExtracted component:\n",
      extraction_path,
      "\nMatrix dimensions:\n",
      paste(
        dim(coefficient_matrix),
        collapse = " x "
      )
    )
  }
  
  matrix_column_names <-
    colnames(coefficient_matrix)
  
  # If posterior matrix already has usable term names,
  # reorder it to match the expected model-matrix terms.
  if (
    !is.null(matrix_column_names) &&
    all(
      nzchar(
        matrix_column_names
      )
    )
  ) {
    normalized_observed <-
      normalize_term_name(
        matrix_column_names
      )
    
    normalized_expected <-
      normalize_term_name(
        expected_terms
      )
    
    matched_indices <- match(
      normalized_expected,
      normalized_observed
    )
    
    if (!anyNA(matched_indices)) {
      coefficient_matrix <-
        coefficient_matrix[
          ,
          matched_indices,
          drop = FALSE
        ]
    }
  }
  
  colnames(coefficient_matrix) <-
    expected_terms
  
  attr(
    coefficient_matrix,
    "extraction_path"
  ) <- extraction_path
  
  coefficient_matrix
}


summarize_coefficient_matrix <- function(
    coefficient_matrix,
    model_name,
    credible_level = 0.95
) {
  map_dfr(
    seq_len(
      ncol(coefficient_matrix)
    ),
    function(j) {
      posterior_summary_vector(
        coefficient_matrix[, j],
        credible_level =
          credible_level
      ) %>%
        mutate(
          model = model_name,
          term =
            colnames(
              coefficient_matrix
            )[j],
          .before = 1
        )
    }
  ) %>%
    mutate(
      hazard_ratio_mean =
        exp(
          posterior_mean
        ),
      
      hazard_ratio_median =
        exp(
          posterior_median
        ),
      
      hazard_ratio_lower =
        exp(lower),
      
      hazard_ratio_upper =
        exp(upper)
    )
}


format_number <- function(
    x,
    digits = 3
) {
  ifelse(
    is.finite(x),
    formatC(
      x,
      format = "f",
      digits = digits
    ),
    ""
  )
}


format_interval <- function(
    lower,
    upper,
    digits = 3
) {
  ifelse(
    is.finite(lower) &
      is.finite(upper),
    paste0(
      "(",
      format_number(
        lower,
        digits
      ),
      ", ",
      format_number(
        upper,
        digits
      ),
      ")"
    ),
    ""
  )
}


escape_latex <- function(x) {
  x <- as.character(x)
  
  x <- str_replace_all(
    x,
    fixed("\\"),
    "\\textbackslash{}"
  )
  
  x <- str_replace_all(
    x,
    fixed("&"),
    "\\&"
  )
  
  x <- str_replace_all(
    x,
    fixed("%"),
    "\\%"
  )
  
  x <- str_replace_all(
    x,
    fixed("$"),
    "\\$"
  )
  
  x <- str_replace_all(
    x,
    fixed("#"),
    "\\#"
  )
  
  x <- str_replace_all(
    x,
    fixed("_"),
    "\\_"
  )
  
  x
}


write_simple_latex_table <- function(
    table_data,
    filename,
    caption,
    label,
    column_alignment = NULL
) {
  if (is.null(column_alignment)) {
    column_alignment <- paste0(
      "l",
      paste0(
        rep(
          "c",
          ncol(table_data) - 1L
        ),
        collapse = ""
      )
    )
  }
  
  header_line <- paste(
    escape_latex(
      names(table_data)
    ),
    collapse = " & "
  )
  
  body_lines <- apply(
    table_data,
    1,
    function(row) {
      paste0(
        paste(
          escape_latex(row),
          collapse = " & "
        ),
        " \\\\"
      )
    }
  )
  
  latex_lines <- c(
    "\\begin{table}[ht!]",
    "\\centering",
    paste0(
      "\\caption{",
      caption,
      "}"
    ),
    paste0(
      "\\label{",
      label,
      "}"
    ),
    "\\small",
    "\\resizebox{\\textwidth}{!}{%",
    paste0(
      "\\begin{tabular}{",
      column_alignment,
      "}"
    ),
    "\\hline",
    paste0(
      header_line,
      " \\\\"
    ),
    "\\hline",
    body_lines,
    "\\hline",
    "\\end{tabular}%",
    "}",
    "\\end{table}"
  )
  
  writeLines(
    latex_lines,
    con = filename
  )
}



# ============================================================
# 3. Reconstruct the common fixed-effect design matrices
# ============================================================

# Construct the design matrix corresponding to the two
# survregbayes models.
#
# model.matrix() creates an intercept column, but the
# survregbayes posterior beta object does not contain a
# regression intercept. Therefore, remove "(Intercept)"
# before matching terms to posterior coefficient draws.

benchmark_design_full <- model.matrix(
  ~
    age_ind +
    sex +
    race +
    stage +
    diagnosis_year +
    radiation_yes +
    surgery_yes,
  data = dat
)

benchmark_terms_all <- setdiff(
  colnames(
    benchmark_design_full
  ),
  "(Intercept)"
)

cat(
  "\nExpected survregbayes regression coefficients:\n"
)

print(
  benchmark_terms_all
)

cat(
  "\nNumber of expected survregbayes coefficients: ",
  length(
    benchmark_terms_all
  ),
  "\n",
  sep = ""
)

# Terms shared across all three models for Figure 1.
#
# age_ind is excluded because:
#
#   - non-spatial Weibull: one global coefficient
#   - spatial CAR Weibull: one global coefficient
#   - BSCSM: county-specific varying coefficient

figure_terms <- benchmark_terms_all[
  benchmark_terms_all != "age_ind"
]

# Construct the BSCSM fixed-effect design matrix.
#
# age_ind is omitted because it is the county-specific
# varying coefficient x.

bscsm_design_full <- model.matrix(
  ~
    sex +
    race +
    stage +
    diagnosis_year +
    radiation_yes +
    surgery_yes,
  data = dat_bscsm
)

bscsm_terms <- setdiff(
  colnames(
    bscsm_design_full
  ),
  "(Intercept)"
)

cat(
  "\nExpected BSCSM fixed-effect coefficients:\n"
)

print(
  bscsm_terms
)

cat(
  "\nNumber of expected BSCSM fixed-effect coefficients: ",
  length(
    bscsm_terms
  ),
  "\n",
  sep = ""
)

# Confirm that the common fixed-effect terms agree.

if (!identical(
  figure_terms,
  bscsm_terms
)) {
  normalized_figure_terms <-
    normalize_term_name(
      figure_terms
    )
  
  normalized_bscsm_terms <-
    normalize_term_name(
      bscsm_terms
    )
  
  if (!setequal(
    normalized_figure_terms,
    normalized_bscsm_terms
  )) {
    stop(
      paste0(
        "The benchmark-model and BSCSM fixed-effect terms ",
        "do not match.\n\n",
        "Benchmark terms:\n",
        paste(
          figure_terms,
          collapse = ", "
        ),
        "\n\nBSCSM terms:\n",
        paste(
          bscsm_terms,
          collapse = ", "
        )
      )
    )
  }
}

# ============================================================
# 4. Extract posterior coefficient draws
# ============================================================

survregbayes_beta_candidates <- c(
  "beta",
  "beta_draws",
  "beta.samples",
  "beta_samples",
  "betas",
  "Beta",
  "beta.save",
  "beta_save",
  "coef",
  "coefficients"
)

bscsm_gamma_candidates <- c(
  "gamma",
  "gamma_draws",
  "gamma.samples",
  "gamma_samples",
  "gammas",
  "Gamma",
  "gamma.save",
  "gamma_save"
)


# ------------------------------------------------------------
# 4.1 Inspect the benchmark posterior structures
# ------------------------------------------------------------

cat(
  "\nNon-spatial fit$beta structure:\n"
)

if (
  is.list(fit_bayes_weibull) &&
  "beta" %in% names(fit_bayes_weibull)
) {
  print(
    dim(
      fit_bayes_weibull$beta
    )
  )
}

cat(
  "\nSpatial CAR fit$beta structure:\n"
)

if (
  is.list(fit_car_weibull) &&
  "beta" %in% names(fit_car_weibull)
) {
  print(
    dim(
      fit_car_weibull$beta
    )
  )
}


# ------------------------------------------------------------
# 4.2 Non-spatial Weibull posterior coefficients
# ------------------------------------------------------------

nonspatial_beta_draws <-
  extract_posterior_coefficient_matrix(
    fit =
      fit_bayes_weibull,
    
    expected_terms =
      benchmark_terms_all,
    
    model_label =
      "Bayesian non-spatial Weibull PH model",
    
    candidate_names =
      survregbayes_beta_candidates,
    
    override =
      nonspatial_beta_override
  )

cat(
  "\nStandardized non-spatial coefficient dimensions:\n"
)

print(
  dim(
    nonspatial_beta_draws
  )
)


# ------------------------------------------------------------
# 4.3 Spatial CAR Weibull posterior coefficients
# ------------------------------------------------------------

car_beta_draws <-
  extract_posterior_coefficient_matrix(
    fit =
      fit_car_weibull,
    
    expected_terms =
      benchmark_terms_all,
    
    model_label =
      "Bayesian spatial CAR Weibull PH model",
    
    candidate_names =
      survregbayes_beta_candidates,
    
    override =
      car_beta_override
  )

cat(
  "\nStandardized spatial CAR coefficient dimensions:\n"
)

print(
  dim(
    car_beta_draws
  )
)


# ------------------------------------------------------------
# 4.4 BSCSM posterior fixed-effect coefficients
# ------------------------------------------------------------

bscsm_alpha_draws <- fit_bscsm_nm$alpha

colnames(bscsm_alpha_draws) <- bscsm_terms


# ------------------------------------------------------------
# 4.5 Final validation
# ------------------------------------------------------------

expected_dimensions <- tibble(
  model = c(
    "Non-spatial Weibull",
    "Spatial CAR Weibull",
    "BSCSM"
  ),
  
  posterior_draws = c(
    nrow(
      nonspatial_beta_draws
    ),
    nrow(
      car_beta_draws
    ),
    nrow(
      bscsm_alpha_draws
    )
  ),
  
  coefficients = c(
    ncol(
      nonspatial_beta_draws
    ),
    ncol(
      car_beta_draws
    ),
    ncol(
      bscsm_alpha_draws
    )
  ),
  
  expected_coefficients = c(
    length(
      benchmark_terms_all
    ),
    length(
      benchmark_terms_all
    ),
    length(
      bscsm_terms
    )
  )
)

print(
  expected_dimensions,
  n = Inf
)

if (
  any(
    expected_dimensions$coefficients !=
    expected_dimensions$expected_coefficients
  )
) {
  stop(
    "At least one posterior coefficient matrix does not ",
    "have the expected number of coefficients."
  )
}


# ============================================================
# 5. Summarize posterior coefficients from the three models
# ============================================================

nonspatial_summary <-
  summarize_coefficient_matrix(
    coefficient_matrix =
      nonspatial_beta_draws,
    model_name =
      "Non-spatial Weibull",
    credible_level =
      credible_level
  )

car_summary <-
  summarize_coefficient_matrix(
    coefficient_matrix =
      car_beta_draws,
    model_name =
      "Spatial CAR Weibull",
    credible_level =
      credible_level
  )

bscsm_fixed_summary <-
  summarize_coefficient_matrix(
    coefficient_matrix =
      bscsm_alpha_draws,
    model_name =
      "BSCSM",
    credible_level =
      credible_level
  )

all_model_coefficient_summary <-
  bind_rows(
    nonspatial_summary,
    car_summary,
    bscsm_fixed_summary
  )

write_csv(
  all_model_coefficient_summary,
  file.path(
     bscsm_outdir,
    "posterior_coefficient_summary_all_three_models.csv"
  )
)


# ============================================================
# 6. Construct Table 1:
#    county-specific BSCSM age >= 75 coefficients
# ============================================================

# Add county names from the NM shapefile.

county_name_key <- nm_shape %>%
  st_drop_geometry() %>%
  transmute(
    FIPS = as.integer(FIPS),
    
    county_name = case_when(
      "NAME" %in% names(nm_shape) ~
        as.character(NAME),
      
      "NAMELSAD" %in% names(nm_shape) ~
        as.character(NAMELSAD),
      
      TRUE ~
        paste0(
          "FIPS ",
          FIPS
        )
    )
  ) %>%
  distinct(
    FIPS,
    .keep_all = TRUE
  )

# Ensure the cluster variable is present exactly once.

table1_raw <- bscsm_beta_summary

if (!"bscsm_cluster" %in% names(table1_raw)) {
  table1_raw <- table1_raw %>%
    left_join(
      bscsm_cluster_map %>%
        select(
          county_id,
          FIPS,
          bscsm_cluster
        ),
      by = c(
        "county_id",
        "FIPS"
      )
    )
}

############################################################
# Construct county-specific BSCSM age >= 75 posterior means
############################################################

if (
  is.null(fit_bscsm_nm$beta_loc)
) {
  stop(
    "`fit_bscsm_nm$beta_loc` is missing. ",
    "County-specific BSCSM age >= 75 effects cannot be constructed."
  )
}

bscsm_beta_loc_draws <- as.matrix(
  fit_bscsm_nm$beta_loc
)

if (!is.numeric(bscsm_beta_loc_draws)) {
  stop(
    "`fit_bscsm_nm$beta_loc` could not be converted ",
    "to a numeric matrix."
  )
}

# Standardize to posterior draws x counties
if (
  ncol(bscsm_beta_loc_draws) == nrow(nm_counties)
) {
  
  # Already draws x counties
  bscsm_beta_loc_draws_standardized <-
    bscsm_beta_loc_draws
  
} else if (
  nrow(bscsm_beta_loc_draws) == nrow(nm_counties)
) {
  
  # Counties x draws, so transpose
  bscsm_beta_loc_draws_standardized <-
    t(bscsm_beta_loc_draws)
  
} else {
  
  stop(
    paste0(
      "The dimensions of `fit_bscsm_nm$beta_loc` do not ",
      "match the number of counties.\n",
      "beta_loc dimensions: ",
      paste(
        dim(bscsm_beta_loc_draws),
        collapse = " x "
      ),
      "\nNumber of counties: ",
      nrow(nm_counties)
    )
  )
}

beta_age75_mean <- colMeans(
  bscsm_beta_loc_draws_standardized,
  na.rm = TRUE
)

beta_age75_median <- apply(
  bscsm_beta_loc_draws_standardized,
  2L,
  stats::median,
  na.rm = TRUE
)

beta_age75_lower <- apply(
  bscsm_beta_loc_draws_standardized,
  2L,
  stats::quantile,
  probs = 0.025,
  na.rm = TRUE,
  names = FALSE
)

beta_age75_upper <- apply(
  bscsm_beta_loc_draws_standardized,
  2L,
  stats::quantile,
  probs = 0.975,
  na.rm = TRUE,
  names = FALSE
)

cat(
  "\nStandardized BSCSM beta_loc dimensions:\n"
)

print(
  dim(
    bscsm_beta_loc_draws_standardized
  )
)

cat(
  "\nCounty-specific posterior mean beta range:\n"
)

print(
  range(
    beta_age75_mean,
    na.rm = TRUE
  )
)

############################################################
# Transform county-specific age >= 75 coefficients to HRs
############################################################

# Posterior median and credible interval are transformation invariant
hazard_ratio_age75_median <- exp(
  beta_age75_median
)

hazard_ratio_age75_lower <- exp(
  beta_age75_lower
)

hazard_ratio_age75_upper <- exp(
  beta_age75_upper
)

# The posterior mean HR is not exp(posterior mean beta).
# Calculate it directly from the transformed posterior draws.
hazard_ratio_age75_mean <- colMeans(
  exp(
    bscsm_beta_loc_draws_standardized
  ),
  na.rm = TRUE
)

stopifnot(
  length(hazard_ratio_age75_mean) ==
    length(beta_age75_mean),
  length(hazard_ratio_age75_median) ==
    length(beta_age75_mean),
  length(hazard_ratio_age75_lower) ==
    length(beta_age75_mean),
  length(hazard_ratio_age75_upper) ==
    length(beta_age75_mean)
)

probability_beta_positive <- colMeans(
  bscsm_beta_loc_draws_standardized > 0,
  na.rm = TRUE
)

probability_beta_negative <- colMeans(
  bscsm_beta_loc_draws_standardized < 0,
  na.rm = TRUE
)

table1_numeric <- table1_raw %>%
  mutate(
    FIPS = as.integer(FIPS)
  ) %>%
  left_join(
    county_name_key,
    by = "FIPS"
  ) %>%
  mutate(
    county_name = if_else(
      is.na(county_name),
      paste0(
        "FIPS ",
        FIPS
      ),
      county_name
    )
  ) %>%
  transmute(
    county_id,
    FIPS,
    county_name,
    
    cluster =
      as.integer(
        bscsm_cluster
      ),
    
    posterior_mean_beta =
      beta_age75_mean,
    
    posterior_median_beta =
      beta_age75_median,
    
    beta_lower_95 =
      beta_age75_lower,
    
    beta_upper_95 =
      beta_age75_upper,
    
    posterior_median_hr =
      hazard_ratio_age75_median,
    
    hr_lower_95 =
      hazard_ratio_age75_lower,
    
    hr_upper_95 =
      hazard_ratio_age75_upper,
    
    probability_beta_positive =
      probability_beta_positive
  ) %>%
  arrange(
    cluster,
    county_name
  )

write_csv(
  table1_numeric,
  file.path(
     bscsm_outdir,
    "table1_county_specific_age75_bscsm_numeric.csv"
  )
)

# Publication-formatted version

table1_formatted <- table1_numeric %>%
  transmute(
    County =
      county_name,
    
    FIPS =
      sprintf(
        "%05d",
        FIPS
      ),
    
    Cluster =
      cluster,
    
    `Posterior median beta` =
      format_number(
        posterior_median_beta,
        digits = 3
      ),
    
    `95% CrI for beta` =
      format_interval(
        beta_lower_95,
        beta_upper_95,
        digits = 3
      ),
    
    `Posterior median HR` =
      format_number(
        posterior_median_hr,
        digits = 3
      ),
    
    `95% CrI for HR` =
      format_interval(
        hr_lower_95,
        hr_upper_95,
        digits = 3
      ),
    
    `P(beta > 0)` =
      format_number(
        probability_beta_positive,
        digits = 3
      )
  )

write_csv(
  table1_formatted,
  file.path(
     bscsm_outdir,
    "table1_county_specific_age75_bscsm_formatted.csv"
  )
)

write_simple_latex_table(
  table_data =
    table1_formatted,
  
  filename =
    file.path(
       bscsm_outdir,
      "table1_county_specific_age75_bscsm.tex"
    ),
  
  caption = paste0(
    "County-specific posterior estimates of the age ",
    "$\\geq 75$ mortality association from the Bayesian ",
    "spatial clustering survival model. Posterior medians ",
    "and equal-tailed 95\\% credible intervals are reported. ",
    "HR denotes hazard ratio."
  ),
  
  label =
    "tab:bscsm_age75_county_effects",
  
  column_alignment =
    "llcccccc"
)

cat(
  "\nTable 1: county-specific BSCSM age >= 75 results\n"
)

print(
  table1_formatted,
  n = Inf,
  width = Inf
)


# ============================================================
# 7. Optional cluster-specific summary table
# ============================================================

cluster_table_numeric <- table1_numeric %>%
  group_by(
    cluster
  ) %>%
  summarise(
    n_counties = n(),
    
    counties =
      paste(
        county_name,
        collapse = "; "
      ),
    
    median_of_county_beta_medians =
      median(
        posterior_median_beta,
        na.rm = TRUE
      ),
    
    minimum_county_beta_median =
      min(
        posterior_median_beta,
        na.rm = TRUE
      ),
    
    maximum_county_beta_median =
      max(
        posterior_median_beta,
        na.rm = TRUE
      ),
    
    median_of_county_hr_medians =
      median(
        posterior_median_hr,
        na.rm = TRUE
      ),
    
    minimum_county_hr_median =
      min(
        posterior_median_hr,
        na.rm = TRUE
      ),
    
    maximum_county_hr_median =
      max(
        posterior_median_hr,
        na.rm = TRUE
      ),
    
    median_probability_beta_positive =
      median(
        probability_beta_positive,
        na.rm = TRUE
      ),
    
    .groups = "drop"
  ) %>%
  arrange(cluster)

write_csv(
  cluster_table_numeric,
  file.path(
     bscsm_outdir,
    "supplement_cluster_specific_age75_bscsm_numeric.csv"
  )
)

cluster_table_formatted <- cluster_table_numeric %>%
  transmute(
    Cluster =
      cluster,
    
    `Number of counties` =
      n_counties,
    
    Counties =
      counties,
    
    `Median beta` =
      format_number(
        median_of_county_beta_medians,
        digits = 3
      ),
    
    `Range of county beta medians` =
      format_interval(
        minimum_county_beta_median,
        maximum_county_beta_median,
        digits = 3
      ),
    
    `Median HR` =
      format_number(
        median_of_county_hr_medians,
        digits = 3
      ),
    
    `Range of county HR medians` =
      format_interval(
        minimum_county_hr_median,
        maximum_county_hr_median,
        digits = 3
      ),
    
    `Median P(beta > 0)` =
      format_number(
        median_probability_beta_positive,
        digits = 3
      )
  )

write_csv(
  cluster_table_formatted,
  file.path(
     bscsm_outdir,
    "supplement_cluster_specific_age75_bscsm_formatted.csv"
  )
)


# ============================================================
# 8. Prepare the common fixed-effect results for Figure 1
# ============================================================

figure_data <- all_model_coefficient_summary %>%
  filter(
    term %in% figure_terms
  )

# Make sure all terms are present for all three models.

figure_completeness <- figure_data %>%
  count(
    term,
    model,
    name = "n_rows"
  ) %>%
  complete(
    term = figure_terms,
    model = c(
      "Non-spatial Weibull",
      "Spatial CAR Weibull",
      "BSCSM"
    ),
    fill = list(
      n_rows = 0L
    )
  )

incomplete_figure_terms <- figure_completeness %>%
  filter(
    n_rows != 1L
  )

if (nrow(incomplete_figure_terms) > 0L) {
  print(
    incomplete_figure_terms,
    n = Inf
  )
  
  stop(
    "Some fixed-effect terms were not represented exactly ",
    "once for each of the three models."
  )
}


# ============================================================
# 9. Create readable variable labels
# ============================================================

# Figure-label abbreviations:
#   API   = Asian or Pacific Islander
#   AI/AN = American Indian or Alaska Native
#   DE    = direct extension
#   LN    = lymph-node involvement
#   DCO   = death-certificate-only
#

make_term_label <- function(term) {
  
  # These terms must not appear under the latest reference coding.
  if (term %in% c(
    "raceWhite",
    "stageLocalized only"
  )) {
    stop(
      paste0(
        "Unexpected coefficient term `",
        term,
        "`. White and Localized only are reference ",
        "categories and therefore should not have ",
        "estimated coefficient rows."
      ),
      call. = FALSE
    )
  }
  
  case_when(
    term == "sexMale" ~
      "Male (ref: Female)",
    
    term == "radiation_yes" ~
      "Radiation received",
    
    term == "surgery_yes" ~
      "Surgery received",
    
    str_starts(
      term,
      "sex"
    ) ~
      paste0(
        str_remove(
          term,
          "^sex"
        ),
        " (ref: Female)"
      ),
    
    term ==
      "raceAmerican Indian/Alaska Native" ~
      "AI/AN (ref: White)",
    
    term ==
      "raceAsian or Pacific Islander" ~
      "API (ref: White)",
    
    term == "raceBlack" ~
      "Black (ref: White)",
    
    term == "raceUnknown" ~
      "Unknown race (ref: White)",
    
    str_starts(
      term,
      "race"
    ) ~
      paste0(
        str_remove(
          term,
          "^race"
        ),
        " (ref: White)"
      ),
    
    term ==
      "stageDistant site(s)/node(s) involved" ~
      "Distant (ref: Localized)",
    
    term ==
      "stageRegional by both direct extension and lymph node involvement" ~
      "Regional: DE + LN (ref: Localized)",
    
    term ==
      "stageRegional by direct extension only" ~
      "Regional: DE only (ref: Localized)",
    
    term ==
      "stageRegional lymph nodes involved only" ~
      "Regional: LN only (ref: Localized)",
    
    term ==
      "stageUnknown/unstaged/unspecified/DCO" ~
      "Unknown/unstaged/DCO (ref: Localized)",
    
    str_starts(
      term,
      "stage"
    ) ~
      paste0(
        str_remove(
          term,
          "^stage"
        ),
        " (ref: Localized)"
      ),
    
    str_starts(
      term,
      "diagnosis_year"
    ) ~
      paste0(
        "Diagnosis year ",
        str_remove(
          term,
          "^diagnosis_year"
        ),
        " (ref: 2010)"
      ),
    
    TRUE ~
      term
  )
}


make_term_group <- function(term) {
  case_when(
    str_starts(
      term,
      "sex"
    ) ~
      "Sex",
    
    str_starts(
      term,
      "race"
    ) ~
      "Race",
    
    str_starts(
      term,
      "stage"
    ) ~
      "Stage",
    
    str_starts(
      term,
      "diagnosis_year"
    ) ~
      "Diagnosis year",
    
    term == "radiation_yes" ~
      "Treatment",
    
    term == "surgery_yes" ~
      "Treatment",
    
    TRUE ~
      "Other"
  )
}


# Validate that the posterior terms reflect the latest
# reference categories before creating labels or figures.
forbidden_reference_terms <- c(
  "raceWhite",
  "stageLocalized only"
)

observed_forbidden_terms <- intersect(
  forbidden_reference_terms,
  unique(
    as.character(
      figure_data$term
    )
  )
)

if (length(observed_forbidden_terms) > 0L) {
  stop(
    paste0(
      "The posterior coefficient terms still reflect old ",
      "reference coding. These terms should not be estimated ",
      "when White and Localized only are references: ",
      paste(
        observed_forbidden_terms,
        collapse = ", "
      ),
      ". Recreate the design matrices and refit all three ",
      "models before rerunning post-processing."
    )
  )
}

required_new_reference_terms <- c(
  "raceAmerican Indian/Alaska Native",
  "stageDistant site(s)/node(s) involved"
)

missing_new_reference_terms <- setdiff(
  required_new_reference_terms,
  unique(
    as.character(
      figure_data$term
    )
  )
)

if (length(missing_new_reference_terms) > 0L) {
  stop(
    paste0(
      "Expected coefficient terms under the new reference ",
      "categories were not found: ",
      paste(
        missing_new_reference_terms,
        collapse = ", "
      ),
      ". Confirm that race was releveled to White and stage ",
      "was releveled to Localized only before model fitting."
    )
  )
}


figure_data <- figure_data %>%
  mutate(
    term_label =
      map_chr(
        term,
        make_term_label
      ),
    
    term_group =
      map_chr(
        term,
        make_term_group
      ),
    
    model = factor(
      model,
      levels = c(
        "Non-spatial Weibull",
        "Spatial CAR Weibull",
        "BSCSM"
      )
    )
  )


# ============================================================
# 10. Define the Figure 1 term order
# ============================================================

ordered_terms <- tibble(
  term = figure_terms
) %>%
  mutate(
    term_label =
      map_chr(
        term,
        make_term_label
      ),
    
    term_group =
      map_chr(
        term,
        make_term_group
      ),
    
    group_order = case_when(
      term_group == "Sex" ~ 1L,
      term_group == "Race" ~ 2L,
      term_group == "Stage" ~ 3L,
      term_group == "Treatment" ~ 4L,
      term_group == "Diagnosis year" ~ 5L,
      TRUE ~ 6L
    ),
    
    diagnosis_year_number =
      if_else(
        term_group == "Diagnosis year",
        suppressWarnings(
          as.integer(
            str_extract(
              term,
              "\\d{4}"
            )
          )
        ),
        NA_integer_
      )
  ) %>%
  arrange(
    group_order,
    diagnosis_year_number,
    term
  )

figure_term_levels <-
  rev(
    ordered_terms$term_label
  )

figure_data <- figure_data %>%
  mutate(
    term_label = factor(
      term_label,
      levels =
        figure_term_levels
    )
  )


# ============================================================
# 11. Save the numerical data used in Figure 1
# ============================================================

figure1_numeric_data <- figure_data %>%
  select(
    model,
    term,
    term_label,
    term_group,
    posterior_mean,
    posterior_sd,
    posterior_median,
    lower,
    upper,
    hazard_ratio_mean,
    hazard_ratio_median,
    hazard_ratio_lower,
    hazard_ratio_upper,
    probability_positive
  ) %>%
  arrange(
    term_label,
    model
  )

write_csv(
  figure1_numeric_data,
  file.path(
     bscsm_outdir,
    "figure1_fixed_effect_posterior_estimates.csv"
  )
)


# ============================================================
# 12. Construct Figure 1
#    Enlarged-font publication version
# ============================================================

# A slightly larger canvas is needed because the covariate
# labels and all other text elements have been enlarged.
figure_width  <- 15.0
figure_height <- 13.0

position_models <- position_dodge(
  width = 0.72
)

figure1 <- ggplot(
  figure_data,
  aes(
    x = hazard_ratio_median,
    y = term_label,
    shape = model,
    linetype = model,
    group = model
  )
) +
  geom_vline(
    xintercept = 1,
    linewidth = 0.85,
    linetype = "dashed"
  ) +
  geom_errorbarh(
    aes(
      xmin = hazard_ratio_lower,
      xmax = hazard_ratio_upper
    ),
    height = 0,
    linewidth = 1.00,
    position = position_models
  ) +
  geom_point(
    size = 4.1,
    stroke = 1.10,
    position = position_models
  ) +
  scale_x_log10(
    breaks = c(
      0.25,
      0.50,
      0.75,
      1.00,
      1.50,
      2.00,
      3.00,
      4.00
    ),
    labels = label_number(
      accuracy = 0.01
    ),
    expand = expansion(
      mult = c(0.06, 0.10)
    )
  ) +
  scale_shape_manual(
    values = c(
      "Non-spatial Weibull" = 16,
      "Spatial CAR Weibull" = 17,
      "BSCSM" = 15
    ),
    drop = FALSE
  ) +
  scale_linetype_manual(
    values = c(
      "Non-spatial Weibull" = "solid",
      "Spatial CAR Weibull" = "dashed",
      "BSCSM" = "dotted"
    ),
    drop = FALSE
  ) +
  coord_cartesian(
    clip = "off"
  ) +
  labs(
    x = "Posterior median hazard ratio",
    y = NULL,
    shape = NULL,
    linetype = NULL,
    
    title = paste0(
      "Posterior Fixed-Effect Estimates\n",
      "from Three Bayesian Survival Models"
    ),
    
    subtitle = paste0(
      "Points show posterior medians; horizontal lines show ",
      sprintf(
        "%.0f",
        100 * credible_level
      ),
      "% credible intervals."
    ),
    
    caption = paste0(
      "Dashed vertical line: hazard ratio = 1. ",
      "Reference groups are shown in parentheses."
    )
  ) +
  guides(
    shape = guide_legend(
      nrow = 1,
      byrow = TRUE,
      override.aes = list(
        linetype = c(
          "solid",
          "dashed",
          "dotted"
        ),
        size = 4.7,
        stroke = 1.15
      )
    ),
    linetype = "none"
  ) +
  theme_classic(
    base_size = 17
  ) +
  theme(
    # Main title
    plot.title = element_text(
      face = "bold",
      size = 25,
      lineheight = 1.05,
      hjust = 0,
      margin = margin(
        b = 10
      )
    ),
    
    # Description below title
    plot.subtitle = element_text(
      size = 16.5,
      lineheight = 1.18,
      hjust = 0,
      margin = margin(
        b = 14
      )
    ),
    
    # Footnote
    plot.caption = element_text(
      size = 14,
      lineheight = 1.15,
      hjust = 0,
      margin = margin(
        t = 13
      )
    ),
    
    # Horizontal-axis title
    axis.title.x = element_text(
      size = 18,
      face = "bold",
      margin = margin(
        t = 13
      )
    ),
    
    # Horizontal-axis numbers
    axis.text.x = element_text(
      size = 15
    ),
    
    # Covariate labels
    axis.text.y = element_text(
      size = 15,
      lineheight = 1.05,
      margin = margin(
        r = 10
      )
    ),
    
    # Axis tick marks
    axis.ticks = element_line(
      linewidth = 0.65
    ),
    
    axis.ticks.length = unit(
      0.18,
      "cm"
    ),
    
    # Legend
    legend.position = "top",
    legend.justification = "left",
    legend.box.just = "left",
    
    legend.text = element_text(
      size = 16
    ),
    
    legend.key.width = unit(
      1.55,
      "cm"
    ),
    
    legend.key.height = unit(
      0.75,
      "cm"
    ),
    
    legend.spacing.x = unit(
      0.25,
      "cm"
    ),
    
    legend.margin = margin(
      t = 0,
      r = 0,
      b = 10,
      l = 0
    ),
    
    # Horizontal reference grid
    panel.grid.major.y = element_line(
      linewidth = 0.38,
      linetype = "dotted"
    ),
    
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    
    # Extra room for larger text
    plot.margin = margin(
      t = 18,
      r = 30,
      b = 22,
      l = 22
    )
  )

print(
  figure1
)


# ------------------------------------------------------------
# Save enlarged-font Figure 1
# ------------------------------------------------------------

ggsave(
  filename = file.path(
    report_dir,
    "figure1_three_bayesian_models_fixed_effects.png"
  ),
  plot = figure1,
  width = figure_width,
  height = figure_height,
  units = "in",
  dpi = 300,
  bg = "white"
)

ggsave(
  filename = file.path(
    report_dir,
    "figure1_three_bayesian_models_fixed_effects.pdf"
  ),
  plot = figure1,
  width = figure_width,
  height = figure_height,
  units = "in",
  device = cairo_pdf,
  bg = "white"
)

# ============================================================
# 13. Optional version using log-hazard coefficients
# ============================================================

figure1_log_hazard <- ggplot(
  figure_data,
  aes(
    x = posterior_median,
    y = term_label,
    shape = model,
    linetype = model,
    group = model
  )
) +
  geom_vline(xintercept = 0, linewidth = 0.65, linetype = "dashed") +
  geom_errorbarh(
    aes(xmin = lower, xmax = upper),
    height = 0,
    linewidth = 0.80,
    position = position_models
  ) +
  geom_point(size = 3.2, stroke = 0.95, position = position_models) +
  scale_shape_manual(
    values = c(
      "Non-spatial Weibull" = 16,
      "Spatial CAR Weibull" = 17,
      "BSCSM" = 15
    ),
    drop = FALSE
  ) +
  scale_linetype_manual(
    values = c(
      "Non-spatial Weibull" = "solid",
      "Spatial CAR Weibull" = "dashed",
      "BSCSM" = "dotted"
    ),
    drop = FALSE
  ) +
  coord_cartesian(clip = "off") +
  labs(
    x = "Posterior median log-hazard coefficient",
    y = NULL,
    shape = NULL,
    linetype = NULL,
    title = "Posterior Fixed-Effect Coefficients
from Three Bayesian Survival Models",
    subtitle = paste0(
      "Points show posterior medians; horizontal lines show ",
      sprintf("%.0f", 100 * credible_level),
      "% credible intervals.
"
      
    ),
    caption = paste0(
      "Dashed vertical line: coefficient = 0. ",
      "Reference groups are shown in parentheses. ",
      "API = Asian or Pacific Islander; AI/AN = American Indian or Alaska Native; ",
      "DE = direct extension; LN = lymph-node involvement; DCO = death-certificate-only."
    )
  ) +
  guides(
    shape = guide_legend(
      nrow = 1,
      byrow = TRUE,
      override.aes = list(
        linetype = c("solid", "dashed", "dotted"),
        size = 3.6
      )
    ),
    linetype = "none"
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 19, lineheight = 1.05, hjust = 0, margin = margin(b = 7)),
    plot.subtitle = element_text(size = 12.5, lineheight = 1.18, hjust = 0, margin = margin(b = 10)),
    plot.caption = element_text(size = 10.5, lineheight = 1.15, hjust = 0, margin = margin(t = 10)),
    axis.title.x = element_text(size = 14, face = "bold", margin = margin(t = 10)),
    axis.text.x = element_text(size = 11.5),
    axis.text.y = element_text(size = 11.5, margin = margin(r = 7)),
    legend.position = "top",
    legend.justification = "left",
    legend.box.just = "left",
    legend.text = element_text(size = 12),
    legend.key.width = unit(1.25, "cm"),
    legend.spacing.x = unit(0.18, "cm"),
    legend.margin = margin(t = 0, r = 0, b = 6, l = 0),
    panel.grid.major.y = element_line(linewidth = 0.30, linetype = "dotted"),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    plot.margin = margin(t = 14, r = 24, b = 18, l = 18)
  )

ggsave(
  filename = file.path(
     bscsm_outdir,
    "figure1_three_bayesian_models_log_hazard_coefficients.png"
  ),
  plot = figure1_log_hazard,
  width = figure_width,
  height = figure_height,
  dpi = 300,
  bg = "white"
)

ggsave(
  filename = file.path(
     bscsm_outdir,
    "figure1_three_bayesian_models_log_hazard_coefficients.pdf"
  ),
  plot = figure1_log_hazard,
  width = figure_width,
  height = figure_height,
  device = cairo_pdf,
  bg = "white"
)


# ============================================================
# 14. Create a compact comparative fixed-effect table
#     for checking Figure 1
# ============================================================

figure1_check_table <- figure_data %>%
  mutate(
    estimate_display = paste0(
      format_number(
        hazard_ratio_median,
        digits = 3
      ),
      " ",
      format_interval(
        hazard_ratio_lower,
        hazard_ratio_upper,
        digits = 3
      )
    )
  ) %>%
  select(
    term_label,
    model,
    estimate_display
  ) %>%
  tidyr::pivot_wider(
    names_from = model,
    values_from = estimate_display
  ) %>%
  arrange(
    factor(
      term_label,
      levels =
        rev(
          figure_term_levels
        )
    )
  ) %>%
  rename(
    Covariate = term_label
  )

write_csv(
  figure1_check_table,
  file.path(
     bscsm_outdir,
    "figure1_fixed_effect_comparison_check_table.csv"
  )
)


# ============================================================
# 15. Save reporting objects
# ============================================================

reporting_results <- list(
  credible_level =
    credible_level,
  
  extraction_paths = list(
    nonspatial =
      attr(
        nonspatial_beta_draws,
        "extraction_path"
      ),
    
    spatial_car =
      attr(
        car_beta_draws,
        "extraction_path"
      ),
    
    bscsm =
      attr(
        bscsm_alpha_draws,
        "extraction_path"
      )
  ),
  
  posterior_draw_dimensions = list(
    nonspatial =
      dim(
        nonspatial_beta_draws
      ),
    
    spatial_car =
      dim(
        car_beta_draws
      ),
    
    bscsm =
      dim(
        bscsm_alpha_draws
      )
  ),
  
  table1_numeric =
    table1_numeric,
  
  table1_formatted =
    table1_formatted,
  
  cluster_table_numeric =
    cluster_table_numeric,
  
  all_model_coefficient_summary =
    all_model_coefficient_summary,
  
  figure1_data =
    figure1_numeric_data,
  
  figure1 =
    figure1,
  
  figure1_log_hazard =
    figure1_log_hazard
)

saveRDS(
  reporting_results,
  file.path(
     bscsm_outdir,
    "age75_coefficient_reporting_results.rds"
  )
)

save(
  table1_numeric,
  table1_formatted,
  cluster_table_numeric,
  cluster_table_formatted,
  all_model_coefficient_summary,
  figure1_numeric_data,
  figure1_check_table,
  figure1,
  figure1_log_hazard,
  file = file.path(
     bscsm_outdir,
    "age75_coefficient_reporting_results.RData"
  )
)

capture.output(
  sessionInfo(),
  file = file.path(
     bscsm_outdir,
    "sessionInfo_coefficient_reporting.txt"
  )
)


# ============================================================
# 16. Final console summary
# ============================================================

cat(
  "\n============================================================\n",
  "Coefficient reporting completed.\n\n",
  "Output directory:\n",
   bscsm_outdir,
  "\n\n",
  "Primary Table 1 files:\n",
  "  table1_county_specific_age75_bscsm_numeric.csv\n",
  "  table1_county_specific_age75_bscsm_formatted.csv\n",
  "  table1_county_specific_age75_bscsm.tex\n\n",
  "Primary Figure 1 files:\n",
  "  figure1_three_bayesian_models_fixed_effects.png\n",
  "  figure1_three_bayesian_models_fixed_effects.pdf\n\n",
  "Additional log-hazard figure:\n",
  "  figure1_three_bayesian_models_log_hazard_coefficients.png\n",
  "  figure1_three_bayesian_models_log_hazard_coefficients.pdf\n\n",
  "Underlying posterior summaries:\n",
  "  posterior_coefficient_summary_all_three_models.csv\n",
  "  figure1_fixed_effect_posterior_estimates.csv\n",
  "============================================================\n",
  sep = ""
)