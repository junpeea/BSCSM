############################################################
# Appendix. Print summary
############################################################

print(perf_summary)

message("Updated Figures 1–5 saved to: ", fig_dir)

############################################################
# Appendix A: Robust MCMC diagnostic reconstruction
############################################################
#
# This section does not assume that separate diagnostic CSV
# files exist. It reconstructs the trace and posterior-K
# diagnostics directly from each replication_output.rds.
# Existing ESS/ACF CSV files are used when available;
# otherwise ESS and ACF are computed from reconstructed traces.
############################################################

if (!requireNamespace("stringr", quietly = TRUE)) {
  stop("Package `stringr` is required for Appendix diagnostics.")
}

if (!requireNamespace("purrr", quietly = TRUE)) {
  stop("Package `purrr` is required for Appendix diagnostics.")
}

if (!requireNamespace("dplyr", quietly = TRUE)) {
  stop("Package `dplyr` is required for Appendix diagnostics.")
}

if (!requireNamespace("tidyr", quietly = TRUE)) {
  stop("Package `tidyr` is required for Appendix diagnostics.")
}

if (!requireNamespace("readr", quietly = TRUE)) {
  stop("Package `readr` is required for Appendix diagnostics.")
}

if (!requireNamespace("ggplot2", quietly = TRUE)) {
  stop("Package `ggplot2` is required for Appendix diagnostics.")
}

diag_dir <- file.path(
  base_dir,
  "updated_figures",
  "mcmc_diagnostics"
)

dir.create(
  diag_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

############################################################
# A.1 Path and object helpers
############################################################

extract_scenario_from_path <- function(path) {
  path_norm <- normalizePath(
    path,
    winslash = "/",
    mustWork = FALSE
  )

  scenario_match <- stringr::str_match(
    path_norm,
    "(?:scenario_|scen[_-]?)([1-3])"
  )[, 2]

  suppressWarnings(as.integer(scenario_match))
}

extract_rep_id_from_path <- function(path) {
  path_norm <- normalizePath(
    path,
    winslash = "/",
    mustWork = FALSE
  )

  rep_match <- stringr::str_match(
    path_norm,
    "rep[_-]?0*([0-9]+)"
  )[, 2]

  suppressWarnings(as.integer(rep_match))
}

safe_numeric_vector <- function(x) {
  if (is.null(x)) {
    return(numeric())
  }

  if (is.data.frame(x) || is.matrix(x)) {
    x <- unlist(x, use.names = FALSE)
  } else if (is.list(x)) {
    x <- unlist(x, recursive = TRUE, use.names = FALSE)
  }

  suppressWarnings(as.numeric(x))
}

get_n_saved_draws <- function(samples) {
  candidate_lengths <- c(
    length(safe_numeric_vector(samples$K)),
    length(safe_numeric_vector(samples$loglik)),
    length(safe_numeric_vector(samples$lambda)),
    length(safe_numeric_vector(samples$gamma)),
    length(safe_numeric_vector(samples$tau2))
  )

  if (is.matrix(samples$alpha) || is.data.frame(samples$alpha)) {
    candidate_lengths <- c(candidate_lengths, nrow(samples$alpha))
  }

  if (is.matrix(samples$beta_loc) || is.data.frame(samples$beta_loc)) {
    candidate_lengths <- c(candidate_lengths, nrow(samples$beta_loc))
  } else if (is.list(samples$beta_loc)) {
    candidate_lengths <- c(candidate_lengths, length(samples$beta_loc))
  }

  candidate_lengths <- candidate_lengths[
    is.finite(candidate_lengths) & candidate_lengths > 0L
  ]

  if (length(candidate_lengths) == 0L) {
    return(0L)
  }

  as.integer(max(candidate_lengths))
}

recycle_or_pad <- function(x, n) {
  x <- safe_numeric_vector(x)

  if (n == 0L) {
    return(numeric())
  }

  if (length(x) == 0L) {
    return(rep(NA_real_, n))
  }

  if (length(x) == n) {
    return(x)
  }

  if (length(x) == 1L) {
    return(rep(x, n))
  }

  if (length(x) > n) {
    return(x[seq_len(n)])
  }

  c(x, rep(NA_real_, n - length(x)))
}

matrix_from_draw_component <- function(x, n_draws, prefix) {
  if (is.null(x) || n_draws == 0L) {
    return(NULL)
  }

  if (is.data.frame(x)) {
    x <- as.matrix(x)
  }

  if (is.matrix(x)) {
    mat <- x

    if (nrow(mat) != n_draws && ncol(mat) == n_draws) {
      mat <- t(mat)
    }

    if (nrow(mat) != n_draws) {
      return(NULL)
    }

  } else if (is.list(x)) {
    if (length(x) != n_draws) {
      return(NULL)
    }

    row_lengths <- lengths(x)
    if (length(row_lengths) == 0L || max(row_lengths) == 0L) {
      return(NULL)
    }

    p <- max(row_lengths)
    mat <- matrix(NA_real_, nrow = n_draws, ncol = p)

    for (i in seq_len(n_draws)) {
      xi <- safe_numeric_vector(x[[i]])
      if (length(xi) > 0L) {
        mat[i, seq_len(min(length(xi), p))] <- xi[seq_len(min(length(xi), p))]
      }
    }

  } else {
    vec <- safe_numeric_vector(x)

    if (length(vec) == n_draws) {
      mat <- matrix(vec, ncol = 1L)
    } else {
      return(NULL)
    }
  }

  storage.mode(mat) <- "double"
  colnames(mat) <- paste0(prefix, seq_len(ncol(mat)))
  mat
}

extract_trace_from_rds <- function(f) {
  scenario_id <- extract_scenario_from_path(f)
  rep_id_value <- extract_rep_id_from_path(f)
  out <- readRDS(f)

  if (is.null(out$samples)) {
    warning("No `samples` component found in: ", f)
    return(NULL)
  }

  samples <- out$samples
  n_draws <- get_n_saved_draws(samples)

  if (n_draws == 0L) {
    warning("No saved posterior draws found in: ", f)
    return(NULL)
  }

  trace_df <- tibble::tibble(
    scenario = scenario_id,
    rep_id = rep_id_value,
    draw = seq_len(n_draws),
    K = recycle_or_pad(samples$K, n_draws),
    loglik = recycle_or_pad(samples$loglik, n_draws),
    lambda = recycle_or_pad(samples$lambda, n_draws),
    gamma = recycle_or_pad(samples$gamma, n_draws),
    tau2 = recycle_or_pad(samples$tau2, n_draws)
  )

  chain_id <- safe_numeric_vector(samples$chain_id)
  draw_in_chain <- safe_numeric_vector(samples$draw_in_chain)

  trace_df$chain_id <- if (length(chain_id) == n_draws) {
    as.integer(chain_id)
  } else {
    1L
  }

  trace_df$draw_in_chain <- if (length(draw_in_chain) == n_draws) {
    as.integer(draw_in_chain)
  } else {
    ave(
      trace_df$draw,
      trace_df$chain_id,
      FUN = seq_along
    ) |>
      as.integer()
  }

  trace_df$iter_saved <- trace_df$draw_in_chain

  alpha_mat <- matrix_from_draw_component(
    samples$alpha,
    n_draws,
    "alpha"
  )

  beta_loc_mat <- matrix_from_draw_component(
    samples$beta_loc,
    n_draws,
    "beta_loc"
  )

  if (!is.null(alpha_mat)) {
    trace_df <- dplyr::bind_cols(
      trace_df,
      tibble::as_tibble(alpha_mat)
    )
  }

  if (!is.null(beta_loc_mat)) {
    trace_df <- dplyr::bind_cols(
      trace_df,
      tibble::as_tibble(beta_loc_mat)
    )
  }

  trace_df |>
    dplyr::mutate(source_file = f)
}

flatten_acceptance_object <- function(x, prefix = NULL) {
  empty_result <- tibble::tibble(
    move = character(),
    rate = numeric()
  )

  if (is.null(x)) {
    return(empty_result)
  }

  if (is.data.frame(x)) {
    x_names <- names(x)

    move_col <- intersect(
      c("move", "parameter", "name", "type"),
      x_names
    )

    rate_col <- intersect(
      c(
        "rate",
        "acceptance_rate",
        "accept_rate",
        "acceptance",
        "value"
      ),
      x_names
    )

    if (length(move_col) >= 1L && length(rate_col) >= 1L) {
      return(
        tibble::tibble(
          move = as.character(x[[move_col[1]]]),
          rate = suppressWarnings(as.numeric(x[[rate_col[1]]]))
        )
      )
    }

    numeric_columns <- x_names[
      vapply(x, is.numeric, logical(1))
    ]

    if (length(numeric_columns) > 0L) {
      return(
        purrr::map_dfr(
          numeric_columns,
          function(nm) {
            tibble::tibble(
              move = if (is.null(prefix)) nm else paste0(prefix, "_", nm),
              rate = suppressWarnings(as.numeric(x[[nm]]))
            )
          }
        )
      )
    }

    return(empty_result)
  }

  if (is.atomic(x) && is.numeric(x)) {
    x_names <- names(x)

    if (length(x) == 1L) {
      return(
        tibble::tibble(
          move = if (is.null(prefix)) "unknown" else prefix,
          rate = as.numeric(x)
        )
      )
    }

    if (is.null(x_names) || any(!nzchar(x_names))) {
      base_name <- if (is.null(prefix)) "move" else prefix
      x_names <- paste0(base_name, seq_along(x))
    } else if (!is.null(prefix)) {
      x_names <- paste0(prefix, "_", x_names)
    }

    return(
      tibble::tibble(
        move = x_names,
        rate = as.numeric(x)
      )
    )
  }

  if (is.list(x)) {
    x_names <- names(x)

    if (is.null(x_names) || any(!nzchar(x_names))) {
      x_names <- paste0("component", seq_along(x))
    }

    return(
      purrr::map_dfr(
        seq_along(x),
        function(j) {
          child_prefix <- if (is.null(prefix)) {
            x_names[j]
          } else {
            paste0(prefix, "_", x_names[j])
          }

          flatten_acceptance_object(
            x[[j]],
            prefix = child_prefix
          )
        }
      )
    )
  }

  empty_result
}

read_named_diagnostic_csvs <- function(filename) {
  files <- list.files(
    base_dir,
    pattern = paste0("^", gsub("\\.", "\\\\.", filename), "$"),
    recursive = TRUE,
    full.names = TRUE
  )

  if (length(files) == 0L) {
    return(tibble::tibble())
  }

  purrr::map_dfr(
    files,
    function(f) {
      readr::read_csv(
        f,
        show_col_types = FALSE
      ) |>
        dplyr::mutate(
          scenario = extract_scenario_from_path(f),
          rep_id = extract_rep_id_from_path(f),
          source_file = f,
          .before = 1
        )
    }
  ) |>
    dplyr::filter(
      !is.na(scenario),
      !is.na(rep_id)
    )
}

############################################################
# A.2 Locate replication outputs and reconstruct diagnostics
############################################################

simulation_base_dir <- normalizePath(
  "C:/Users/yoonbaej/Box/WORK/WORK2026/BSCSM/results_m16_cached",
  winslash = "/",
  mustWork = FALSE
)

cat(
  "\nSimulation results directory:\n",
  simulation_base_dir,
  "\n"
)

if (!dir.exists(simulation_base_dir)) {
  stop(
    paste0(
      "The simulation results directory does not exist:\n",
      simulation_base_dir,
      "\n\n",
      "Check the folder path and confirm that the directory ",
      "`results_m16_cached` is located directly under ",
      "`C:/Users/yoonbaej/Box/WORK/WORK2026/BSCSM`."
    )
  )
}

############################################################
# A.2.1 Locate exact replication_output.rds files
############################################################

replication_rds_files <- list.files(
  path = simulation_base_dir,
  pattern = "^replication_output\\.rds$",
  recursive = TRUE,
  full.names = TRUE,
  ignore.case = FALSE
)

replication_rds_files <- normalizePath(
  replication_rds_files,
  winslash = "/",
  mustWork = TRUE
)

############################################################
# A.2.2 Keep only the expected directory structure
############################################################

expected_path_pattern <- paste0(
  "/scenario_([1-3])/",
  "rep_([0-9]{3})/",
  "replication_output\\.rds$"
)

valid_path_indicator <- grepl(
  expected_path_pattern,
  replication_rds_files,
  perl = TRUE
)

unexpected_path_files <- replication_rds_files[
  !valid_path_indicator
]

replication_rds_files <- replication_rds_files[
  valid_path_indicator
]

cat(
  "\nNumber of replication-output files with the expected path structure:",
  length(replication_rds_files),
  "\n"
)

if (length(unexpected_path_files) > 0L) {
  cat(
    "\nFiles named `replication_output.rds` excluded because their ",
    "directory structure did not match ",
    "`scenario_#/rep_###/replication_output.rds`:\n"
  )
  
  print(unexpected_path_files)
}

if (length(replication_rds_files) == 0L) {
  stop(
    paste0(
      "No files were found with the expected structure:\n",
      simulation_base_dir,
      "/scenario_#/rep_###/replication_output.rds\n\n",
      "Example expected file:\n",
      simulation_base_dir,
      "/scenario_1/rep_001/replication_output.rds"
    )
  )
}

############################################################
# A.2.3 Extract scenario and replication IDs from paths
############################################################

replication_file_index <- tibble::tibble(
  source_file = replication_rds_files
) |>
  dplyr::mutate(
    scenario = as.integer(
      stringr::str_match(
        source_file,
        "/scenario_([1-3])/"
      )[, 2]
    ),
    rep_id = as.integer(
      stringr::str_match(
        source_file,
        "/rep_([0-9]{3})/"
      )[, 2]
    )
  ) |>
  dplyr::filter(
    !is.na(scenario),
    !is.na(rep_id)
  ) |>
  dplyr::arrange(
    scenario,
    rep_id
  )

cat("\nReplication file counts by scenario:\n")

print(
  replication_file_index |>
    dplyr::count(
      scenario,
      name = "n_replication_files"
    ),
  n = Inf
)

cat("\nFirst replication files found:\n")

print(
  replication_file_index |>
    dplyr::select(
      scenario,
      rep_id,
      source_file
    ) |>
    utils::head(10L),
  n = Inf,
  width = Inf
)

############################################################
# A.2.4 Check for duplicated scenario-replication combinations
############################################################

duplicated_replications <- replication_file_index |>
  dplyr::count(
    scenario,
    rep_id,
    name = "n_files"
  ) |>
  dplyr::filter(
    n_files > 1L
  )

if (nrow(duplicated_replications) > 0L) {
  stop(
    paste0(
      "Duplicated replication files were found for one or more ",
      "scenario-replication combinations:\n",
      paste(
        capture.output(
          print(
            duplicated_replications,
            n = Inf
          )
        ),
        collapse = "\n"
      )
    )
  )
}

############################################################
# A.2.5 Check for missing replication IDs
############################################################

expected_rep_ids <- seq_len(30L)

missing_replication_index <- replication_file_index |>
  dplyr::distinct(
    scenario,
    rep_id
  ) |>
  tidyr::complete(
    scenario = 1:3,
    rep_id = expected_rep_ids
  ) |>
  dplyr::anti_join(
    replication_file_index |>
      dplyr::distinct(
        scenario,
        rep_id
      ),
    by = c(
      "scenario",
      "rep_id"
    )
  ) |>
  dplyr::arrange(
    scenario,
    rep_id
  )

if (nrow(missing_replication_index) > 0L) {
  warning(
    paste0(
      "Some expected replication files are missing:\n",
      paste(
        capture.output(
          print(
            missing_replication_index,
            n = Inf
          )
        ),
        collapse = "\n"
      )
    )
  )
}

############################################################
# A.2.6 Validate the RDS object structure
############################################################

is_valid_replication_rds <- function(f) {
  
  out <- tryCatch(
    readRDS(f),
    error = function(e) {
      warning(
        "Could not read RDS file: ",
        f,
        "\nReason: ",
        conditionMessage(e)
      )
      NULL
    }
  )
  
  if (is.null(out)) {
    return(FALSE)
  }
  
  if (
    !is.list(out) ||
    is.null(out$samples) ||
    !is.list(out$samples)
  ) {
    return(FALSE)
  }
  
  sample_names <- names(out$samples)
  
  required_core_components <- c(
    "K",
    "k_of_i",
    "beta"
  )
  
  optional_diagnostic_components <- c(
    "beta_loc",
    "loglik",
    "alpha",
    "lambda",
    "gamma",
    "tau2"
  )
  
  has_core_components <- all(
    required_core_components %in% sample_names
  )
  
  has_diagnostic_component <- any(
    optional_diagnostic_components %in% sample_names
  )
  
  has_core_components && has_diagnostic_component
}

valid_file_indicator <- vapply(
  replication_file_index$source_file,
  is_valid_replication_rds,
  logical(1)
)

invalid_replication_files <- replication_file_index |>
  dplyr::filter(
    !valid_file_indicator
  )

replication_file_index <- replication_file_index |>
  dplyr::filter(
    valid_file_indicator
  )

replication_rds_files <- replication_file_index$source_file

cat(
  "\nNumber of valid replication-output RDS files:",
  length(replication_rds_files),
  "\n"
)

if (nrow(invalid_replication_files) > 0L) {
  cat(
    "\nFiles excluded because they did not contain the expected ",
    "`out$samples` structure:\n"
  )
  
  print(
    invalid_replication_files,
    n = Inf,
    width = Inf
  )
}

if (length(replication_rds_files) == 0L) {
  stop(
    paste0(
      "The files were located, but none contained a valid ",
      "`out$samples` object with the required posterior components."
    )
  )
}

############################################################
# A.2.7 Reconstruct posterior traces
############################################################

trace_data <- purrr::map_dfr(
  replication_rds_files,
  extract_trace_from_rds
)

if (nrow(trace_data) == 0L) {
  stop(
    "The replication files were read, but no posterior traces were reconstructed."
  )
}

cat(
  "\nNumber of reconstructed posterior draws:",
  nrow(trace_data),
  "\n"
)

cat("\nReconstructed draws by scenario and replication:\n")

print(
  trace_data |>
    dplyr::count(
      scenario,
      rep_id,
      chain_id,
      name = "n_saved_draws"
    ) |>
    dplyr::arrange(
      scenario,
      rep_id,
      chain_id
    ),
  n = Inf
)

############################################################
# Read acceptance-rate diagnostics safely
############################################################

empty_acceptance_tbl <- function() {
  tibble::tibble(
    scenario = integer(),
    rep_id = integer(),
    source = character(),
    source_file = character(),
    move = character(),
    rate = numeric()
  )
}


safe_nested_get <- function(x, path) {
  
  current <- x
  
  for (nm in path) {
    
    if (
      is.null(current) ||
      !is.list(current) ||
      is.null(names(current)) ||
      !nm %in% names(current)
    ) {
      return(NULL)
    }
    
    current <- current[[nm]]
  }
  
  current
}


acc_list <- purrr::map(
  replication_rds_files,
  function(f) {
    
    scenario_id <- extract_scenario_from_path(f)
    rep_id_value <- extract_rep_id_from_path(f)
    
    out <- tryCatch(
      readRDS(f),
      error = function(e) {
        warning(
          "Could not read RDS file: ",
          f,
          "\nReason: ",
          conditionMessage(e)
        )
        return(NULL)
      }
    )
    
    if (is.null(out)) {
      return(NULL)
    }
    
    candidate_paths <- list(
      top_level_acceptance_summary =
        safe_nested_get(
          out,
          c("acceptance_summary")
        ),
      
      top_level_acceptance_by_chain =
        safe_nested_get(
          out,
          c("acceptance_by_chain")
        ),
      
      sample_acceptance =
        safe_nested_get(
          out,
          c("samples", "acceptance")
        ),
      
      sample_acceptance_rates =
        safe_nested_get(
          out,
          c("samples", "acceptance_rates")
        ),
      
      diagnostics_acceptance =
        safe_nested_get(
          out,
          c("diagnostics", "acceptance")
        ),
      
      diagnostics_acceptance_rates =
        safe_nested_get(
          out,
          c("diagnostics", "acceptance_rates")
        )
    )
    
    available_candidates <- names(candidate_paths)[
      !vapply(
        candidate_paths,
        is.null,
        logical(1)
      )
    ]
    
    if (length(available_candidates) == 0L) {
      return(NULL)
    }
    
    ########################################################
    # Try every available candidate, not just the first one
    ########################################################
    
    for (acceptance_source in available_candidates) {
      
      flattened <- tryCatch(
        flatten_acceptance_object(
          candidate_paths[[acceptance_source]]
        ),
        error = function(e) {
          warning(
            "Could not flatten acceptance object in:\n",
            f,
            "\nSource: ",
            acceptance_source,
            "\nReason: ",
            conditionMessage(e)
          )
          
          return(NULL)
        }
      )
      
      if (
        !is.null(flattened) &&
        is.data.frame(flattened) &&
        nrow(flattened) > 0L &&
        all(c("move", "rate") %in% names(flattened))
      ) {
        
        return(
          flattened |>
            dplyr::transmute(
              scenario = scenario_id,
              rep_id = rep_id_value,
              source = acceptance_source,
              source_file = f,
              move = as.character(move),
              rate = suppressWarnings(
                as.numeric(rate)
              )
            )
        )
      }
    }
    
    NULL
  }
)


############################################################
# Combine successfully extracted acceptance tables
############################################################

valid_acc_list <- acc_list[
  vapply(
    acc_list,
    function(x) {
      !is.null(x) &&
        is.data.frame(x) &&
        nrow(x) > 0L &&
        all(c("move", "rate") %in% names(x))
    },
    logical(1)
  )
]

if (length(valid_acc_list) == 0L) {
  
  acc_all <- empty_acceptance_tbl()
  
  warning(
    paste0(
      "No usable acceptance-rate information was found in any ",
      "`replication_output.rds` file. Appendix Figure A4 will ",
      "be skipped."
    )
  )
  
} else {
  
  acc_all <- dplyr::bind_rows(
    valid_acc_list
  ) |>
    dplyr::mutate(
      rate = suppressWarnings(
        as.numeric(rate)
      ),
      
      # Convert percentages such as 35 to proportions such as 0.35
      rate = dplyr::if_else(
        is.finite(rate) &
          rate > 1 &
          rate <= 100,
        rate / 100,
        rate
      )
    ) |>
    dplyr::filter(
      !is.na(scenario),
      !is.na(rep_id),
      !is.na(move),
      nzchar(move),
      is.finite(rate),
      rate >= 0,
      rate <= 1
    )
}


cat(
  "\nUsable acceptance-rate rows:",
  nrow(acc_all),
  "\n"
)

if (nrow(acc_all) > 0L) {
  print(
    acc_all |>
      dplyr::count(
        scenario,
        source,
        name = "n_rows"
      ),
    n = Inf
  )
}

# Prefer existing CSV summaries when available.
ess_all <- read_named_diagnostic_csvs("mcmc_ess_summary.csv")
acf_all <- read_named_diagnostic_csvs("acf_global_parameters.csv")

############################################################
# A.3 Representative replication selection
############################################################

if (nrow(trace_all) > 0L) {
  representative_reps <- trace_all |>
    dplyr::distinct(
      scenario,
      rep_id
    ) |>
    dplyr::group_by(scenario) |>
    dplyr::slice_min(
      order_by = rep_id,
      n = 1,
      with_ties = FALSE
    ) |>
    dplyr::ungroup()

  trace_rep <- trace_all |>
    dplyr::semi_join(
      representative_reps,
      by = c("scenario", "rep_id")
    )
} else {
  representative_reps <- tibble::tibble(
    scenario = integer(),
    rep_id = integer()
  )

  trace_rep <- tibble::tibble()
}

############################################################
# Appendix Figure A1: Representative global trace plots
############################################################

required_trace_columns <- c(
  "scenario",
  "rep_id",
  "chain_id",
  "iter_saved",
  "K",
  "loglik",
  "lambda",
  "gamma",
  "tau2"
)

if (
  nrow(trace_rep) == 0L ||
  !all(required_trace_columns %in% names(trace_rep))
) {
  warning(
    "Appendix Figure A1 was skipped because the reconstructed ",
    "trace data are unavailable or incomplete."
  )
} else {
  alpha_columns <- grep(
    "^alpha[0-9]+$",
    names(trace_rep),
    value = TRUE
  )

  trace_global_long <- trace_rep |>
    dplyr::select(
      scenario,
      rep_id,
      chain_id,
      iter_saved,
      K,
      loglik,
      lambda,
      gamma,
      tau2,
      dplyr::all_of(alpha_columns)
    ) |>
    tidyr::pivot_longer(
      cols = -c(
        scenario,
        rep_id,
        chain_id,
        iter_saved
      ),
      names_to = "parameter",
      values_to = "value"
    ) |>
    dplyr::filter(is.finite(value)) |>
    dplyr::mutate(
      scenario = factor(
        scenario,
        levels = 1:3,
        labels = paste0("Scenario ", 1:3)
      ),
      chain_id = factor(chain_id),
      parameter = factor(
        parameter,
        levels = c(
          "K",
          "loglik",
          "lambda",
          "gamma",
          "tau2",
          alpha_columns
        )
      )
    )

  figA1 <- ggplot2::ggplot(
    trace_global_long,
    ggplot2::aes(
      x = iter_saved,
      y = value,
      group = chain_id,
      linetype = chain_id
    )
  ) +
    ggplot2::geom_line(
      linewidth = 0.25,
      alpha = 0.8
    ) +
    ggplot2::facet_grid(
      parameter ~ scenario,
      scales = "free_y"
    ) +
    ggplot2::labs(
      title = "Appendix: Representative MCMC trace plots",
      subtitle = paste0(
        "The first available replication is shown for each scenario; ",
        "line types distinguish independent MCMC chains"
      ),
      x = "Saved draw within chain",
      y = "Value",
      linetype = "Chain"
    ) +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold"),
      strip.background = ggplot2::element_rect(
        fill = "grey85",
        color = "black"
      ),
      strip.text = ggplot2::element_text(face = "bold"),
      panel.grid.minor = ggplot2::element_blank(),
      legend.position = "bottom"
    )

  ggplot2::ggsave(
    file.path(diag_dir, "Appendix_Figure_A1_trace_global.png"),
    figA1,
    width = 10,
    height = 10,
    dpi = 300
  )

  ggplot2::ggsave(
    file.path(diag_dir, "Appendix_Figure_A1_trace_global.pdf"),
    figA1,
    width = 10,
    height = 10
  )
}

############################################################
# Appendix Figure A2: Location-specific beta_i trace plots
############################################################

beta_location_columns <- if (nrow(trace_rep) > 0L) {
  grep(
    "^beta_loc[0-9]+$",
    names(trace_rep),
    value = TRUE
  )
} else {
  character()
}

if (
  nrow(trace_rep) == 0L ||
  length(beta_location_columns) == 0L ||
  !all(c("scenario", "chain_id", "iter_saved") %in% names(trace_rep))
) {
  warning(
    "Appendix Figure A2 was skipped because no location-specific ",
    "beta traces were available."
  )
} else {
  beta_trace_long <- trace_rep |>
    dplyr::select(
      scenario,
      rep_id,
      chain_id,
      iter_saved,
      dplyr::all_of(beta_location_columns)
    ) |>
    tidyr::pivot_longer(
      cols = dplyr::all_of(beta_location_columns),
      names_to = "location",
      values_to = "beta"
    ) |>
    dplyr::filter(is.finite(beta)) |>
    dplyr::mutate(
      location = as.integer(
        stringr::str_remove(location, "^beta_loc")
      ),
      scenario = factor(
        scenario,
        levels = 1:3,
        labels = paste0("Scenario ", 1:3)
      ),
      chain_id = factor(chain_id)
    )

  figA2 <- ggplot2::ggplot(
    beta_trace_long,
    ggplot2::aes(
      x = iter_saved,
      y = beta,
      group = chain_id,
      linetype = chain_id
    )
  ) +
    ggplot2::geom_line(
      linewidth = 0.2,
      alpha = 0.8
    ) +
    ggplot2::facet_grid(
      location ~ scenario,
      scales = "free_y",
      labeller = ggplot2::labeller(
        location = function(x) paste0("Location ", x)
      )
    ) +
    ggplot2::labs(
      title = expression(
        "Appendix: Trace plots for location-specific " * beta[i]
      ),
      subtitle = paste0(
        "The first available replication is shown for each scenario; ",
        "line types distinguish independent MCMC chains"
      ),
      x = "Saved draw within chain",
      y = expression(beta[i]),
      linetype = "Chain"
    ) +
    ggplot2::theme_bw(base_size = 9) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold"),
      strip.background = ggplot2::element_rect(
        fill = "grey85",
        color = "black"
      ),
      strip.text = ggplot2::element_text(
        face = "bold",
        size = 7
      ),
      panel.grid.minor = ggplot2::element_blank(),
      legend.position = "bottom"
    )

  ggplot2::ggsave(
    file.path(diag_dir, "Appendix_Figure_A2_trace_beta_location.png"),
    figA2,
    width = 10,
    height = 14,
    dpi = 300
  )

  ggplot2::ggsave(
    file.path(diag_dir, "Appendix_Figure_A2_trace_beta_location.pdf"),
    figA2,
    width = 10,
    height = 14
  )
}

############################################################
# Appendix Figure A3: Posterior distribution of K
############################################################

if (nrow(kpost_all) == 0L) {
  warning(
    "Appendix Figure A3 was skipped because no posterior K ",
    "draws were available."
  )
} else {
  K_values <- seq.int(
    min(1L, min(kpost_all$K, na.rm = TRUE)),
    max(kpost_all$K, na.rm = TRUE)
  )

  kpost_complete <- kpost_all |>
    dplyr::group_by(
      scenario,
      rep_id
    ) |>
    tidyr::complete(
      K = K_values,
      fill = list(
        n_draws = 0L,
        prop = 0
      )
    ) |>
    dplyr::ungroup()

  kpost_summary <- kpost_complete |>
    dplyr::group_by(
      scenario,
      K
    ) |>
    dplyr::summarise(
      mean_prop = mean(prop, na.rm = TRUE),
      sd_prop = stats::sd(prop, na.rm = TRUE),
      n_replications = dplyr::n_distinct(rep_id),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      sd_prop = dplyr::coalesce(sd_prop, 0),
      scenario = factor(
        scenario,
        levels = 1:3,
        labels = paste0("Scenario ", 1:3)
      )
    )

  readr::write_csv(
    kpost_summary,
    file.path(diag_dir, "posterior_K_summary_by_scenario.csv")
  )

  figA3 <- ggplot2::ggplot(
    kpost_summary,
    ggplot2::aes(
      x = factor(K),
      y = mean_prop
    )
  ) +
    ggplot2::geom_col(width = 0.65) +
    ggplot2::geom_errorbar(
      ggplot2::aes(
        ymin = pmax(0, mean_prop - sd_prop),
        ymax = pmin(1, mean_prop + sd_prop)
      ),
      width = 0.15
    ) +
    ggplot2::geom_text(
      ggplot2::aes(
        label = dplyr::if_else(
          mean_prop > 0,
          sprintf("%.2f", mean_prop),
          ""
        )
      ),
      vjust = -0.4,
      size = 3.1
    ) +
    ggplot2::facet_wrap(
      ~ scenario,
      nrow = 1
    ) +
    ggplot2::scale_y_continuous(
      limits = c(0, 1.08),
      breaks = seq(0, 1, by = 0.2),
      expand = ggplot2::expansion(mult = c(0, 0))
    ) +
    ggplot2::labs(
      title = expression(
        "Appendix: Posterior distribution of " * K
      ),
      subtitle = paste0(
        "Bars show mean posterior probabilities across replications; ",
        "error bars show ±1 SD"
      ),
      x = expression(K),
      y = "Posterior probability"
    ) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold"),
      strip.background = ggplot2::element_rect(
        fill = "grey85",
        color = "black"
      ),
      strip.text = ggplot2::element_text(face = "bold"),
      panel.grid.minor = ggplot2::element_blank(),
      axis.title = ggplot2::element_text(face = "bold")
    )

  ggplot2::ggsave(
    file.path(diag_dir, "Appendix_Figure_A3_posterior_K.png"),
    figA3,
    width = 8.5,
    height = 4.2,
    dpi = 300
  )

  ggplot2::ggsave(
    file.path(diag_dir, "Appendix_Figure_A3_posterior_K.pdf"),
    figA3,
    width = 8.5,
    height = 4.2
  )
}

############################################################
# Appendix Figure A4: Acceptance-rate diagnostics
############################################################

if (nrow(acc_all) == 0L) {
  warning(
    "Appendix Figure A4 was skipped because no valid ",
    "acceptance-rate information was available."
  )
} else {
  acc_plot_dat <- acc_all |>
    dplyr::mutate(
      move_clean = stringr::str_to_lower(move),
      move_clean = stringr::str_replace_all(
        move_clean,
        "[[:space:].-]+",
        "_"
      ),
      move_clean = stringr::str_replace_all(
        move_clean,
        "_+",
        "_"
      ),
      move_clean = dplyr::case_when(
        stringr::str_detect(move_clean, "birth") ~ "birth",
        stringr::str_detect(move_clean, "death") ~ "death",
        stringr::str_detect(move_clean, "shift") ~ "shift",
        stringr::str_detect(move_clean, "swap") ~ "tempering swap",
        stringr::str_detect(move_clean, "alpha") ~ "alpha",
        stringr::str_detect(
          move_clean,
          "(^|_)v($|_)|frailty"
        ) ~ "v",
        stringr::str_detect(move_clean, "lambda") ~ "lambda",
        stringr::str_detect(move_clean, "gamma") ~ "gamma",
        stringr::str_detect(move_clean, "tau_beta") ~ "tau_beta",
        stringr::str_detect(move_clean, "tau2|tau_2") ~ "tau2",
        stringr::str_detect(move_clean, "beta") ~
          stringr::str_replace(
            move_clean,
            ".*?(beta[_]?[0-9]+).*",
            "\\1"
          ),
        TRUE ~ move_clean
      )
    )

  acc_rep_summary <- acc_plot_dat |>
    dplyr::group_by(
      scenario,
      rep_id,
      move_clean
    ) |>
    dplyr::summarise(
      rate = mean(rate, na.rm = TRUE),
      .groups = "drop"
    ) |>
    dplyr::filter(is.finite(rate))

  acc_summary <- acc_rep_summary |>
    dplyr::group_by(
      scenario,
      move_clean
    ) |>
    dplyr::summarise(
      mean_rate = mean(rate, na.rm = TRUE),
      median_rate = stats::median(rate, na.rm = TRUE),
      min_rate = min(rate, na.rm = TRUE),
      max_rate = max(rate, na.rm = TRUE),
      n_replications = dplyr::n_distinct(rep_id),
      .groups = "drop"
    ) |>
    dplyr::rename(move = move_clean) |>
    dplyr::mutate(
      scenario = factor(
        scenario,
        levels = 1:3,
        labels = paste0("Scenario ", 1:3)
      )
    )

  preferred_move_order <- c(
    "birth",
    "death",
    "shift",
    "tempering swap",
    "alpha",
    "v",
    "lambda",
    "gamma",
    "tau2",
    "tau_beta",
    paste0("beta", 1:10),
    paste0("beta_", 1:10)
  )

  observed_moves <- unique(as.character(acc_summary$move))

  final_move_order <- c(
    intersect(preferred_move_order, observed_moves),
    setdiff(sort(observed_moves), preferred_move_order)
  )

  acc_summary <- acc_summary |>
    dplyr::mutate(
      move = factor(
        move,
        levels = final_move_order
      )
    )

  readr::write_csv(
    acc_summary,
    file.path(diag_dir, "mcmc_acceptance_summary_by_scenario.csv")
  )

  figA4 <- ggplot2::ggplot(
    acc_summary,
    ggplot2::aes(
      x = move,
      y = mean_rate
    )
  ) +
    ggplot2::geom_col(width = 0.65) +
    ggplot2::geom_errorbar(
      ggplot2::aes(
        ymin = min_rate,
        ymax = max_rate
      ),
      width = 0.15
    ) +
    ggplot2::facet_wrap(
      ~ scenario,
      nrow = 1
    ) +
    ggplot2::scale_y_continuous(
      limits = c(0, 1),
      breaks = seq(0, 1, by = 0.2),
      expand = ggplot2::expansion(mult = c(0, 0.03))
    ) +
    ggplot2::labs(
      title = "Appendix: MCMC acceptance-rate diagnostics",
      subtitle = paste0(
        "Bars show mean acceptance rates; error bars show the ",
        "observed min–max range across replications"
      ),
      x = "Move type",
      y = "Acceptance rate"
    ) +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold"),
      axis.text.x = ggplot2::element_text(
        angle = 45,
        hjust = 1
      ),
      strip.background = ggplot2::element_rect(
        fill = "grey85",
        color = "black"
      ),
      strip.text = ggplot2::element_text(face = "bold"),
      panel.grid.minor = ggplot2::element_blank()
    )

  ggplot2::ggsave(
    file.path(diag_dir, "Appendix_Figure_A4_acceptance_rates.png"),
    figA4,
    width = 10,
    height = 4.5,
    dpi = 300
  )

  ggplot2::ggsave(
    file.path(diag_dir, "Appendix_Figure_A4_acceptance_rates.pdf"),
    figA4,
    width = 10,
    height = 4.5
  )
}

############################################################
# A.5 Reconstruct ESS summaries when CSV files are absent
############################################################

compute_ess_one_series <- function(x) {
  x <- x[is.finite(x)]

  if (length(x) < 3L || length(unique(x)) < 2L) {
    return(NA_real_)
  }

  if (requireNamespace("coda", quietly = TRUE)) {
    return(
      as.numeric(
        coda::effectiveSize(coda::mcmc(x))
      )
    )
  }

  # Initial-positive-sequence approximation when coda is absent.
  ac <- stats::acf(
    x,
    plot = FALSE,
    lag.max = min(length(x) - 1L, 1000L),
    na.action = stats::na.pass
  )$acf[-1]

  ac <- as.numeric(ac)
  ac <- ac[is.finite(ac)]

  if (length(ac) == 0L) {
    return(length(x))
  }

  first_nonpositive <- which(ac <= 0)[1]

  if (!is.na(first_nonpositive)) {
    ac <- ac[seq_len(max(0L, first_nonpositive - 1L))]
  }

  tau_int <- 1 + 2 * sum(ac)
  length(x) / max(tau_int, 1)
}

if (
  nrow(ess_all) == 0L ||
  !all(c("scenario", "rep_id", "parameter", "ess") %in% names(ess_all))
) {
  global_parameter_columns <- intersect(
    c("K", "loglik", "lambda", "gamma", "tau2"),
    names(trace_all)
  )

  alpha_columns <- grep(
    "^alpha[0-9]+$",
    names(trace_all),
    value = TRUE
  )

  ess_parameter_columns <- c(
    global_parameter_columns,
    alpha_columns
  )

  if (
    nrow(trace_all) > 0L &&
    length(ess_parameter_columns) > 0L
  ) {
    ess_all <- trace_all |>
      dplyr::select(
        scenario,
        rep_id,
        chain_id,
        dplyr::all_of(ess_parameter_columns)
      ) |>
      tidyr::pivot_longer(
        cols = dplyr::all_of(ess_parameter_columns),
        names_to = "parameter",
        values_to = "value"
      ) |>
      dplyr::group_by(
        scenario,
        rep_id,
        chain_id,
        parameter
      ) |>
      dplyr::summarise(
        ess = compute_ess_one_series(value),
        .groups = "drop"
      )
  } else {
    ess_all <- tibble::tibble()
  }
}

############################################################
# Appendix Figure A5: Effective sample size summaries
############################################################

if (
  nrow(ess_all) == 0L ||
  !all(c("scenario", "parameter", "ess") %in% names(ess_all))
) {
  warning(
    "Appendix Figure A5 was skipped because no valid ESS ",
    "information was available."
  )
} else {
  ess_summary <- ess_all |>
    dplyr::mutate(
      ess = suppressWarnings(as.numeric(ess))
    ) |>
    dplyr::filter(is.finite(ess)) |>
    dplyr::group_by(
      scenario,
      parameter
    ) |>
    dplyr::summarise(
      mean_ess = mean(ess, na.rm = TRUE),
      median_ess = stats::median(ess, na.rm = TRUE),
      min_ess = min(ess, na.rm = TRUE),
      max_ess = max(ess, na.rm = TRUE),
      n_series = dplyr::n(),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      scenario = factor(
        scenario,
        levels = 1:3,
        labels = paste0("Scenario ", 1:3)
      )
    )

  preferred_parameter_order <- c(
    "K",
    "loglik",
    "lambda",
    "gamma",
    "tau2",
    paste0("alpha", 1:20)
  )

  observed_parameters <- unique(
    as.character(ess_summary$parameter)
  )

  final_parameter_order <- c(
    intersect(preferred_parameter_order, observed_parameters),
    setdiff(sort(observed_parameters), preferred_parameter_order)
  )

  ess_summary <- ess_summary |>
    dplyr::mutate(
      parameter = factor(
        parameter,
        levels = final_parameter_order
      )
    )

  readr::write_csv(
    ess_summary,
    file.path(diag_dir, "mcmc_ess_summary_by_scenario.csv")
  )

  figA5 <- ggplot2::ggplot(
    ess_summary,
    ggplot2::aes(
      x = parameter,
      y = median_ess
    )
  ) +
    ggplot2::geom_col(width = 0.65) +
    ggplot2::geom_errorbar(
      ggplot2::aes(
        ymin = min_ess,
        ymax = max_ess
      ),
      width = 0.15
    ) +
    ggplot2::facet_wrap(
      ~ scenario,
      nrow = 1
    ) +
    ggplot2::labs(
      title = "Appendix: Effective sample size summaries",
      subtitle = paste0(
        "Bars show median ESS; error bars show the min–max ",
        "range across replications and chains"
      ),
      x = "Parameter",
      y = "Effective sample size"
    ) +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold"),
      axis.text.x = ggplot2::element_text(
        angle = 45,
        hjust = 1
      ),
      strip.background = ggplot2::element_rect(
        fill = "grey85",
        color = "black"
      ),
      strip.text = ggplot2::element_text(face = "bold"),
      panel.grid.minor = ggplot2::element_blank()
    )

  ggplot2::ggsave(
    file.path(diag_dir, "Appendix_Figure_A5_ESS_summary.png"),
    figA5,
    width = 9.5,
    height = 4.5,
    dpi = 300
  )

  ggplot2::ggsave(
    file.path(diag_dir, "Appendix_Figure_A5_ESS_summary.pdf"),
    figA5,
    width = 9.5,
    height = 4.5
  )
}

############################################################
# A.6 Reconstruct ACF summaries when CSV files are absent
############################################################

compute_acf_tibble <- function(x, lag_max = 50L) {
  x <- x[is.finite(x)]

  if (length(x) < 3L || length(unique(x)) < 2L) {
    return(
      tibble::tibble(
        lag = integer(),
        acf = numeric()
      )
    )
  }

  lag_use <- min(
    as.integer(lag_max),
    length(x) - 1L
  )

  ac <- stats::acf(
    x,
    plot = FALSE,
    lag.max = lag_use,
    na.action = stats::na.pass
  )

  tibble::tibble(
    lag = as.integer(ac$lag),
    acf = as.numeric(ac$acf)
  )
}

if (
  nrow(acf_all) == 0L ||
  !all(c("scenario", "parameter", "lag", "acf") %in% names(acf_all))
) {
  acf_parameter_columns <- intersect(
    c("K", "loglik", "lambda", "gamma", "tau2"),
    names(trace_all)
  )

  if (
    nrow(trace_all) > 0L &&
    length(acf_parameter_columns) > 0L
  ) {
    acf_long <- trace_all |>
      dplyr::select(
        scenario,
        rep_id,
        chain_id,
        dplyr::all_of(acf_parameter_columns)
      ) |>
      tidyr::pivot_longer(
        cols = dplyr::all_of(acf_parameter_columns),
        names_to = "parameter",
        values_to = "value"
      )

    acf_all <- acf_long |>
      dplyr::group_by(
        scenario,
        rep_id,
        chain_id,
        parameter
      ) |>
      dplyr::group_modify(
        ~ compute_acf_tibble(.x$value, lag_max = 50L)
      ) |>
      dplyr::ungroup()
  } else {
    acf_all <- tibble::tibble()
  }
}

############################################################
# Appendix Figure A6: Autocorrelation diagnostics
############################################################

if (
  nrow(acf_all) == 0L ||
  !all(c("scenario", "parameter", "lag", "acf") %in% names(acf_all))
) {
  warning(
    "Appendix Figure A6 was skipped because no valid ACF ",
    "information was available."
  )
} else {
  acf_summary <- acf_all |>
    dplyr::mutate(
      lag = as.integer(lag),
      acf = suppressWarnings(as.numeric(acf))
    ) |>
    dplyr::filter(
      is.finite(lag),
      is.finite(acf)
    ) |>
    dplyr::group_by(
      scenario,
      parameter,
      lag
    ) |>
    dplyr::summarise(
      mean_acf = mean(acf, na.rm = TRUE),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      scenario = factor(
        scenario,
        levels = 1:3,
        labels = paste0("Scenario ", 1:3)
      ),
      parameter = factor(
        parameter,
        levels = c(
          "K",
          "loglik",
          "lambda",
          "gamma",
          "tau2"
        )
      )
    )

  figA6 <- ggplot2::ggplot(
    acf_summary,
    ggplot2::aes(
      x = lag,
      y = mean_acf
    )
  ) +
    ggplot2::geom_hline(
      yintercept = 0,
      linewidth = 0.25
    ) +
    ggplot2::geom_line(linewidth = 0.45) +
    ggplot2::facet_grid(
      parameter ~ scenario,
      scales = "free_y"
    ) +
    ggplot2::labs(
      title = "Appendix: Autocorrelation diagnostics",
      subtitle = paste0(
        "Mean autocorrelation functions across replications ",
        "and independent MCMC chains"
      ),
      x = "Lag",
      y = "ACF"
    ) +
    ggplot2::theme_bw(base_size = 10) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold"),
      strip.background = ggplot2::element_rect(
        fill = "grey85",
        color = "black"
      ),
      strip.text = ggplot2::element_text(face = "bold"),
      panel.grid.minor = ggplot2::element_blank()
    )

  ggplot2::ggsave(
    file.path(diag_dir, "Appendix_Figure_A6_ACF_summary.png"),
    figA6,
    width = 10,
    height = 8,
    dpi = 300
  )

  ggplot2::ggsave(
    file.path(diag_dir, "Appendix_Figure_A6_ACF_summary.pdf"),
    figA6,
    width = 10,
    height = 8
  )
}

############################################################
# Appendix. Final messages
############################################################

message("Updated manuscript figures saved to: ", fig_dir)
message("MCMC diagnostic figures saved to: ", diag_dir)
