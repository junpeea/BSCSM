# ============================================================
# New Mexico SEER lung cancer analysis:
# geographically varying age >= 75 mortality association
#
# Models:
#   1. Bayesian non-spatial Weibull PH
#   2. Bayesian spatial CAR Weibull PH
#   3. BSCSM with county-clustered age >= 75 coefficient
#
# All three models adjust for diagnosis year as a factor,
# with 2010 as the reference year.
#
# Output folder:
#   results_realdata_bscsm_nm_age75
# ============================================================

# ============================================================
# 0. Packages, paths, and run settings
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(stringr)
  library(tidyr)
  library(purrr)
  library(tibble)
  library(sf)
  library(tigris)
  library(spdep)
  library(survival)
  library(spBayesSurv)
  library(Matrix)
  library(ggplot2)
  library(readr)
})

options(tigris_use_cache = TRUE)

project_dir <-
  "C:/Users/yoonbaej/Box/WORK/WORK2026/BSCSM/BSCSM_260701"

setwd(project_dir)

source("RealData_SEER_260512.R")
source("BSCSM_MAIN.R")

bscsm_outdir <- file.path(
  project_dir,
  "results_realdata_bscsm_nm_age75"
)

dir.create(
  bscsm_outdir,
  recursive = TRUE,
  showWarnings = FALSE
)

# BSCSM settings
n_chains_bscsm  <- 3L
parallel_chains <- 3L
n_iter_bscsm    <- 30000L
burn_bscsm      <- 5000L
thin_bscsm      <- 5L
base_seed_bscsm <- 2025L

# survregbayes settings
surv_nburn    <- 5000L
surv_nsave    <- 5000L
surv_nskip    <- 4L
surv_ndisplay <- 500L


# ============================================================
# 1. Helper functions
# ============================================================

safe_numeric <- function(x) {
  suppressWarnings(
    as.numeric(
      as.character(x)
    )
  )
}

safe_integer <- function(x) {
  suppressWarnings(
    as.integer(
      as.character(x)
    )
  )
}

first_existing_name <- function(
    data,
    candidates
) {
  hit <- candidates[
    candidates %in% names(data)
  ]
  
  if (length(hit) == 0L) {
    return(NA_character_)
  }
  
  hit[1L]
}

log_mean_exp <- function(x) {
  x <- as.numeric(x)
  x <- x[is.finite(x)]
  
  if (length(x) == 0L) {
    return(NA_real_)
  }
  
  xmax <- max(x)
  
  xmax + log(
    mean(
      exp(x - xmax)
    )
  )
}

save_plot_both <- function(
    plot_object,
    filename_stub,
    width = 7,
    height = 6
) {
  ggsave(
    filename = file.path(
      bscsm_outdir,
      paste0(
        filename_stub,
        ".png"
      )
    ),
    plot = plot_object,
    width = width,
    height = height,
    dpi = 300,
    bg = "white"
  )
  
  ggsave(
    filename = file.path(
      bscsm_outdir,
      paste0(
        filename_stub,
        ".pdf"
      )
    ),
    plot = plot_object,
    width = width,
    height = height,
    bg = "white"
  )
}

extract_survregbayes_lpml <- function(
    fit,
    model_label = "survregbayes model"
) {
  candidate_objects <- list(
    fit$cpo,
    fit$CPO,
    fit$Cpo,
    fit$lpml,
    fit$LPML
  )
  
  candidate_names <- c(
    "cpo",
    "CPO",
    "Cpo",
    "lpml",
    "LPML"
  )
  
  for (j in seq_along(candidate_objects)) {
    obj <- candidate_objects[[j]]
    
    if (is.null(obj)) {
      next
    }
    
    values <- suppressWarnings(
      as.numeric(obj)
    )
    
    values <- values[
      is.finite(values)
    ]
    
    if (length(values) == 1L) {
      return(values)
    }
    
    if (
      length(values) > 1L &&
      all(values > 0)
    ) {
      return(
        sum(
          log(values)
        )
      )
    }
  }
  
  stop(
    model_label,
    " does not contain an identifiable LPML or CPO vector. ",
    "Available components: ",
    paste(
      names(fit),
      collapse = ", "
    )
  )
}

extract_survregbayes_lppd <- function(
    fit,
    model_label = "survregbayes model"
) {
  if (
    "lppd" %in% names(fit) &&
    length(fit$lppd) == 1L &&
    is.finite(fit$lppd)
  ) {
    return(
      as.numeric(fit$lppd)
    )
  }
  
  if (
    all(
      c(
        "WAIC",
        "pWAIC"
      ) %in% names(fit)
    )
  ) {
    waic <- as.numeric(fit$WAIC)[1L]
    pwaic <- as.numeric(fit$pWAIC)[1L]
    
    if (
      is.finite(waic) &&
      is.finite(pwaic)
    ) {
      return(
        -waic / 2 + pwaic
      )
    }
  }
  
  NA_real_
}

extract_bscsm_vector <- function(
    fit,
    candidates,
    label
) {
  for (nm in candidates) {
    if (!nm %in% names(fit)) {
      next
    }
    
    value <- suppressWarnings(
      as.numeric(fit[[nm]])
    )
    
    if (
      length(value) > 0L &&
      any(is.finite(value))
    ) {
      return(value)
    }
  }
  
  posterior <- fit$posterior
  
  if (is.list(posterior)) {
    for (nm in candidates) {
      if (!nm %in% names(posterior)) {
        next
      }
      
      value <- suppressWarnings(
        as.numeric(posterior[[nm]])
      )
      
      if (
        length(value) > 0L &&
        any(is.finite(value))
      ) {
        return(value)
      }
    }
  }
  
  stop(
    "Could not extract ",
    label,
    ". Candidates examined: ",
    paste(
      candidates,
      collapse = ", "
    )
  )
}

as_draw_matrix <- function(
    object,
    label
) {
  if (is.null(object)) {
    stop(label, " is NULL.")
  }
  
  if (
    is.matrix(object) ||
    is.data.frame(object)
  ) {
    out <- as.matrix(object)
    storage.mode(out) <- "double"
    return(out)
  }
  
  if (
    is.atomic(object) &&
    is.null(dim(object))
  ) {
    out <- matrix(
      as.numeric(object),
      ncol = 1L
    )
    return(out)
  }
  
  if (is.list(object)) {
    if (length(object) == 0L) {
      stop(label, " is an empty list.")
    }
    
    if (
      all(
        vapply(
          object,
          is.atomic,
          logical(1)
        )
      )
    ) {
      lengths_object <- lengths(object)
      
      if (
        length(
          unique(lengths_object)
        ) == 1L
      ) {
        out <- do.call(
          rbind,
          lapply(
            object,
            as.numeric
          )
        )
        
        storage.mode(out) <- "double"
        return(out)
      }
    }
    
    matrices <- lapply(
      object,
      function(x) {
        if (
          is.matrix(x) ||
          is.data.frame(x)
        ) {
          return(
            as.matrix(x)
          )
        }
        
        if (is.atomic(x)) {
          return(
            matrix(
              as.numeric(x),
              nrow = 1L
            )
          )
        }
        
        NULL
      }
    )
    
    matrices <- Filter(
      Negate(is.null),
      matrices
    )
    
    if (length(matrices) > 0L) {
      ncol_values <- vapply(
        matrices,
        ncol,
        integer(1)
      )
      
      if (
        length(
          unique(ncol_values)
        ) == 1L
      ) {
        out <- do.call(
          rbind,
          matrices
        )
        
        storage.mode(out) <- "double"
        return(out)
      }
    }
  }
  
  stop(
    "Could not standardize ",
    label,
    " as a posterior-draw matrix."
  )
}


# ============================================================
# 2. Prepare the common complete-case dataset
# ============================================================

if (!exists("seer_nm_working")) {
  stop(
    "Object `seer_nm_working` was not created by ",
    "`RealData_SEER_260512.R`."
  )
}

required_raw <- c(
  "FIPS",
  "time_months",
  "event",
  "sex",
  "race",
  "stage",
  "radiation",
  "surgery"
)

missing_raw <- setdiff(
  required_raw,
  names(seer_nm_working)
)

if (length(missing_raw) > 0L) {
  stop(
    "Missing required variables: ",
    paste(
      missing_raw,
      collapse = ", "
    )
  )
}

age_source <- first_existing_name(
  seer_nm_working,
  c(
    "age_at_diagnosis",
    "age",
    "age_lower",
    "age_group",
    "age_ind"
  )
)

year_source <- first_existing_name(
  seer_nm_working,
  c(
    "Year of diagnosis"
  )
)

if (is.na(age_source)) {
  stop(
    "No age variable was found. Checked: ",
    "age_at_diagnosis, age, age_lower, age_group, age_ind."
  )
}

if (is.na(year_source)) {
  stop(
    "No diagnosis-year variable was found. Checked: ",
    "`Year of diagnosis`."
  )
}

cat(
  "Age source variable: ",
  age_source,
  "\n",
  "Diagnosis-year source variable: ",
  year_source,
  "\n",
  sep = ""
)

radiation_received_levels <- c(
  "Beam radiation",
  "Combination of beam with implants or isotopes",
  "Radiation, NOS  method or source not specified",
  "Radioactive implants (includes brachytherapy) (1988+)",
  "Radioisotopes (1988+)"
)

radiation_no_levels <- c(
  "None/Unknown",
  "No radiation and/or cancer-directed surgery"
)

radiation_excluded_levels <- c(
  "Recommended, unknown if administered",
  "Refused (1988+)"
)

age_raw <- seer_nm_working[[age_source]]
year_raw <- seer_nm_working[[year_source]]

diagnosis_year_numeric <- safe_integer(
  year_raw
)

if (age_source == "age_ind") {
  age_ind_precomputed <- safe_integer(
    age_raw
  )
  
  age_numeric <- rep(
    NA_real_,
    length(age_ind_precomputed)
  )
} else {
  age_numeric <- safe_numeric(
    age_raw
  )
  
  age_ind_precomputed <- rep(
    NA_integer_,
    length(age_numeric)
  )
}

dat0 <- seer_nm_working %>%
  mutate(
    FIPS = safe_integer(FIPS),
    
    time = safe_numeric(
      time_months
    ),
    
    status = safe_integer(
      event
    ),
    
    sex = factor(
      sex
    ),
    
    race = factor(
      race
    ),
    
    stage = factor(
      stage
    ),
    
    diagnosis_year = factor(
      diagnosis_year_numeric,
      levels = sort(
        unique(
          diagnosis_year_numeric[
            !is.na(
              diagnosis_year_numeric
            )
          ]
        )
      )
    ),
    
    radiation_original =
      as.character(
        radiation
      ),
    
    radiation_yes = case_when(
      radiation_original %in%
        radiation_received_levels ~ 1L,
      
      radiation_original %in%
        radiation_no_levels ~ 0L,
      
      radiation_original %in%
        radiation_excluded_levels ~ NA_integer_,
      
      TRUE ~ NA_integer_
    ),
    
    surgery_original =
      as.character(
        surgery
      ),
    
    surgery_yes = case_when(
      is.na(
        surgery_original
      ) ~ NA_integer_,
      
      surgery_original %in%
        c(
          "00",
          "0",
          "99"
        ) ~ 0L,
      
      TRUE ~ 1L
    ),
    
    age_numeric = age_numeric,
    
    age_ind = case_when(
      age_source == "age_ind" ~
        age_ind_precomputed,
      
      is.finite(
        age_numeric
      ) ~
        as.integer(
          age_numeric >= 75
        ),
      
      TRUE ~ NA_integer_
    )
  )

# If age_group is categorical, recover age_ind from its label.
if (age_source == "age_group") {
  age_group_chr <-
    as.character(
      seer_nm_working[[age_source]]
    )
  
  dat0 <- dat0 %>%
    mutate(
      age_ind = case_when(
        str_detect(
          age_group_chr,
          regex(
            "75|older|over",
            ignore_case = TRUE
          )
        ) ~ 1L,
        
        !is.na(
          age_group_chr
        ) ~ 0L,
        
        TRUE ~ NA_integer_
      )
    )
}

# Create the final common complete-case analysis sample.
dat <- dat0 %>%
  filter(
    !is.na(FIPS),
    is.finite(time),
    time > 0,
    status %in% c(
      0L,
      1L
    ),
    !is.na(sex),
    !is.na(race),
    !is.na(stage),
    !is.na(diagnosis_year),
    radiation_yes %in% c(
      0L,
      1L
    ),
    surgery_yes %in% c(
      0L,
      1L
    ),
    age_ind %in% c(
      0L,
      1L
    )
  ) %>%
  droplevels()

if (nrow(dat) == 0L) {
  stop(
    "No observations remain after complete-case filtering."
  )
}

# ============================================================
# Set and validate common reference categories
# ============================================================

required_sex_reference <- "Female"
required_race_reference <- "White"
required_stage_reference <- "Localized only"
required_year_reference <- "2010"

if (
  !required_sex_reference %in%
  levels(dat$sex)
) {
  stop(
    paste0(
      "The requested sex reference category, `",
      required_sex_reference,
      "`, is not present in the final analysis sample.\n",
      "Observed sex levels: ",
      paste(
        levels(dat$sex),
        collapse = ", "
      )
    )
  )
}

if (
  !required_race_reference %in%
  levels(dat$race)
) {
  stop(
    paste0(
      "The requested race reference category, `",
      required_race_reference,
      "`, is not present in the final analysis sample.\n",
      "Observed race levels: ",
      paste(
        levels(dat$race),
        collapse = ", "
      )
    )
  )
}

if (
  !required_stage_reference %in%
  levels(dat$stage)
) {
  stop(
    paste0(
      "The requested stage reference category, `",
      required_stage_reference,
      "`, is not present in the final analysis sample.\n",
      "Observed stage levels: ",
      paste(
        levels(dat$stage),
        collapse = ", "
      )
    )
  )
}

if (
  !required_year_reference %in%
  levels(dat$diagnosis_year)
) {
  stop(
    paste0(
      "Diagnosis year ",
      required_year_reference,
      " is not present in the final complete-case sample ",
      "and therefore cannot be used as the reference category.\n",
      "Observed diagnosis-year levels: ",
      paste(
        levels(dat$diagnosis_year),
        collapse = ", "
      )
    )
  )
}

dat <- dat %>%
  mutate(
    sex = relevel(
      droplevels(
        factor(sex)
      ),
      ref = required_sex_reference
    ),
    
    race = relevel(
      droplevels(
        factor(race)
      ),
      ref = required_race_reference
    ),
    
    stage = relevel(
      droplevels(
        factor(stage)
      ),
      ref = required_stage_reference
    ),
    
    diagnosis_year = relevel(
      droplevels(
        factor(diagnosis_year)
      ),
      ref = required_year_reference
    )
  )

reference_category_check <- tibble(
  variable = c(
    "Sex",
    "Race",
    "Summary stage",
    "Diagnosis year"
  ),
  
  reference_category = c(
    levels(dat$sex)[1L],
    levels(dat$race)[1L],
    levels(dat$stage)[1L],
    levels(dat$diagnosis_year)[1L]
  )
)

cat(
  "\nReference categories used by all three models:\n"
)

print(
  reference_category_check,
  n = Inf
)

if (
  !identical(
    levels(dat$sex)[1L],
    required_sex_reference
  )
) {
  stop(
    "Sex reference validation failed: Female is not the first level."
  )
}

if (
  !identical(
    levels(dat$race)[1L],
    required_race_reference
  )
) {
  stop(
    "Race reference validation failed: White is not the first level."
  )
}

if (
  !identical(
    levels(dat$stage)[1L],
    required_stage_reference
  )
) {
  stop(
    paste0(
      "Stage reference validation failed: ",
      "Localized only is not the first level."
    )
  )
}

if (
  !identical(
    levels(dat$diagnosis_year)[1L],
    required_year_reference
  )
) {
  stop(
    "Diagnosis-year reference validation failed: 2010 is not the first level."
  )
}

if (
  n_distinct(
    dat$age_ind
  ) != 2L
) {
  stop(
    "Both age groups are required, but observed age_ind values are: ",
    paste(
      sort(
        unique(
          dat$age_ind
        )
      ),
      collapse = ", "
    )
  )
}

cat(
  "\nCommon analysis sample\n",
  "Patients: ",
  format(
    nrow(dat),
    big.mark = ","
  ),
  "\nEvents: ",
  format(
    sum(
      dat$status
    ),
    big.mark = ","
  ),
  "\nObserved counties: ",
  n_distinct(
    dat$FIPS
  ),
  "\n",
  sep = ""
)

cat(
  "\nAge >= 75 distribution\n"
)

print(
  table(
    dat$age_ind,
    useNA = "ifany"
  )
)

cat(
  "\nRace distribution with White as reference\n"
)

print(
  table(
    dat$race,
    useNA = "ifany"
  )
)

cat(
  "\nStage distribution with Localized only as reference\n"
)

print(
  table(
    dat$stage,
    useNA = "ifany"
  )
)

write_csv(
  dat,
  file.path(
    bscsm_outdir,
    "seer_nm_age75_common_analysis_dataset.csv"
  )
)

# ============================================================
# 3. County key, map, adjacency, and distance matrix
# ============================================================

county_key <- dat %>%
  distinct(FIPS) %>%
  arrange(FIPS) %>%
  mutate(
    county_id = row_number()
  )

dat <- dat %>%
  left_join(
    county_key,
    by = "FIPS"
  ) %>%
  arrange(
    county_id,
    time
  )

nm_shape_all <- counties(
  state = "NM",
  year = 2023,
  cb = TRUE
) %>%
  st_as_sf() %>%
  mutate(
    FIPS = safe_integer(GEOID)
  )

nm_shape <- nm_shape_all %>%
  filter(
    FIPS %in% county_key$FIPS
  ) %>%
  left_join(
    county_key,
    by = "FIPS"
  ) %>%
  arrange(county_id)

unmapped_fips <- setdiff(
  county_key$FIPS,
  nm_shape$FIPS
)

if (length(unmapped_fips) > 0L) {
  stop(
    "The following analysis FIPS codes were not found in ",
    "the New Mexico county shapefile: ",
    paste(
      unmapped_fips,
      collapse = ", "
    )
  )
}

if (nrow(nm_shape) != nrow(county_key)) {
  stop(
    "The number of mapped counties does not equal ",
    "the number of analysis counties."
  )
}

nb_nm <- poly2nb(
  nm_shape,
  queen = TRUE,
  row.names = nm_shape$county_id
)

W <- nb2mat(
  nb_nm,
  style = "B",
  zero.policy = TRUE
)

diag(W) <- 0

if (!isTRUE(
  all.equal(
    W,
    t(W)
  )
)) {
  stop(
    "The adjacency matrix W is not symmetric."
  )
}

isolated_counties <- which(
  rowSums(W) == 0
)

if (length(isolated_counties) > 0L) {
  isolated_fips <-
    county_key$FIPS[
      isolated_counties
    ]
  
  stop(
    "The analysis-specific adjacency graph contains isolated ",
    "counties, which is not allowed by the CAR/ICAR models. ",
    "County IDs: ",
    paste(
      isolated_counties,
      collapse = ", "
    ),
    "; FIPS: ",
    paste(
      isolated_fips,
      collapse = ", "
    ),
    ". Consider retaining all 33 counties in the graph or ",
    "dropping unsupported isolated counties before fitting."
  )
}

D_degree <- diag(
  rowSums(W)
)

Q <- D_degree - W

coords_nm <- nm_shape %>%
  arrange(county_id) %>%
  st_transform(5070) %>%
  st_centroid() %>%
  st_coordinates() %>%
  as.data.frame() %>%
  transmute(
    x = X,
    y = Y
  )

D_all_nm <- precompute_distances(
  coords_nm
)

stopifnot(
  nrow(W) == nrow(county_key),
  ncol(W) == nrow(county_key),
  nrow(coords_nm) == nrow(county_key),
  nrow(D_all_nm) == nrow(county_key)
)

write_csv(
  county_key,
  file.path(
    bscsm_outdir,
    "seer_nm_age75_county_key.csv"
  )
)


# ============================================================
# 4. Common model formula
# ============================================================

common_formula <-
  Surv(
    time,
    status
  ) ~
  age_ind +
  sex +
  race +
  stage +
  diagnosis_year +
  radiation_yes +
  surgery_yes

cat(
  "\nCommon candidate-model formula:\n"
)

print(
  common_formula
)


# ============================================================
# 5. Bayesian non-spatial Weibull PH model
# ============================================================

set.seed(
  base_seed_bscsm + 10L
)

fit_bayes_weibull <- survregbayes(
  formula = common_formula,
  data = dat,
  survmodel = "PH",
  dist = "weibull",
  mcmc = list(
    nburn = surv_nburn,
    nsave = surv_nsave,
    nskip = surv_nskip,
    ndisplay = surv_ndisplay
  ),
  InitParamMCMC = TRUE,
  scale.designX = TRUE
)

saveRDS(
  fit_bayes_weibull,
  file.path(
    bscsm_outdir,
    "fit_bayes_weibull_age75.rds"
  )
)

capture.output(
  summary(
    fit_bayes_weibull
  ),
  file = file.path(
    bscsm_outdir,
    "summary_nonspatial_weibull_age75.txt"
  )
)


# ============================================================
# 6. Bayesian spatial CAR Weibull PH model
# ============================================================

dat_car <- dat %>%
  arrange(
    county_id,
    time
  )

car_formula <-
  Surv(
    time,
    status
  ) ~
  age_ind +
  sex +
  race +
  stage +
  diagnosis_year +
  radiation_yes +
  surgery_yes +
  frailtyprior(
    "car",
    county_id
  )

set.seed(
  base_seed_bscsm + 20L
)

fit_car_weibull <- survregbayes(
  formula = car_formula,
  data = dat_car,
  survmodel = "PH",
  dist = "weibull",
  mcmc = list(
    nburn = surv_nburn,
    nsave = surv_nsave,
    nskip = surv_nskip,
    ndisplay = surv_ndisplay
  ),
  Proximity = W,
  InitParamMCMC = TRUE,
  scale.designX = TRUE
)

saveRDS(
  fit_car_weibull,
  file.path(
    bscsm_outdir,
    "fit_car_weibull_age75.rds"
  )
)

capture.output(
  summary(
    fit_car_weibull
  ),
  file = file.path(
    bscsm_outdir,
    "summary_spatial_car_weibull_age75.txt"
  )
)


# ============================================================
# 7. BSCSM data object
# ============================================================

dat_bscsm <- dat %>%
  arrange(
    county_id,
    time
  )

# age_ind is the varying coefficient x.
# Therefore age_ind must not appear in Z.
# Diagnosis year enters Z as a factor with 2010 as reference.
Z_full <- model.matrix(
  ~
    sex +
    race +
    stage +
    diagnosis_year +
    radiation_yes +
    surgery_yes,
  data = dat_bscsm
)

Z_mat <- Z_full[
  ,
  colnames(Z_full) != "(Intercept)",
  drop = FALSE
]

if (
  any(
    grepl(
      "age_ind",
      colnames(Z_mat),
      fixed = TRUE
    )
  )
) {
  stop(
    "age_ind was incorrectly included in Z."
  )
}

if (ncol(Z_mat) == 0L) {
  stop(
    "The BSCSM fixed-effect design matrix Z has zero columns."
  )
}

if (
  anyNA(Z_mat) ||
  any(!is.finite(Z_mat))
) {
  stop(
    "The BSCSM fixed-effect design matrix contains ",
    "missing or non-finite values."
  )
}

cat(
  "\nBSCSM fixed-effect columns retained in Z:\n"
)

print(
  colnames(Z_mat)
)

row_index <- split(
  seq_len(
    nrow(dat_bscsm)
  ),
  dat_bscsm$county_id
)

expected_county_names <-
  as.character(
    seq_len(
      nrow(county_key)
    )
  )

if (
  !identical(
    names(row_index),
    expected_county_names
  )
) {
  stop(
    "County IDs in row_index do not equal 1, ..., m."
  )
}

x_list <- lapply(
  row_index,
  function(ind) {
    as.numeric(
      dat_bscsm$age_ind[ind]
    )
  }
)

Z_list <- lapply(
  row_index,
  function(ind) {
    as.matrix(
      Z_mat[
        ind,
        ,
        drop = FALSE
      ]
    )
  }
)

t_list <- lapply(
  row_index,
  function(ind) {
    as.numeric(
      dat_bscsm$time[ind]
    )
  }
)

delta_list <- lapply(
  row_index,
  function(ind) {
    as.numeric(
      dat_bscsm$status[ind]
    )
  }
)

logt_list <- lapply(
  t_list,
  function(x) {
    log(
      pmax(
        x,
        1e-8
      )
    )
  }
)

n_i <- vapply(
  row_index,
  length,
  integer(1)
)

m_counties <- nrow(
  county_key
)

n_subjects <- nrow(
  dat_bscsm
)

stopifnot(
  length(n_i) == m_counties,
  sum(n_i) == n_subjects,
  length(x_list) == m_counties,
  length(Z_list) == m_counties,
  length(t_list) == m_counties,
  length(delta_list) == m_counties,
  length(logt_list) == m_counties,
  nrow(coords_nm) == m_counties,
  nrow(W) == m_counties,
  nrow(D_all_nm) == m_counties,
  sum(lengths(x_list)) == n_subjects,
  sum(lengths(t_list)) == n_subjects,
  sum(lengths(delta_list)) == n_subjects,
  sum(
    vapply(
      Z_list,
      nrow,
      integer(1)
    )
  ) == n_subjects
)

x_unlisted <- unlist(
  x_list,
  use.names = FALSE
)

if (
  !isTRUE(
    all.equal(
      x_unlisted,
      dat_bscsm$age_ind,
      tolerance = 0
    )
  )
) {
  stop(
    "The county-split age indicator is not aligned ",
    "with dat_bscsm."
  )
}

county_age_support <- dat_bscsm %>%
  group_by(
    county_id,
    FIPS
  ) %>%
  summarise(
    n = n(),
    events = sum(status),
    n_age_under_75 =
      sum(age_ind == 0L),
    n_age_75_plus =
      sum(age_ind == 1L),
    has_both_age_groups =
      n_distinct(age_ind) == 2L,
    .groups = "drop"
  )

print(
  county_age_support,
  n = Inf
)

write_csv(
  county_age_support,
  file.path(
    bscsm_outdir,
    "seer_nm_age75_county_support.csv"
  )
)

bscsm_dat_nm <- list(
  m = m_counties,
  
  n_i = as.integer(
    n_i
  ),
  
  coords = coords_nm,
  
  W = Matrix(
    W,
    sparse = TRUE
  ),
  
  C = Matrix(
    Q,
    sparse = TRUE
  ),
  
  D_all = D_all_nm,
  
  deg = as.numeric(
    rowSums(W)
  ),
  
  x = x_list,
  
  Z = Z_list,
  
  t = t_list,
  
  delta = delta_list,
  
  logt = logt_list,
  
  p = ncol(Z_mat),
  
  enforce_contiguity = TRUE
)

saveRDS(
  bscsm_dat_nm,
  file.path(
    bscsm_outdir,
    "bscsm_dat_nm_age75.rds"
  )
)


# ============================================================
# 8. BSCSM initialization and fitting
# ============================================================

county_information <- county_age_support %>%
  mutate(
    minimum_age_group_n = pmin(
      n_age_under_75,
      n_age_75_plus
    ),
    
    information_score =
      minimum_age_group_n +
      0.25 * events
  ) %>%
  arrange(
    desc(
      information_score
    )
  )

choose_spread_centers <- function(
    candidate_ids,
    D_all,
    K
) {
  candidate_ids <- unique(
    as.integer(candidate_ids)
  )
  
  if (length(candidate_ids) < K) {
    stop(
      "Not enough candidate counties ",
      "to choose ",
      K,
      " initial centers."
    )
  }
  
  selected <- candidate_ids[1L]
  
  while (length(selected) < K) {
    remaining <- setdiff(
      candidate_ids,
      selected
    )
    
    min_distance <- vapply(
      remaining,
      function(id) {
        min(
          D_all[
            id,
            selected,
            drop = TRUE
          ]
        )
      },
      numeric(1)
    )
    
    selected <- c(
      selected,
      remaining[
        which.max(
          min_distance
        )
      ]
    )
  }
  
  selected
}

K_init <- min(
  3L,
  m_counties
)

centers_init <- choose_spread_centers(
  candidate_ids =
    county_information$county_id,
  
  D_all = D_all_nm,
  
  K = K_init
)

cat(
  "\nInitial BSCSM center counties:",
  paste(
    centers_init,
    collapse = ", "
  ),
  "\n"
)

gc()

time_start_bscsm <- Sys.time()

fit_bscsm_nm <- run_n_chains(
  data = bscsm_dat_nm,
  n_chains = n_chains_bscsm,
  parallel_chains = parallel_chains,
  n_iter = n_iter_bscsm,
  burn = burn_bscsm,
  base_seed = base_seed_bscsm,
  centers_init = centers_init,
  thin = thin_bscsm
)

time_end_bscsm <- Sys.time()

runtime_bscsm_min <- as.numeric(
  difftime(
    time_end_bscsm,
    time_start_bscsm,
    units = "mins"
  )
)

cat(
  "\nBSCSM runtime in minutes:",
  runtime_bscsm_min,
  "\n"
)

saveRDS(
  fit_bscsm_nm,
  file.path(
    bscsm_outdir,
    "fit_bscsm_nm_age75.rds"
  )
)


# ============================================================
# 9. Posterior K diagnostics
# ============================================================

if (!"K" %in% names(fit_bscsm_nm)) {
  stop(
    "fit_bscsm_nm does not contain posterior K draws."
  )
}

K_draws <- safe_integer(
  fit_bscsm_nm$K
)

K_draws <- K_draws[
  is.finite(K_draws)
]

if (length(K_draws) == 0L) {
  stop(
    "No valid posterior K draws were found."
  )
}

K_table <- as.data.frame(
  table(
    K = K_draws
  ),
  stringsAsFactors = FALSE
) %>%
  tibble::as_tibble() %>%
  dplyr::rename(
    n = Freq
  ) %>%
  dplyr::mutate(
    K = as.integer(
      as.character(K)
    ),
    
    n = as.integer(n),
    
    posterior_probability =
      n / sum(n)
  ) %>%
  dplyr::arrange(K)

names(K_table)[
  names(K_table) == "Freq"
] <- "n"

if (!"n" %in% names(K_table)) {
  names(K_table)[2L] <- "n"
  
  K_table <- K_table %>%
    mutate(
      posterior_probability =
        n / sum(n)
    )
}

print(
  K_table,
  n = Inf
)

write_csv(
  K_table,
  file.path(
    bscsm_outdir,
    "bscsm_age75_posterior_distribution_K.csv"
  )
)

Khat_bscsm <- K_table %>%
  arrange(
    desc(
      posterior_probability
    ),
    K
  ) %>%
  slice(1L) %>%
  pull(K)

prob_K1 <- K_table %>%
  filter(K == 1L) %>%
  summarise(
    probability = sum(
      posterior_probability
    )
  ) %>%
  pull(probability)

if (
  length(prob_K1) == 0L ||
  is.na(prob_K1)
) {
  prob_K1 <- 0
}

cat(
  "\nPosterior modal K:",
  Khat_bscsm,
  "\nPosterior probability K = 1:",
  prob_K1,
  "\n"
)

p_K_trace <- ggplot(
  tibble(
    saved_iteration =
      seq_along(K_draws),
    
    K = K_draws
  ),
  aes(
    x = saved_iteration,
    y = K
  )
) +
  geom_line(
    linewidth = 0.35
  ) +
  labs(
    x = "Saved iteration",
    y = "Number of clusters K",
    title = "BSCSM posterior trace of K"
  ) +
  theme_classic(
    base_size = 13
  )

save_plot_both(
  p_K_trace,
  "bscsm_age75_K_trace",
  width = 8,
  height = 5
)

p_K_posterior <- ggplot(
  K_table,
  aes(
    x = factor(K),
    y = posterior_probability
  )
) +
  geom_col() +
  scale_y_continuous(
    labels =
      scales::percent_format(
        accuracy = 1
      )
  ) +
  labs(
    x = "Number of clusters K",
    y = "Posterior probability",
    title = "Posterior distribution of K"
  ) +
  theme_classic(
    base_size = 13
  )

save_plot_both(
  p_K_posterior,
  "bscsm_age75_K_posterior",
  width = 7,
  height = 5
)


# ============================================================
# 10. Posterior similarity matrix and partition
# ============================================================

S_bscsm <- similarity_matrix(
  samples = fit_bscsm_nm,
  m = bscsm_dat_nm$m
)

saveRDS(
  S_bscsm,
  file.path(
    bscsm_outdir,
    "bscsm_age75_posterior_similarity_matrix.rds"
  )
)

Ghat_bscsm_raw <- spectral_partition(
  S = S_bscsm,
  Khat = Khat_bscsm
)

if (is.list(Ghat_bscsm_raw)) {
  bscsm_cluster_label <- rep(
    NA_integer_,
    bscsm_dat_nm$m
  )
  
  for (
    k in seq_along(
      Ghat_bscsm_raw
    )
  ) {
    bscsm_cluster_label[
      Ghat_bscsm_raw[[k]]
    ] <- k
  }
} else {
  bscsm_cluster_label <-
    as.integer(
      Ghat_bscsm_raw
    )
}

if (
  length(bscsm_cluster_label) !=
  bscsm_dat_nm$m ||
  anyNA(bscsm_cluster_label)
) {
  stop(
    "The estimated BSCSM partition is invalid."
  )
}

bscsm_cluster_map <- tibble(
  county_id =
    seq_len(
      bscsm_dat_nm$m
    ),
  
  bscsm_cluster =
    bscsm_cluster_label
) %>%
  left_join(
    county_key,
    by = "county_id"
  )

write_csv(
  bscsm_cluster_map,
  file.path(
    bscsm_outdir,
    "bscsm_age75_cluster_map.csv"
  )
)

similarity_long <- as.data.frame(
  as.table(
    S_bscsm
  )
) %>%
  transmute(
    county_id_1 =
      as.integer(Var1),
    
    county_id_2 =
      as.integer(Var2),
    
    probability = Freq
  )

p_similarity <- ggplot(
  similarity_long,
  aes(
    x = county_id_1,
    y = county_id_2,
    fill = probability
  )
) +
  geom_tile() +
  scale_fill_viridis_c(
    limits = c(0, 1),
    name =
      "Co-clustering\nprobability"
  ) +
  coord_equal() +
  labs(
    x = "County ID",
    y = "County ID",
    title =
      "BSCSM posterior similarity matrix"
  ) +
  theme_classic(
    base_size = 12
  )

save_plot_both(
  p_similarity,
  "bscsm_age75_posterior_similarity_matrix",
  width = 8,
  height = 7
)


# ============================================================
# 11. County-specific age-effect summaries
# ============================================================

if (!"beta_loc" %in% names(fit_bscsm_nm)) {
  stop(
    "fit_bscsm_nm does not contain beta_loc."
  )
}

beta_loc_mat <- as_draw_matrix(
  fit_bscsm_nm$beta_loc,
  "fit_bscsm_nm$beta_loc"
)

if (
  ncol(beta_loc_mat) !=
  bscsm_dat_nm$m &&
  nrow(beta_loc_mat) ==
  bscsm_dat_nm$m
) {
  beta_loc_mat <- t(
    beta_loc_mat
  )
}

if (
  ncol(beta_loc_mat) !=
  bscsm_dat_nm$m
) {
  stop(
    "beta_loc has ",
    ncol(beta_loc_mat),
    " columns, but the model has ",
    bscsm_dat_nm$m,
    " counties."
  )
}

bscsm_beta_summary <- tibble(
  county_id =
    seq_len(
      bscsm_dat_nm$m
    ),
  
  beta_age75_mean =
    colMeans(
      beta_loc_mat,
      na.rm = TRUE
    ),
  
  beta_age75_median =
    apply(
      beta_loc_mat,
      2,
      median,
      na.rm = TRUE
    ),
  
  beta_age75_lower =
    apply(
      beta_loc_mat,
      2,
      quantile,
      probs = 0.025,
      na.rm = TRUE,
      names = FALSE
    ),
  
  beta_age75_upper =
    apply(
      beta_loc_mat,
      2,
      quantile,
      probs = 0.975,
      na.rm = TRUE,
      names = FALSE
    ),
  
  hazard_ratio_age75_median =
    exp(
      beta_age75_median
    ),
  
  hazard_ratio_age75_lower =
    exp(
      beta_age75_lower
    ),
  
  hazard_ratio_age75_upper =
    exp(
      beta_age75_upper
    ),
  
  probability_beta_positive =
    colMeans(
      beta_loc_mat > 0,
      na.rm = TRUE
    )
) %>%
  left_join(
    county_key,
    by = "county_id"
  ) %>%
  left_join(
    bscsm_cluster_map,
    by = c(
      "county_id",
      "FIPS"
    )
  )

write_csv(
  bscsm_beta_summary,
  file.path(
    bscsm_outdir,
    "bscsm_age75_beta_location_summary.csv"
  )
)

cluster_beta_summary <- bscsm_beta_summary %>%
  group_by(
    bscsm_cluster
  ) %>%
  summarise(
    n_counties = n(),
    
    median_log_hazard =
      median(
        beta_age75_median,
        na.rm = TRUE
      ),
    
    minimum_log_hazard =
      min(
        beta_age75_median,
        na.rm = TRUE
      ),
    
    maximum_log_hazard =
      max(
        beta_age75_median,
        na.rm = TRUE
      ),
    
    median_hazard_ratio =
      median(
        hazard_ratio_age75_median,
        na.rm = TRUE
      ),
    
    .groups = "drop"
  )

write_csv(
  cluster_beta_summary,
  file.path(
    bscsm_outdir,
    "bscsm_age75_cluster_beta_summary.csv"
  )
)


# ============================================================
# 12. Maps
# ============================================================

nm_map_results <- nm_shape %>%
  left_join(
    bscsm_beta_summary,
    by = c(
      "FIPS",
      "county_id"
    )
  )

p_clusters <- ggplot(
  nm_map_results
) +
  geom_sf(
    aes(
      fill = factor(
        bscsm_cluster
      )
    ),
    color = "white",
    linewidth = 0.35
  ) +
  geom_sf_text(
    aes(
      label = bscsm_cluster
    ),
    size = 3.1,
    fontface = "bold"
  ) +
  labs(
    title =
      "BSCSM Estimated County Clusters",
    
    subtitle = paste0(
      "Age 75-or-older coefficient; modal K = ",
      Khat_bscsm,
      "; P(K = 1) = ",
      sprintf(
        "%.3f",
        prob_K1
      )
    ),
    
    fill = "Cluster"
  ) +
  coord_sf(
    datum = NA
  ) +
  theme_void(
    base_size = 13
  )

save_plot_both(
  p_clusters,
  "bscsm_age75_estimated_county_clusters",
  width = 8,
  height = 6
)

effect_limits <- range(
  c(
    bscsm_beta_summary$beta_age75_lower,
    bscsm_beta_summary$beta_age75_upper
  ),
  finite = TRUE
)

p_beta <- ggplot(
  nm_map_results
) +
  geom_sf(
    aes(
      fill = beta_age75_median
    ),
    color = "white",
    linewidth = 0.35
  ) +
  scale_fill_gradient2(
    midpoint = 0,
    limits = effect_limits,
    oob = scales::squish,
    name =
      "Posterior median\nlog-hazard effect"
  ) +
  labs(
    title =
      "County-Specific Age 75-or-Older Association",
    
    subtitle =
      "BSCSM posterior median log-hazard coefficient"
  ) +
  coord_sf(
    datum = NA
  ) +
  theme_void(
    base_size = 13
  )

save_plot_both(
  p_beta,
  "bscsm_age75_beta_map",
  width = 8,
  height = 6
)

p_hr <- ggplot(
  nm_map_results
) +
  geom_sf(
    aes(
      fill =
        hazard_ratio_age75_median
    ),
    color = "white",
    linewidth = 0.35
  ) +
  scale_fill_gradient2(
    midpoint = 1,
    oob = scales::squish,
    name =
      "Posterior median\nhazard ratio"
  ) +
  labs(
    title =
      "County-Specific Age 75-or-Older Hazard Ratio",
    
    subtitle =
      "BSCSM posterior median"
  ) +
  coord_sf(
    datum = NA
  ) +
  theme_void(
    base_size = 13
  )

save_plot_both(
  p_hr,
  "bscsm_age75_hazard_ratio_map",
  width = 8,
  height = 6
)

# ============================================================
# 14. Run summary and save the complete analysis workspace
# ============================================================

analysis_summary <- list(
  output_directory = bscsm_outdir,
  
  n_subjects = nrow(dat),
  
  n_events = sum(dat$status),
  
  n_counties = nrow(county_key),
  
  age_source = age_source,
  
  diagnosis_year_source = year_source,
  
  diagnosis_year_reference = "2010",
  
  mcmc_settings = list(
    n_chains = n_chains_bscsm,
    parallel_chains = parallel_chains,
    n_iter = n_iter_bscsm,
    burn = burn_bscsm,
    thin = thin_bscsm,
    base_seed = base_seed_bscsm
  ),
  
  runtime_bscsm_minutes =
    runtime_bscsm_min,
  
  posterior_modal_K =
    Khat_bscsm,
  
  posterior_probability_K1 =
    prob_K1,
  
  model_comparison =
    model_comparison
)

saveRDS(
  analysis_summary,
  file.path(
    bscsm_outdir,
    "seer_nm_age75_analysis_summary.rds"
  )
)

save(
  dat,
  dat_bscsm,
  county_key,
  nm_shape,
  W,
  Q,
  coords_nm,
  D_all_nm,
  bscsm_dat_nm,
  fit_bayes_weibull,
  fit_car_weibull,
  fit_bscsm_nm,
  K_table,
  Khat_bscsm,
  prob_K1,
  S_bscsm,
  bscsm_cluster_map,
  bscsm_beta_summary,
  cluster_beta_summary,
  model_comparison,
  file = file.path(
    bscsm_outdir,
    "seer_nm_age75_complete_analysis.RData"
  )
)

capture.output(
  sessionInfo(),
  file = file.path(
    bscsm_outdir,
    "sessionInfo.txt"
  )
)

cat(
  "\n============================================================\n",
  "New Mexico age >= 75 BSCSM analysis completed.\n",
  "Output directory:\n",
  bscsm_outdir,
  "\n============================================================\n",
  sep = ""
)


# ============================================================
# 15. Output scripts
# ============================================================
#
source("Disease Mapping.R")
source("Age-75-stratified descriptive summary table.R")
source("SEER_post_processing_revised.R")
