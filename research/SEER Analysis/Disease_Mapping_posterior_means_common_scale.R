# ============================================================
# Disease Mapping.R
#
# New Mexico SEER lung cancer analysis:
# BSCSM versus Bayesian spatial CAR Weibull model
#
# Six panels:
#   Top row:    BSCSM age >=75 effect | residual frailty | total effect
#   Bottom row: CAR age >=75 effect   | residual frailty | total effect
#
# All six panels display posterior means using ONE common
# diverging color scale and ONE common horizontal color bar
# at the bottom.
#
# Required objects in the current R workspace:
#   county_key
#   nm_shape
#   fit_car_weibull
#   fit_bscsm_nm
#
# At least one of the following should also be available:
#   bscsm_beta_summary
#   bscsm_cluster_map
#   fit_bscsm_nm$beta_loc
#
# Output directory:
#   bscsm_outdir, if it exists; otherwise getwd()
# ============================================================


# ============================================================
# 0. Packages
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(ggplot2)
  library(sf)
  library(patchwork)
  library(scales)
  library(grid)
})

output_directory <- if (
  exists("bscsm_outdir") &&
  is.character(bscsm_outdir) &&
  length(bscsm_outdir) == 1L
) {
  bscsm_outdir
} else {
  getwd()
}

dir.create(
  output_directory,
  recursive = TRUE,
  showWarnings = FALSE
)


# ============================================================
# 1. General helper functions
# ============================================================

safe_integer <- function(x) {
  suppressWarnings(
    as.integer(
      as.character(x)
    )
  )
}


first_existing_name <- function(
    object,
    candidates
) {
  hit <- candidates[
    candidates %in% names(object)
  ]

  if (length(hit) == 0L) {
    return(NA_character_)
  }

  hit[1L]
}


standardize_draw_matrix <- function(
    object,
    n_units,
    object_label
) {
  if (is.null(object)) {
    stop(object_label, " is NULL.")
  }

  if (is.data.frame(object)) {
    object <- as.matrix(object)
  }

  if (is.matrix(object)) {
    out <- object

    if (ncol(out) == n_units) {
      # posterior draws x counties
      out <- out
    } else if (nrow(out) == n_units) {
      # counties x posterior draws
      out <- t(out)
    } else {
      stop(
        object_label,
        " has dimensions ",
        paste(dim(out), collapse = " x "),
        ", but neither dimension equals the number of counties (",
        n_units,
        ")."
      )
    }

  } else if (is.list(object)) {
    if (length(object) == 0L) {
      stop(object_label, " is an empty list.")
    }

    element_lengths <- vapply(
      object,
      function(x) length(as.numeric(x)),
      integer(1)
    )

    if (!all(element_lengths == n_units)) {
      stop(
        "Elements of ",
        object_label,
        " do not all have length ",
        n_units,
        ". Observed lengths: ",
        paste(
          sort(unique(element_lengths)),
          collapse = ", "
        ),
        "."
      )
    }

    out <- do.call(
      rbind,
      lapply(
        object,
        as.numeric
      )
    )

  } else if (is.atomic(object)) {
    object <- as.numeric(object)

    if (length(object) %% n_units != 0L) {
      stop(
        "Length of ",
        object_label,
        " is not a multiple of ",
        n_units,
        "."
      )
    }

    out <- matrix(
      object,
      ncol = n_units,
      byrow = TRUE
    )

  } else {
    stop(
      "Unsupported storage type for ",
      object_label,
      ": ",
      paste(class(object), collapse = ", "),
      "."
    )
  }

  storage.mode(out) <- "double"

  if (ncol(out) != n_units) {
    stop(
      object_label,
      " could not be standardized to posterior draws x counties."
    )
  }

  out
}


center_each_draw <- function(draw_matrix) {
  sweep(
    draw_matrix,
    MARGIN = 1L,
    STATS = rowMeans(
      draw_matrix,
      na.rm = TRUE
    ),
    FUN = "-"
  )
}


posterior_county_summary <- function(
    draw_matrix,
    county_key_data,
    value_name
) {
  tibble(
    county_id = county_key_data$county_id,
    "{value_name}_mean" := colMeans(
      draw_matrix,
      na.rm = TRUE
    ),
    "{value_name}_median" := apply(
      draw_matrix,
      2L,
      median,
      na.rm = TRUE
    ),
    "{value_name}_lower" := apply(
      draw_matrix,
      2L,
      quantile,
      probs = 0.025,
      na.rm = TRUE,
      names = FALSE
    ),
    "{value_name}_upper" := apply(
      draw_matrix,
      2L,
      quantile,
      probs = 0.975,
      na.rm = TRUE,
      names = FALSE
    )
  ) %>%
    left_join(
      county_key_data,
      by = "county_id"
    )
}


get_coefficient_names <- function(fit) {
  candidate_names <- list(
    if (!is.null(fit$X)) colnames(fit$X) else NULL,
    if (!is.null(fit$beta)) rownames(fit$beta) else NULL,
    if (!is.null(fit$beta)) colnames(fit$beta) else NULL
  )

  candidate_names <- Filter(
    function(x) !is.null(x) && length(x) > 0L,
    candidate_names
  )

  if (length(candidate_names) == 0L) {
    stop(
      "Could not identify coefficient names from the fitted model."
    )
  }

  candidate_names[[1L]]
}


standardize_beta_draws <- function(
    beta_object,
    coefficient_names,
    object_label
) {
  beta_matrix <- as.matrix(beta_object)
  p <- length(coefficient_names)

  if (nrow(beta_matrix) == p) {
    out <- beta_matrix
  } else if (ncol(beta_matrix) == p) {
    out <- t(beta_matrix)
  } else {
    stop(
      object_label,
      " has dimensions ",
      paste(dim(beta_matrix), collapse = " x "),
      ", which are incompatible with ",
      p,
      " coefficient names."
    )
  }

  storage.mode(out) <- "double"
  rownames(out) <- coefficient_names

  out
}


find_age75_coefficient <- function(coefficient_names) {
  exact_candidates <- c(
    "age_ind",
    "age_ind1",
    "Age >=75",
    "Age >= 75",
    "age75",
    "age_75",
    "age75_yes"
  )

  exact_hit <- exact_candidates[
    exact_candidates %in% coefficient_names
  ]

  if (length(exact_hit) > 0L) {
    return(exact_hit[1L])
  }

  pattern_hits <- coefficient_names[
    grepl(
      pattern = "age.*(75|ind)|(^|_)age75($|_)",
      x = coefficient_names,
      ignore.case = TRUE
    )
  ]

  if (length(pattern_hits) == 1L) {
    return(pattern_hits)
  }

  stop(
    "The age >=75 coefficient could not be identified uniquely.\n",
    "Available coefficient names:\n",
    paste(coefficient_names, collapse = "\n")
  )
}


summarize_common_age_effect <- function(fit) {
  coefficient_names <- get_coefficient_names(fit)
  age_name <- find_age75_coefficient(coefficient_names)

  beta_matrix <- standardize_beta_draws(
    beta_object = fit$beta,
    coefficient_names = coefficient_names,
    object_label = "fit_car_weibull$beta"
  )

  age_draws <- as.numeric(
    beta_matrix[age_name, ]
  )

  tibble(
    coefficient = age_name,
    mean = mean(age_draws, na.rm = TRUE),
    median = median(age_draws, na.rm = TRUE),
    lower = quantile(
      age_draws,
      probs = 0.025,
      na.rm = TRUE,
      names = FALSE
    ),
    upper = quantile(
      age_draws,
      probs = 0.975,
      na.rm = TRUE,
      names = FALSE
    )
  )
}


extract_bscsm_beta_draws <- function(
    fit,
    county_key_data
) {
  m <- nrow(county_key_data)

  # Preferred source: a directly stored county-specific beta matrix.
  direct_candidates <- c(
    "beta_loc",
    "beta_i",
    "county_beta",
    "beta_county"
  )

  for (candidate in direct_candidates) {
    if (candidate %in% names(fit)) {
      candidate_object <- fit[[candidate]]

      attempt <- try(
        standardize_draw_matrix(
          object = candidate_object,
          n_units = m,
          object_label = paste0("fit_bscsm_nm$", candidate)
        ),
        silent = TRUE
      )

      if (!inherits(attempt, "try-error")) {
        return(attempt)
      }
    }
  }

  stop(
    "Could not extract county-specific BSCSM age-effect draws.\n",
    "Expected one of: fit_bscsm_nm$beta_loc, $beta_i, ",
    "$county_beta, or $beta_county."
  )
}


extract_bscsm_beta_summary <- function(
    county_key_data
) {
  m <- nrow(county_key_data)

  # First use an existing summary object when possible.
  if (exists("bscsm_beta_summary")) {
    beta_summary <- as.data.frame(bscsm_beta_summary)

    county_column <- first_existing_name(
      beta_summary,
      c("county_id", "county", "region_id")
    )

    mean_column <- first_existing_name(
      beta_summary,
      c(
        "beta_mean",
        "bscsm_beta_mean",
        "posterior_mean",
        "mean",
        "beta_loc_mean"
      )
    )

    median_column <- first_existing_name(
      beta_summary,
      c(
        "beta_median",
        "bscsm_beta_median",
        "posterior_median",
        "median",
        "beta_loc_median"
      )
    )

    # Use posterior means consistently across all six panels.
    value_column <- if (!is.na(mean_column)) {
      mean_column
    } else {
      median_column
    }

    if (
      !is.na(county_column) &&
      !is.na(value_column)
    ) {
      out <- beta_summary %>%
        transmute(
          county_id = safe_integer(
            .data[[county_column]]
          ),
          bscsm_beta = as.numeric(
            .data[[value_column]]
          )
        ) %>%
        distinct(
          county_id,
          .keep_all = TRUE
        ) %>%
        left_join(
          county_key_data,
          by = "county_id"
        )

      if (
        nrow(out) == m &&
        !anyNA(out$bscsm_beta)
      ) {
        return(out)
      }
    }
  }

  # Otherwise summarize posterior beta_loc draws.
  beta_draws <- extract_bscsm_beta_draws(
    fit = fit_bscsm_nm,
    county_key_data = county_key_data
  )

  posterior_county_summary(
    draw_matrix = beta_draws,
    county_key_data = county_key_data,
    value_name = "bscsm_beta"
  ) %>%
    transmute(
      county_id,
      FIPS,
      bscsm_beta = bscsm_beta_mean
    )
}


# ============================================================
# 2. Validate and align county information
# ============================================================

required_workspace_objects <- c(
  "county_key",
  "nm_shape",
  "fit_car_weibull",
  "fit_bscsm_nm"
)

missing_workspace_objects <- required_workspace_objects[
  !vapply(
    required_workspace_objects,
    exists,
    logical(1),
    inherits = TRUE
  )
]

if (length(missing_workspace_objects) > 0L) {
  stop(
    "Missing required workspace objects: ",
    paste(
      missing_workspace_objects,
      collapse = ", "
    ),
    "."
  )
}

stopifnot(
  all(c("FIPS", "county_id") %in% names(county_key)),
  all(c("FIPS", "county_id") %in% names(nm_shape))
)

county_key_plot <- county_key %>%
  st_drop_geometry() %>%
  transmute(
    FIPS = safe_integer(FIPS),
    county_id = safe_integer(county_id)
  ) %>%
  distinct(
    FIPS,
    county_id
  ) %>%
  arrange(county_id)

m_counties <- nrow(county_key_plot)

if (
  !identical(
    county_key_plot$county_id,
    seq_len(m_counties)
  )
) {
  stop(
    "`county_key$county_id` must run consecutively from 1 to ",
    m_counties,
    "."
  )
}

nm_shape_base <- nm_shape %>%
  mutate(
    FIPS = safe_integer(FIPS),
    county_id = safe_integer(county_id)
  ) %>%
  filter(
    county_id %in% county_key_plot$county_id
  ) %>%
  arrange(county_id)

if (nrow(nm_shape_base) != m_counties) {
  stop(
    "The map contains ",
    nrow(nm_shape_base),
    " matched counties, but county_key contains ",
    m_counties,
    "."
  )
}

if (
  !identical(
    nm_shape_base$county_id,
    county_key_plot$county_id
  )
) {
  stop(
    "The ordering of `nm_shape` could not be aligned to `county_key`."
  )
}


# ============================================================
# 3. Spatial CAR model quantities
# ============================================================

car_age_summary <- summarize_common_age_effect(
  fit = fit_car_weibull
)

print(car_age_summary)

car_age_effect <- car_age_summary$mean

if (!"v" %in% names(fit_car_weibull)) {
  stop(
    "`fit_car_weibull$v` was not found."
  )
}

car_v_draws <- standardize_draw_matrix(
  object = fit_car_weibull$v,
  n_units = m_counties,
  object_label = "fit_car_weibull$v"
)

# Center every posterior draw to preserve the ICAR sum-to-zero
# interpretation before calculating county summaries.
car_v_draws_centered <- center_each_draw(
  car_v_draws
)

car_v_summary <- posterior_county_summary(
  draw_matrix = car_v_draws_centered,
  county_key_data = county_key_plot,
  value_name = "car_v"
)

nm_shape_car_plot <- nm_shape_base %>%
  left_join(
    car_v_summary %>%
      select(
        FIPS,
        county_id,
        car_v = car_v_mean
      ),
    by = c("FIPS", "county_id")
  ) %>%
  mutate(
    car_beta = car_age_effect,
    car_sum = car_beta + car_v
  )


# ============================================================
# 4. BSCSM quantities
# ============================================================

bscsm_beta_summary_plot <- extract_bscsm_beta_summary(
  county_key_data = county_key_plot
)

# ============================================================
# BSCSM residual spatial-frailty draws
# ============================================================

if (!"v" %in% names(fit_bscsm_nm)) {
  stop("`fit_bscsm_nm$v` was not found.")
}

bscsm_v_draws <- standardize_draw_matrix(
  object = fit_bscsm_nm$v,
  n_units = m_counties,
  object_label = "fit_bscsm_nm$v"
)

cat(
  "\nBSCSM frailty draw dimensions: ",
  paste(dim(bscsm_v_draws), collapse = " x "),
  "\n",
  sep = ""
)

cat(
  "Raw BSCSM frailty range: ",
  paste(
    round(
      range(
        bscsm_v_draws,
        na.rm = TRUE
      ),
      4
    ),
    collapse = " to "
  ),
  "\n",
  sep = ""
)

# Do not automatically recenter the BSCSM frailty draws.
# The fitted BSCSM frailties should already satisfy the model's
# identifiability constraint.
bscsm_v_summary <- posterior_county_summary(
  draw_matrix = bscsm_v_draws,
  county_key_data = county_key_plot,
  value_name = "bscsm_v"
)

cat(
  "County posterior-mean BSCSM frailty range: ",
  paste(
    round(
      range(
        bscsm_v_summary$bscsm_v_mean,
        na.rm = TRUE
      ),
      4
    ),
    collapse = " to "
  ),
  "\n",
  sep = ""
)

cat(
  "County posterior-median BSCSM frailty range: ",
  paste(
    signif(
      range(
        bscsm_v_summary$bscsm_v_median,
        na.rm = TRUE
      ),
      6
    ),
    collapse = " to "
  ),
  "\n",
  sep = ""
)

bscsm_v_sd <- apply(
  bscsm_v_draws,
  2L,
  stats::sd,
  na.rm = TRUE
)

cat(
  "County posterior-SD BSCSM frailty range: ",
  paste(
    round(
      range(
        bscsm_v_sd,
        na.rm = TRUE
      ),
      4
    ),
    collapse = " to "
  ),
  "\n",
  sep = ""
)

bscsm_zero_proportions <- colMeans(
  bscsm_v_draws == 0,
  na.rm = TRUE
)

cat(
  "County exact-zero proportion range: ",
  paste(
    round(
      range(
        bscsm_zero_proportions,
        na.rm = TRUE
      ),
      4
    ),
    collapse = " to "
  ),
  "\n",
  sep = ""
)

if (
  diff(
    range(
      bscsm_v_summary$bscsm_v_mean,
      na.rm = TRUE
    )
  ) < 1e-6
) {
  stop(
    paste0(
      "The posterior means of the BSCSM county frailties have ",
      "essentially no between-county variation. Inspect ",
      "`fit_bscsm_nm$v` and its posterior summaries."
    )
  )
}


nm_shape_bscsm_plot <- nm_shape_base %>%
  left_join(
    bscsm_beta_summary_plot %>%
      select(
        FIPS,
        county_id,
        bscsm_beta
      ),
    by = c("FIPS", "county_id")
  ) %>%
  left_join(
    bscsm_v_summary %>%
      select(
        FIPS,
        county_id,
        bscsm_v = bscsm_v_mean
      ),
    by = c("FIPS", "county_id")
  ) %>%
  mutate(
    bscsm_sum = bscsm_beta + bscsm_v
  )

required_bscsm_values <- c(
  "bscsm_beta",
  "bscsm_v",
  "bscsm_sum"
)

required_car_values <- c(
  "car_beta",
  "car_v",
  "car_sum"
)

if (
  anyNA(
    st_drop_geometry(
      nm_shape_bscsm_plot
    )[required_bscsm_values]
  )
) {
  stop(
    "At least one BSCSM mapping value is missing."
  )
}

if (
  anyNA(
    st_drop_geometry(
      nm_shape_car_plot
    )[required_car_values]
  )
) {
  stop(
    "At least one spatial CAR mapping value is missing."
  )
}


# ============================================================
# 5. Cluster and state boundaries
# ============================================================

nm_state_boundary <- nm_shape_base %>%
  summarise(
    do_union = TRUE
  ) %>%
  st_boundary()

bscsm_cluster_boundaries <- NULL

if (exists("bscsm_cluster_map")) {
  cluster_data <- bscsm_cluster_map

  if (inherits(cluster_data, "sf")) {
    cluster_data <- st_drop_geometry(cluster_data)
  }

  cluster_column <- first_existing_name(
    cluster_data,
    c(
      "bscsm_cluster",
      "cluster",
      "cluster_id",
      "estimated_cluster"
    )
  )

  if (
    !is.na(cluster_column) &&
    all(
      c("FIPS", "county_id") %in%
        names(cluster_data)
    )
  ) {
    nm_shape_bscsm_plot <- nm_shape_bscsm_plot %>%
      left_join(
        cluster_data %>%
          transmute(
            FIPS = safe_integer(FIPS),
            county_id = safe_integer(county_id),
            bscsm_cluster =
              as.factor(
                .data[[cluster_column]]
              )
          ) %>%
          distinct(
            FIPS,
            county_id,
            .keep_all = TRUE
          ),
        by = c("FIPS", "county_id")
      )

    if (!anyNA(nm_shape_bscsm_plot$bscsm_cluster)) {
      bscsm_cluster_boundaries <-
        nm_shape_bscsm_plot %>%
        group_by(bscsm_cluster) %>%
        summarise(
          do_union = TRUE,
          .groups = "drop"
        ) %>%
        st_boundary()
    }
  }
}


# ============================================================
# 6. ONE common color scale for all six panels
# ============================================================

all_mapped_values <- c(
  nm_shape_bscsm_plot$bscsm_beta,
  nm_shape_bscsm_plot$bscsm_v,
  nm_shape_bscsm_plot$bscsm_sum,
  nm_shape_car_plot$car_beta,
  nm_shape_car_plot$car_v,
  nm_shape_car_plot$car_sum
)

all_mapped_values <- all_mapped_values[
  is.finite(all_mapped_values)
]

if (length(all_mapped_values) == 0L) {
  stop(
    "No finite mapping values are available."
  )
}

# A symmetric range centered at zero gives the same meaning to
# color in every map:
#   blue = lower log-hazard contribution
#   white = zero
#   red = higher log-hazard contribution
#
# Use the complete observed range so no county is clipped.
common_limit <- max(
  abs(all_mapped_values),
  na.rm = TRUE
)

if (
  !is.finite(common_limit) ||
  common_limit <= 0
) {
  common_limit <- 0.10
}

# Round outward to a visually clean limit.
rounding_base <- if (common_limit >= 1) {
  0.25
} else if (common_limit >= 0.5) {
  0.10
} else if (common_limit >= 0.2) {
  0.05
} else {
  0.02
}

common_limit <- ceiling(
  common_limit / rounding_base
) * rounding_base

common_limits <- c(
  -common_limit,
  common_limit
)

common_breaks <- pretty(
  common_limits,
  n = 7
)

common_breaks <- common_breaks[
  common_breaks >= common_limits[1] &
  common_breaks <= common_limits[2]
]

if (!any(abs(common_breaks) < .Machine$double.eps^0.5)) {
  common_breaks <- sort(
    unique(
      c(
        common_breaks,
        0
      )
    )
  )
}

common_fill_scale <- scale_fill_gradient2(
  low = "#2166AC",
  mid = "white",
  high = "#B2182B",
  midpoint = 0,
  limits = common_limits,
  breaks = common_breaks,
  labels = label_number(
    accuracy = 0.01
  ),
  oob = squish,
  name = expression(
    paste(
      "Posterior mean log-hazard contribution: ",
      beta[i],
      ", ",
      v[i],
      ", or ",
      beta[i] + v[i]
    )
  ),
  guide = guide_colorbar(
    title.position = "top",
    title.hjust = 0.5,
    label.position = "bottom",
    barwidth = unit(15.5, "cm"),
    barheight = unit(0.42, "cm"),
    ticks = TRUE,
    ticks.colour = "black",
    frame.colour = "black"
  )
)


# ============================================================
# 7. Coordinates and enlarged visual settings
# ============================================================

map_bbox <- st_bbox(
  nm_shape_base
)

x_padding <- 0.015 *
  as.numeric(
    map_bbox["xmax"] - map_bbox["xmin"]
  )

y_padding <- 0.015 *
  as.numeric(
    map_bbox["ymax"] - map_bbox["ymin"]
  )

coord_nm <- coord_sf(
  xlim = c(
    as.numeric(map_bbox["xmin"]) - x_padding,
    as.numeric(map_bbox["xmax"]) + x_padding
  ),
  ylim = c(
    as.numeric(map_bbox["ymin"]) - y_padding,
    as.numeric(map_bbox["ymax"]) + y_padding
  ),
  expand = FALSE,
  datum = NA
)

column_title_size <- 19
row_title_size <- 18
legend_title_size <- 15
legend_text_size <- 13
annotation_size <- 5.0

map_theme <- theme_void(
  base_size = 15
) +
  theme(
    plot.title = element_text(
      size = column_title_size,
      face = "bold",
      hjust = 0.5,
      margin = margin(
        b = 10
      )
    ),

    axis.title.y = element_text(
      size = row_title_size,
      face = "bold",
      angle = 90,
      margin = margin(
        r = 12
      )
    ),

    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.title = element_text(
      size = legend_title_size,
      face = "bold",
      hjust = 0.5,
      margin = margin(
        b = 5
      )
    ),
    legend.text = element_text(
      size = legend_text_size,
      face = "bold"
    ),
    legend.key.width = unit(
      1.0,
      "cm"
    ),
    legend.key.height = unit(
      0.55,
      "cm"
    ),
    legend.margin = margin(
      t = 4,
      r = 4,
      b = 2,
      l = 4
    ),
    legend.box.margin = margin(
      t = 2,
      r = 0,
      b = 0,
      l = 0
    ),

    plot.margin = margin(
      t = 2,
      r = 1,
      b = 2,
      l = 1
    )
  )


add_cluster_boundaries <- function(plot_object) {
  if (is.null(bscsm_cluster_boundaries)) {
    return(plot_object)
  }

  plot_object +
    geom_sf(
      data = bscsm_cluster_boundaries,
      color = "black",
      linewidth = 1.15,
      fill = NA,
      inherit.aes = FALSE
    )
}


add_state_boundary <- function(plot_object) {
  plot_object +
    geom_sf(
      data = nm_state_boundary,
      color = "black",
      linewidth = 0.90,
      fill = NA,
      inherit.aes = FALSE
    )
}


# ============================================================
# 8. Construct the six maps
# ============================================================

# ------------------------------------------------------------
# 8.1 BSCSM age >=75 log-hazard effect
# ------------------------------------------------------------

p_bscsm_beta <- ggplot(
  nm_shape_bscsm_plot
) +
  geom_sf(
    aes(
      fill = bscsm_beta
    ),
    color = "white",
    linewidth = 0.30
  ) +
  common_fill_scale +
  coord_nm +
  labs(
    title = "Age \u226575 log-hazard effect",
    y = "BSCSM"
  ) +
  map_theme

p_bscsm_beta <- add_cluster_boundaries(
  p_bscsm_beta
)


# ------------------------------------------------------------
# 8.2 BSCSM residual spatial frailty
# ------------------------------------------------------------

p_bscsm_v <- ggplot(
  nm_shape_bscsm_plot
) +
  geom_sf(
    aes(
      fill = bscsm_v
    ),
    color = "grey75",
    linewidth = 0.30
  ) +
  common_fill_scale +
  coord_nm +
  labs(
    title = "Residual spatial frailty",
    y = NULL
  ) +
  map_theme +
  theme(
    axis.title.y = element_blank()
  )

p_bscsm_v <- add_state_boundary(
  p_bscsm_v
)


# ------------------------------------------------------------
# 8.3 BSCSM total age >=75 spatial effect
# ------------------------------------------------------------

p_bscsm_total <- ggplot(
  nm_shape_bscsm_plot
) +
  geom_sf(
    aes(
      fill = bscsm_sum
    ),
    color = "white",
    linewidth = 0.30
  ) +
  common_fill_scale +
  coord_nm +
  labs(
    title = "Total age \u226575 spatial effect",
    y = NULL
  ) +
  map_theme +
  theme(
    axis.title.y = element_blank()
  )

p_bscsm_total <- add_cluster_boundaries(
  p_bscsm_total
)


# ------------------------------------------------------------
# 8.4 Spatial CAR common age >=75 effect
# ------------------------------------------------------------

label_x <- as.numeric(
  map_bbox["xmin"]
) + 0.48 *
  as.numeric(
    map_bbox["xmax"] - map_bbox["xmin"]
  )

label_y <- as.numeric(
  map_bbox["ymin"]
) + 0.055 *
  as.numeric(
    map_bbox["ymax"] - map_bbox["ymin"]
  )

p_car_beta <- ggplot(
  nm_shape_car_plot
) +
  geom_sf(
    aes(
      fill = car_beta
    ),
    color = "white",
    linewidth = 0.30
  ) +
  geom_sf(
    data = nm_state_boundary,
    color = "black",
    linewidth = 0.90,
    fill = NA,
    inherit.aes = FALSE
  ) +
  annotate(
    geom = "label",
    x = label_x,
    y = label_y,
    label = sprintf(
      "Common age \u226575 effect = %.2f",
      car_age_effect
    ),
    size = annotation_size,
    fontface = "bold",
    label.size = 0.35,
    fill = "white",
    color = "black"
  ) +
  common_fill_scale +
  coord_nm +
  labs(
    title = NULL,
    y = "Spatial CAR"
  ) +
  map_theme


# ------------------------------------------------------------
# 8.5 Spatial CAR residual spatial frailty
# ------------------------------------------------------------

p_car_v <- ggplot(
  nm_shape_car_plot
) +
  geom_sf(
    aes(
      fill = car_v
    ),
    color = "white",
    linewidth = 0.30
  ) +
  common_fill_scale +
  coord_nm +
  labs(
    title = NULL,
    y = NULL
  ) +
  map_theme +
  theme(
    axis.title.y = element_blank()
  )

p_car_v <- add_state_boundary(
  p_car_v
)


# ------------------------------------------------------------
# 8.6 Spatial CAR total age >=75 spatial effect
# ------------------------------------------------------------

p_car_total <- ggplot(
  nm_shape_car_plot
) +
  geom_sf(
    aes(
      fill = car_sum
    ),
    color = "white",
    linewidth = 0.30
  ) +
  common_fill_scale +
  coord_nm +
  labs(
    title = NULL,
    y = NULL
  ) +
  map_theme +
  theme(
    axis.title.y = element_blank()
  )

p_car_total <- add_state_boundary(
  p_car_total
)


# ============================================================
# 9. Combine maps with ONE common legend at the bottom
# ============================================================

disease_mapping_figure <-
  (
    p_bscsm_beta |
      p_bscsm_v |
      p_bscsm_total
  ) /
  (
    p_car_beta |
      p_car_v |
      p_car_total
  ) +
  plot_layout(
    guides = "collect",
    widths = c(
      1.05,
      1.00,
      1.00
    ),
    heights = c(
      1,
      1
    )
  ) &
  theme(
    legend.position = "bottom",
    plot.margin = margin(
      0,
      0,
      0,
      0
    )
  )

print(
  disease_mapping_figure
)


# ============================================================
# 10. Save output
# ============================================================

output_pdf <- file.path(
  output_directory,
  "Disease_Mapping_BSCSM_vs_SpatialCAR_common_scale.pdf"
)

output_png <- file.path(
  output_directory,
  "Disease_Mapping_BSCSM_vs_SpatialCAR_common_scale.png"
)

ggsave(
  filename = output_pdf,
  plot = disease_mapping_figure,
  width = 14.5,
  height = 11.8,
  units = "in",
  device = cairo_pdf,
  bg = "white"
)

ggsave(
  filename = output_png,
  plot = disease_mapping_figure,
  width = 14.5,
  height = 11.8,
  units = "in",
  dpi = 400,
  bg = "white"
)


# ============================================================
# 11. Export the mapped posterior summaries
# ============================================================

mapped_county_summary <- nm_shape_bscsm_plot %>%
  st_drop_geometry() %>%
  select(
    FIPS,
    county_id,
    bscsm_beta,
    bscsm_v,
    bscsm_sum
  ) %>%
  left_join(
    nm_shape_car_plot %>%
      st_drop_geometry() %>%
      select(
        FIPS,
        county_id,
        car_beta,
        car_v,
        car_sum
      ),
    by = c(
      "FIPS",
      "county_id"
    )
  ) %>%
  arrange(
    county_id
  )

write.csv(
  mapped_county_summary,
  file = file.path(
    output_directory,
    "Disease_Mapping_BSCSM_vs_SpatialCAR_county_values.csv"
  ),
  row.names = FALSE
)


cat(
  "\n============================================================\n",
  "Disease mapping completed.\n",
  "Posterior means and one common color scale were used for all six panels.\n",
  "PDF: ",
  output_pdf,
  "\nPNG: ",
  output_png,
  "\nCommon color limits: ",
  sprintf(
    "[%.2f, %.2f]",
    common_limits[1],
    common_limits[2]
  ),
  "\n============================================================\n",
  sep = ""
)
