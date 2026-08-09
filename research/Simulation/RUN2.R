############################################################
# Update Figures 1–5 from BSCSM m = 16 simulation results
############################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(readr)
  library(purrr)
  library(tibble)
  library(patchwork)
})

############################################################
# 0. Paths
############################################################

base_dir <- "results_m16_cached"
fig_dir  <- file.path(base_dir, "updated_figures")

dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

perf_files <- c(
  scen1 = file.path(base_dir, "performance_all_scen1.csv"),
  scen2 = file.path(base_dir, "performance_all_scen2.csv"),
  scen3 = file.path(base_dir, "performance_all_scen3.csv")
)

fig4_files <- c(
  scen1 = file.path(base_dir, "fig5_all_reps_scen1.csv"),
  scen2 = file.path(base_dir, "fig5_all_reps_scen2.csv"),
  scen3 = file.path(base_dir, "fig5_all_reps_scen3.csv")
)

fig5_files <- c(
  scen1 = file.path(base_dir, "fig5_average_over_reps_scen1.csv"),
  scen2 = file.path(base_dir, "fig5_average_over_reps_scen2.csv"),
  scen3 = file.path(base_dir, "fig5_average_over_reps_scen3.csv")
)

fig5_all <- purrr::map_dfr(seq_along(fig5_files), function(s) {
  
  read_csv(
    fig5_files[[s]],
    show_col_types = FALSE
  ) |>
    mutate(
      scenario = s
    )
  
})

############################################################
# 1. Helper functions
############################################################

make_grid_coords <- function(nx = 4, ny = 4) {
  expand.grid(x = seq_len(nx), y = seq_len(ny)) |>
    mutate(district = row_number())
}

coords16 <- make_grid_coords(4, 4)

theme_bscsm <- function(base_size = 13) {
  theme_minimal(base_size = base_size) +
    theme(
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold"),
      legend.position = "bottom"
    )
}

save_both <- function(plot, filename, width = 8, height = 5) {
  ggsave(
    file.path(fig_dir, paste0(filename, ".png")),
    plot,
    width = width,
    height = height,
    dpi = 300
  )
  
  ggsave(
    file.path(fig_dir, paste0(filename, ".pdf")),
    plot,
    width = width,
    height = height
  )
}

############################################################
# 2. Read performance files
############################################################

perf_all <- purrr::map_dfr(perf_files, read_csv, show_col_types = FALSE) |>
  mutate(
    scenario = factor(scenario, levels = 1:3),
    K_true = factor(K_true),
    Khat = factor(Khat)
  )

############################################################
# Figure 1: Mapped confusion proportions by scenario
############################################################

library(clue)

# Helper: optimally relabel estimated clusters to true clusters
mapped_confusion_one_rep <- function(out) {
  dat <- out$data
  smp <- out$samples
  
  # posterior representative clustering
  Khat <- as.integer(names(sort(table(smp$K), decreasing = TRUE))[1])
  S <- similarity_matrix(smp, dat$m)
  z_hat <- spectral_partition(S, Khat)
  z_true <- dat$k_of_i_true
  
  K_true <- length(unique(z_true))
  K_use  <- max(K_true, Khat)
  
  tab <- table(
    estimated = factor(z_hat, levels = seq_len(K_use)),
    true      = factor(z_true, levels = seq_len(K_use))
  )
  
  # Hungarian matching: estimated labels -> true labels
  assignment <- clue::solve_LSAP(max(tab) - tab)
  
  z_hat_mapped <- z_hat
  for (e in seq_len(nrow(tab))) {
    z_hat_mapped[z_hat == e] <- assignment[e]
  }
  
  tibble(
    true_cluster = factor(z_true, levels = 1:K_use),
    est_cluster  = factor(z_hat_mapped, levels = 1:K_use)
  )
}

# Read saved replication outputs
get_rep_rds_files <- function(scenario) {
  list.files(
    file.path(base_dir, sprintf("scenario_%d", scenario)),
    pattern = "replication_output\\.rds$",
    recursive = TRUE,
    full.names = TRUE
  )
}

conf_all <- purrr::map_dfr(1:3, function(scen) {
  rds_files <- get_rep_rds_files(scen)
  
  purrr::map_dfr(rds_files, function(f) {
    out <- readRDS(f)
    mapped_confusion_one_rep(out) |>
      mutate(scenario = scen)
  })
})

# Convert to average row proportions across all locations/replications
fig1_dat <- conf_all |>
  count(scenario, true_cluster, est_cluster, name = "n") |>
  group_by(scenario, true_cluster) |>
  mutate(prop = n / sum(n)) |>
  ungroup()

# Scenario-level accuracy for facet labels
fig1_acc <- perf_all |>
  mutate(scenario = as.integer(as.character(scenario))) |>
  group_by(scenario) |>
  summarise(
    acc = round(100 * mean(cluster_accuracy)),
    .groups = "drop"
  ) |>
  mutate(
    scen_lab = paste0(scenario, " (", acc, "% accurate)")
  )

fig1_dat <- fig1_dat |>
  left_join(fig1_acc, by = "scenario") |>
  mutate(
    scen_lab = factor(
      scen_lab,
      levels = fig1_acc$scen_lab[order(fig1_acc$scenario)]
    )
  )

############################################################
# Figure 1: Mapped confusion proportions by scenario
# (Manuscript style)
############################################################

fig1 <- ggplot(
  fig1_dat,
  aes(
    x = true_cluster,
    y = est_cluster,
    fill = prop
  )
) +
  
  # heatmap cells with bold boundaries
  geom_tile(
    color = "black",
    linewidth = 0.7
  ) +
  
  # proportion labels
  geom_text(
    aes(
      label = ifelse(
        prop > 0,
        sprintf("%.2f", prop),
        ""
      ),
      color = prop < 0.5
    ),
    size = 3.5,
    fontface = "bold"
  ) +
  scale_color_manual(
    values = c(
      `TRUE`  = "white",
      `FALSE` = "black"
    ),
    guide = "none"
  ) +
  
  scale_fill_viridis_c(
    option = "plasma",
    limits = c(0, 1),
    name = "Proportion"
  ) +
  
  facet_wrap(
    ~ scen_lab,
    nrow = 1
  ) +
  
  coord_equal() +
  
  labs(
    title =
      "Mapped confusion proportions by scenario",
    x = "True cluster",
    y = "Estimated cluster"
  ) +
  
  theme_minimal(base_size = 13) +
  
  theme(
    
    ##################################################
    # manuscript style
    ##################################################
    
    plot.title =
      element_text(
        face = "bold",
        hjust = 0.5,
        size = 15
      ),
    
    axis.title =
      element_text(
        face = "bold"
      ),
    
    axis.text =
      element_text(
        color = "black"
      ),
    
    ##################################################
    # gray strip + bold facet titles
    ##################################################
    
    strip.background =
      element_rect(
        fill = "grey85",
        color = "black",
        linewidth = 0.8
      ),
    
    strip.text =
      element_text(
        face = "bold",
        color = "black"
      ),
    
    ##################################################
    # bold panel boundaries
    ##################################################
    
    panel.border =
      element_rect(
        fill = NA,
        color = "black",
        linewidth = 1.1
      ),
    
    panel.grid =
      element_blank(),
    
    panel.spacing =
      unit(0.15, "lines"),
    
    ##################################################
    # legend
    ##################################################
    
    legend.position = "right",
    
    legend.title =
      element_text(
        face = "bold"
      )
  )


save_both(
  fig1,
  "Figure1_mapped_confusion_heatmaps",
  width = 9,
  height = 4
)

############################################################
# Figure 2-4: Spatial configuration of beta_i, Scenarios 1–3
############################################################

true_center_df <- tibble::tibble(
  scenario = c(1, 2, 2, 3, 3, 3),
  district = c(6, 3, 14, 3, 10, 14)
) |>
  left_join(coords16, by = "district")

cluster_legend_df <- tibble::tibble(
  scenario = c(1, 2, 2, 3, 3, 3),
  cluster = c(
    "Cluster 1: beta = 1",
    "Cluster 1: beta = -1", "Cluster 2: beta = 1",
    "Cluster 1: beta = -1", "Cluster 2: beta = 1", "Cluster 3: beta = 2"
  ),
  beta_true = c(1, -1, 1, -1, 1, 2)
)

beta_palette <- c("#2166AC", "#67A9CF", "#F7F7F7", "#FDAE61", "#B2182B")

fig2_all_dat <- fig5_all |>
  filter(scenario %in% 1:3) |>
  left_join(coords16, by = "district") |>
  select(scenario, district, x, y, beta_med, beta_true) |>
  pivot_longer(
    cols = c(beta_med, beta_true),
    names_to = "panel",
    values_to = "beta"
  ) |>
  mutate(
    panel = recode(
      panel,
      beta_med  = "Estimated (sample average of posterior medians)",
      beta_true = "True (data-generating)"
    ),
    panel = factor(
      panel,
      levels = c(
        "Estimated (sample average of posterior medians)",
        "True (data-generating)"
      )
    ),
    label = sprintf("%.3f", beta)
  )

beta_lim <- range(fig2_all_dat$beta, na.rm = TRUE)

make_scenario_plot <- function(scenario_id) {
  
  plot_df <- fig2_all_dat |>
    filter(scenario == scenario_id)
  
  center_df <- true_center_df |>
    filter(scenario == scenario_id) |>
    mutate(
      panel = factor(
        "True (data-generating)",
        levels = levels(plot_df$panel)
      )
    )
  
  legend_df <- cluster_legend_df |>
    filter(scenario == scenario_id) |>
    mutate(
      cluster = factor(cluster, levels = cluster)
    )
  
  beta_to_color <- scales::col_numeric(
    palette = beta_palette,
    domain = beta_lim
  )
  
  cluster_colors <- beta_to_color(legend_df$beta_true)
  names(cluster_colors) <- as.character(legend_df$cluster)
  
  ggplot(plot_df, aes(x = x, y = -y)) +
    
    geom_tile(
      aes(fill = beta),
      color = "white",
      linewidth = 0.6
    ) +
    
    geom_text(
      aes(label = label),
      size = 3
    ) +
    
    geom_rect(
      data = center_df,
      aes(
        xmin = x - 0.5,
        xmax = x + 0.5,
        ymin = -y - 0.5,
        ymax = -y + 0.5,
        linetype = "True cluster center"
      ),
      inherit.aes = FALSE,
      fill = NA,
      color = "black",
      linewidth = 1.4
    ) +
    
    geom_point(
      data = legend_df,
      aes(
        x = -999,
        y = -999,
        color = cluster
      ),
      inherit.aes = FALSE,
      shape = 15,
      size = 5,
      show.legend = TRUE
    ) +
    
    scale_fill_gradientn(
      colours = beta_palette,
      limits = beta_lim,
      name = expression(beta),
      guide = guide_colorbar(order = 1)
    ) +
    
    scale_color_manual(
      values = cluster_colors,
      name = expression("True " * beta * " by cluster"),
      guide = guide_legend(
        order = 2,
        override.aes = list(shape = 15, size = 6)
      )
    ) +
    
    scale_linetype_manual(
      values = c("True cluster center" = "solid"),
      name = NULL,
      guide = guide_legend(
        order = 3,
        override.aes = list(
          shape = 0,
          fill = "white",
          colour = "black",
          linewidth = 1.4,
          linetype = "solid"
        )
      )
    ) +
    
    coord_equal(
      expand = FALSE,
      xlim = range(plot_df$x) + c(-0.5, 0.5),
      ylim = range(-plot_df$y) + c(-0.5, 0.5)
    ) +
    
    facet_wrap(~ panel, nrow = 1) +
    
    labs(
      title = paste0(
        "Clustering configuration and per-location β values (Scenario ",
        scenario_id,
        ")"
      ),
      subtitle = "Left: sample average across repetitions of location-wise posterior medians; Right: true β by location",
      x = NULL,
      y = NULL
    ) +
    
    theme_minimal(base_size = 12) +
    
    theme(
      panel.grid = element_blank(),
      strip.text = element_text(face = "bold"),
      legend.position = "right",
      legend.title = element_text(face = "bold"),
      plot.title = element_text(face = "bold")
    )
}

fig2_scen1 <- make_scenario_plot(1)
fig2_scen2 <- make_scenario_plot(2)
fig2_scen3 <- make_scenario_plot(3)

save_both(fig2_scen1, "Figure2_spatial_beta_scenario1", width = 10.5, height = 4.8)
save_both(fig2_scen2, "Figure3_spatial_beta_scenario2", width = 10.5, height = 4.8)
save_both(fig2_scen3, "Figure4_spatial_beta_scenario3", width = 10.5, height = 4.8)



############################################################
# Figure 5: Scenario-level performance table plot
############################################################

perf_summary <- perf_all |>
  group_by(scenario) |>
  summarise(
    mean_accuracy = mean(cluster_accuracy),
    sd_accuracy = sd(cluster_accuracy),
    mean_rmse = mean(beta_rmse),
    sd_rmse = sd(beta_rmse),
    mean_coverage = mean(beta_coverage),
    sd_coverage = sd(beta_coverage),
    mean_width = mean(beta_avg_width),
    sd_width = sd(beta_avg_width),
    .groups = "drop"
  )

write_csv(perf_summary, file.path(fig_dir, "performance_summary_by_scenario.csv"))

fig4_dat <- perf_summary |>
  select(
    scenario,
    mean_accuracy,
    mean_rmse,
    mean_coverage,
    mean_width
  ) |>
  pivot_longer(
    -scenario,
    names_to = "metric",
    values_to = "value"
  ) |>
  mutate(
    metric = recode(
      metric,
      mean_accuracy = "Cluster accuracy",
      mean_rmse = "RMSE",
      mean_coverage = "Coverage",
      mean_width = "Interval width"
    ),
    metric = factor(
      metric,
      levels = c("Cluster accuracy", "RMSE", "Coverage", "Interval width")
    )
  )

fig4 <- ggplot(fig4_dat, aes(x = scenario, y = value)) +
  geom_col(width = 0.65) +
  facet_wrap(~ metric, scales = "free_y") +
  labs(
    title = "Average performance across replications",
    x = "Simulation scenario",
    y = "Mean value"
  ) +
  theme_bscsm()

save_both(fig4, "Figure5_average_performance", width = 9, height = 6)

############################################################
# Figure 6: District-level beta_i posterior summaries
# for one selected simulation replication
############################################################

for(selected_rep_id in 1:30){
  
  # ----------------------------------------------------------
  # 6.1 Read and combine the selected replication
  # ----------------------------------------------------------
  
  fig6_all <- purrr::map_dfr(
    seq_along(fig4_files),
    function(s) {
      
      f <- fig4_files[[s]]
      
      if (!file.exists(f)) {
        warning(
          "Missing file: ",
          f
        )
        
        return(NULL)
      }
      
      scenario_data <- readr::read_csv(
        f,
        show_col_types = FALSE
      )
      
      
      # Check that the replication identifier is available
      if (!"rep_id" %in% names(scenario_data)) {
        warning(
          "File does not contain `rep_id`: ",
          f
        )
        
        return(NULL)
      }
      
      
      # Retain only the selected replication
      selected_data <- scenario_data |>
        dplyr::filter(
          rep_id == selected_rep_id
        )
      
      
      if (nrow(selected_data) == 0L) {
        warning(
          "Replication ID ",
          selected_rep_id,
          " was not found in: ",
          f
        )
        
        return(NULL)
      }
      
      
      # Use the scenario number supplied by the file when
      # available; otherwise use the position in fig5_files
      if (!"scenario" %in% names(selected_data)) {
        selected_data <- selected_data |>
          dplyr::mutate(
            scenario = s
          )
      }
      
      
      selected_data
    }
  )
  
  
  # ----------------------------------------------------------
  # 6.2 Validate the combined data
  # ----------------------------------------------------------
  
  if (nrow(fig6_all) == 0L) {
    
    warning(
      "No district-level results were available for replication ID ",
      selected_rep_id,
      "."
    )
    
  } else {
    
    required_fig6_columns <- c(
      "district",
      "beta_true",
      "beta_med",
      "beta_lo",
      "beta_hi",
      "scenario",
      "rep_id"
    )
    
    missing_fig6_columns <- setdiff(
      required_fig6_columns,
      names(fig6_all)
    )
    
    if (length(missing_fig6_columns) > 0L) {
      stop(
        paste0(
          "The Figure 6 data are missing the following columns: ",
          paste(
            missing_fig6_columns,
            collapse = ", "
          )
        )
      )
    }
    
    
    fig6_plot_dat <- fig6_all |>
      dplyr::mutate(
        district_num = as.integer(district),
        scenario = factor(
          scenario,
          levels = 1:3,
          labels = paste0(
            "Scenario ",
            1:3
          )
        )
      ) |>
      dplyr::arrange(
        scenario,
        district_num
      )
    
    
    # Verify that only the requested replication remains
    if (
      any(
        fig6_plot_dat$rep_id != selected_rep_id
      )
    ) {
      stop(
        "The Figure 6 data contain replication IDs other than ",
        selected_rep_id,
        "."
      )
    }
    
    
    # Display the number of districts retained by scenario
    fig6_replication_check <- fig6_plot_dat |>
      dplyr::count(
        scenario,
        rep_id,
        name = "n_districts"
      )
    
    print(fig6_replication_check)
    
    
    # --------------------------------------------------------
    # 6.3 Construct Figure 6
    # --------------------------------------------------------
    
    fig6 <- ggplot2::ggplot(
      fig6_plot_dat,
      ggplot2::aes(
        x = district_num
      )
    ) +
      
      ggplot2::geom_hline(
        yintercept = 0,
        linetype = 2,
        linewidth = 0.35,
        color = "gray40"
      ) +
      
      ggplot2::geom_errorbar(
        ggplot2::aes(
          ymin = beta_lo,
          ymax = beta_hi
        ),
        width = 0.12,
        linewidth = 0.45,
        color = "black"
      ) +
      
      ggplot2::geom_point(
        ggplot2::aes(
          y = beta_med
        ),
        size = 1.8,
        color = "blue"
      ) +
      
      ggplot2::geom_point(
        ggplot2::aes(
          y = beta_true
        ),
        size = 1.8,
        color = "red"
      ) +
      
      ggplot2::facet_wrap(
        ~ scenario,
        nrow = 1
      ) +
      
      ggplot2::scale_x_continuous(
        breaks = sort(
          unique(
            fig6_plot_dat$district_num
          )
        ),
        minor_breaks = NULL
      ) +
      
      ggplot2::labs(
        title = paste0(
          "District-level posterior beta summaries"
        ),
        x = "Location",
        y = expression(beta)
      ) +
      
      ggplot2::theme_bw(
        base_size = 12
      ) +
      
      ggplot2::theme(
        plot.title = ggplot2::element_text(
          face = "bold",
          hjust = 0,
          size = 13
        ),
        
        strip.background = ggplot2::element_rect(
          fill = "grey85",
          color = "black",
          linewidth = 0.6
        ),
        
        strip.text = ggplot2::element_text(
          face = "bold",
          color = "black"
        ),
        
        panel.grid.major.x = ggplot2::element_line(
          color = "grey90",
          linewidth = 0.25
        ),
        
        panel.grid.major.y = ggplot2::element_line(
          color = "grey90",
          linewidth = 0.25
        ),
        
        panel.grid.minor = ggplot2::element_blank(),
        
        panel.border = ggplot2::element_rect(
          color = "black",
          fill = NA,
          linewidth = 0.7
        ),
        
        axis.text.x = ggplot2::element_text(
          size = 7,
          color = "black"
        ),
        
        axis.text.y = ggplot2::element_text(
          color = "black"
        ),
        
        axis.title = ggplot2::element_text(
          face = "bold"
        ),
        
        legend.position = "none"
      )
    
    
    # --------------------------------------------------------
    # 6.4 Save Figure 6
    # --------------------------------------------------------
    
    save_both(
      fig6,
      paste0(
        "Figure6_district_level_beta_summary_rep_",
        sprintf(
          "%03d",
          selected_rep_id
        )
      ),
      width = 9.5,
      height = 4.2
    )
  }
}


############################################################
# Figure A4: District-level beta_i posterior summaries
############################################################

# fig6_all <- purrr::map_dfr(seq_along(fig5_files), function(s) {
#   f <- fig5_files[[s]]
#   
#   if (!file.exists(f)) {
#     warning("Missing file: ", f)
#     return(NULL)
#   }
#   
#   read_csv(f, show_col_types = FALSE) |>
#     mutate(scenario = factor(s, levels = 1:3))
# })
# 
# if (nrow(fig6_all) > 0) {
#   
#   fig6_plot_dat <- fig6_all |>
#     mutate(
#       district_num = as.integer(district),
#       scenario = factor(scenario, levels = 1:3)
#     )
#   
#   fig6 <- ggplot(fig6_plot_dat, aes(x = district_num)) +
#     
#     geom_hline(
#       yintercept = 0,
#       linetype = 2,
#       linewidth = 0.35,
#       color = "gray40"
#     ) +
#     
#     geom_errorbar(
#       aes(ymin = beta_lo, ymax = beta_hi),
#       width = 0.12,
#       linewidth = 0.45,
#       color = "black"
#     ) +
#     
#     geom_point(
#       aes(y = beta_med),
#       size = 1.8,
#       color = "blue"
#     ) +
#     
#     geom_point(
#       aes(y = beta_true),
#       size = 1.8,
#       color = "red"
#     ) +
#     
#     facet_wrap(
#       ~ scenario,
#       nrow = 1
#     ) +
#     
#     scale_x_continuous(
#       breaks = sort(unique(fig6_plot_dat$district_num)),
#       minor_breaks = NULL
#     ) +
#     
#     labs(
#       title = "District-level posterior beta summaries by scenario",
#       x = "Location",
#       y = expression(beta)
#     ) +
#     
#     theme_bw(base_size = 12) +
#     
#     theme(
#       plot.title = element_text(
#         face = "bold",
#         hjust = 0,
#         size = 13
#       ),
#       
#       strip.background = element_rect(
#         fill = "grey85",
#         color = "black",
#         linewidth = 0.6
#       ),
#       
#       strip.text = element_text(
#         face = "bold",
#         color = "black"
#       ),
#       
#       panel.grid.major.x = element_line(
#         color = "grey90",
#         linewidth = 0.25
#       ),
#       
#       panel.grid.major.y = element_line(
#         color = "grey90",
#         linewidth = 0.25
#       ),
#       
#       panel.grid.minor = element_blank(),
#       
#       panel.border = element_rect(
#         color = "black",
#         fill = NA,
#         linewidth = 0.7
#       ),
#       
#       axis.text.x = element_text(
#         size = 7,
#         color = "black"
#       ),
#       
#       axis.text.y = element_text(
#         color = "black"
#       ),
#       
#       axis.title = element_text(
#         face = "bold"
#       ),
#       
#       legend.position = "none"
#     )
#   
#   save_both(
#     fig6,
#     "Figure6_district_level_beta_summary",
#     width = 9.5,
#     height = 4.2
#   )
# }


