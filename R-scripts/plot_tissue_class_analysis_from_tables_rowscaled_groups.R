#!/usr/bin/env Rscript
#' Plot tissue class analysis from MATLAB exported tables
#' 
#' This script loads CSV tables exported by run_tissue_class_analysis.m
#' and generates publication-quality threshold and derivative plots using ggplot2.
#'
#' Usage: Rscript plot_tissue_class_analysis_from_tables.R <tableDir> <outDir>
#' Example: Rscript plot_tissue_class_analysis_from_tables.R \
#'   ~/MSc_project/Dissemination/tissue_class_analysis/tissue_v2/metric_tables \
#'   ~/MSc_project/Figures/analyzed_plots

suppressPackageStartupMessages({
  library(ggplot2)
  library(scales)
  library(tidyr)
  library(dplyr)
  library(cowplot)
  library(purrr)
})

metric_colors <- c(
  "R1map" = "#1B9E77",
  "Ratio" = "#D95F02",
  "ICVF" = "#7570B3",
  "ISOVF" = "#E7298A",
  "OD" = "#66A61E"
)

palette_v4 <- c(
  "#1B9E77",
  "#D95F02",
  "#7570B3",
  "#E7298A",
  "#66A61E",
  "#A6761D"
)

class_labels <- c(
  corticalGM = "Cortical GM",
  subcorticalGM = "Subcortical GM",
  cerebellarGM = "Cerebellar GM",
  whiteMatter = "Cerebral WM",
  cerebellarWM = "Cerebellar WM",
  csf = "CSF"
)

plot_order <- c("corticalGM", "subcorticalGM", "cerebellarGM", "whiteMatter", "cerebellarWM", "csf")

# =====================================================================
# MAIN EXECUTION
# =====================================================================

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop("Usage: Rscript plot_tissue_class_analysis_from_tables.R <tableDir> [outDir]\n",
       "Example: Rscript plot_tissue_class_analysis_from_tables.R ~/data/metric_tables ~/output")
}

table_dir <- args[1]
out_dir <- if (length(args) > 1) args[2] else dirname(table_dir)

if (!dir.exists(table_dir)) {
  stop("Table directory does not exist: ", table_dir)
}

if (!dir.exists(out_dir)) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
}

# Find all table files
table_files <- list.files(table_dir, pattern = "_by_threshold\\.csv$", full.names = TRUE)

if (length(table_files) == 0) {
  stop("No table files found in ", table_dir)
}

cat("Found", length(table_files), "table files\n")

# Parse each file
all_data <- map_df(table_files, function(f) {
  # Extract class and metric from filename
  basename <- basename(f)
  parts <- strsplit(basename, "_by_threshold")[[1]][1]
  parts_split <- strsplit(parts, "_")[[1]]
  
  # Last element is metric, everything before is class
  metric <- tail(parts_split, 1)
  class_name <- paste(head(parts_split, -1), collapse = "_")
  
  # Read table
  tbl <- read.csv(f, check.names = FALSE, stringsAsFactors = FALSE)
  
  # Reshape from wide to long format
  # Rows: mean, std, n_subjects
  # Columns: thresholds
  
  stats_long <- tbl %>%
    pivot_longer(starts_with("thr_"), names_to = "threshold_key", values_to = "value") %>%
    mutate(
      threshold = as.numeric(gsub("thr_", "", gsub("p", ".", threshold_key))),
      stat = statistic,
      class_name = class_name,
      metric = metric
    ) %>%
    select(class_name, metric, stat, threshold, value) %>%
    pivot_wider(names_from = stat, values_from = value)
  
  return(stats_long)
})

cat("Loaded data with", nrow(all_data), "rows\n")

# Compute standard error (SE) when a per-threshold subject count column exists
if ("n_subjects" %in% names(all_data)) {
  all_data <- all_data %>% mutate(se = std / sqrt(n_subjects))
} else if ("n" %in% names(all_data)) {
  all_data <- all_data %>% mutate(se = std / sqrt(n))
} else if ("ns" %in% names(all_data)) {
  all_data <- all_data %>% mutate(se = std / sqrt(ns))
} else {
  # Fallback: if no subject-count column is available, use std (so behaviour is unchanged)
  all_data <- all_data %>% mutate(se = std)
  warning("No per-threshold subject count column found in tables; using std as fallback for ribbons (not SE).")
}

# Get unique metrics
metrics <- unique(all_data$metric)
cat("Metrics found:", paste(metrics, collapse = ", "), "\n")

# =====================================================================
# THRESHOLD CURVE PLOTS
# =====================================================================

cat("\nGenerating threshold curve plots...\n")

out_curves_dir <- file.path(out_dir, "threshold_curves")
if (!dir.exists(out_curves_dir)) {
  dir.create(out_curves_dir, recursive = TRUE, showWarnings = FALSE)
}

out_curves_panel_dir <- file.path(out_curves_dir, "individual_panels")
if (!dir.exists(out_curves_panel_dir)) {
  dir.create(out_curves_panel_dir, recursive = TRUE, showWarnings = FALSE)
}

metrics <- setdiff(metrics, "ISOVF")
all_data <- all_data %>% filter(metric %in% metrics)

for (metric in metrics) {
  
  plot_data <- all_data %>%
    filter(metric == !!metric) %>%
    mutate(
      class_name = factor(class_name, levels = plot_order),
      class_label = recode(class_name, !!!class_labels)
    ) %>%
    arrange(class_name, threshold)
  
  if (nrow(plot_data) == 0) {
    next
  }

  threshold_pad_data <- plot_data %>%
    group_by(class_label) %>%
    summarise(
      ymin = min(mean - 1.96 * se, na.rm = TRUE),
      ymax = max(mean + 1.96 * se, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      span = pmax(ymax - ymin, 1e-6),
      ymin = ymin - 0.18 * span,
      ymax = ymax + 0.28 * span
    )

  metric_color <- metric_colors[[metric]]
  
  p <- ggplot(plot_data, aes(x = threshold, y = mean, color = class_name, fill = class_name)) +
    facet_wrap(~class_label, nrow = 2, ncol = 3, scales = "free_y") +
    geom_blank(data = threshold_pad_data, aes(y = ymin), inherit.aes = FALSE) +
    geom_blank(data = threshold_pad_data, aes(y = ymax), inherit.aes = FALSE) +
    geom_ribbon(aes(ymin = mean - 1.96 * se, ymax = mean + 1.96 * se), 
                alpha = 0.15, color = NA) +
    geom_line(linewidth = 1.1) +
    geom_point(size = 2.5) +
    scale_x_continuous(breaks = unique(plot_data$threshold),
                       expand = expansion(mult = c(0.02, 0.02))) +
    scale_y_continuous(expand = expansion(mult = c(0.02, 0.02))) +
    scale_color_manual(values = rep(metric_color, length(plot_order)), guide = "none") +
    scale_fill_manual(values = rep(metric_color, length(plot_order)), guide = "none") +
    labs(
      title = sprintf("Tissue threshold curves | %s", metric),
      x = "Threshold",
      y = "Mean value",
      caption = "Ribbon shows 95% CI from subject variation"
    ) +
    theme_minimal(base_size = 13) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 13),
      panel.grid.major = element_line(color = "gray80", linewidth = 0.6),
      panel.grid.minor = element_line(color = "gray90", linewidth = 0.35),
      strip.text = element_text(size = 10, face = "bold", color = "black"),
      axis.text.x = element_text(color = "black", size = 13),
      axis.text.y = element_text(color = "black", size = 13)
    )

  out_file <- file.path(out_curves_dir, sprintf("%s_threshold_curves.png", tolower(metric)))
  ggsave(out_file, p, width = 14, height = 9, dpi = 220, bg = "white")
  cat("  Saved:", out_file, "\n")

  for (class_key in plot_order) {
    class_data <- plot_data %>% filter(class_name == class_key)
    if (nrow(class_data) == 0) {
      next
    }

    class_label <- class_labels[[class_key]]
    class_span <- max(class_data$mean + 1.96 * class_data$se, na.rm = TRUE) - min(class_data$mean - 1.96 * class_data$se, na.rm = TRUE)
    if (!is.finite(class_span) || class_span <= 0) {
      class_span <- 1e-6
    }
    class_ymin <- min(class_data$mean - 1.96 * class_data$se, na.rm = TRUE) - 0.18 * class_span
    class_ymax <- max(class_data$mean + 1.96 * class_data$se, na.rm = TRUE) + 0.28 * class_span

    p_class <- ggplot(class_data, aes(x = threshold, y = mean, color = class_name, fill = class_name)) +
      geom_blank(aes(y = class_ymin)) +
      geom_blank(aes(y = class_ymax)) +
      geom_ribbon(aes(ymin = mean - 1.96 * se, ymax = mean + 1.96 * se), alpha = 0.15, color = NA) +
      geom_line(linewidth = 1.1) +
      geom_point(size = 2.5) +
      scale_x_continuous(breaks = unique(class_data$threshold), expand = expansion(mult = c(0.02, 0.02))) +
      scale_y_continuous(expand = expansion(mult = c(0.02, 0.02))) +
      scale_color_manual(values = metric_color, guide = "none") +
      scale_fill_manual(values = metric_color, guide = "none") +
      labs(
        title = sprintf("Tissue threshold curves | %s | %s", metric, class_label),
        x = "Threshold",
        y = "Mean value",
        caption = "Ribbon shows 95% CI from subject variation"
      ) +
      theme_minimal(base_size = 13) +
      theme(
        plot.title = element_text(hjust = 0.5, face = "bold", size = 13),
        panel.grid.major = element_line(color = "gray80", linewidth = 0.6),
        panel.grid.minor = element_line(color = "gray90", linewidth = 0.35),
        axis.text.x = element_text(color = "black", size = 13),
        axis.text.y = element_text(color = "black", size = 13)
      )

    out_panel_file <- file.path(out_curves_panel_dir, sprintf("%s_%s_threshold_curve.png", tolower(metric), class_key))
    ggsave(out_panel_file, p_class, width = 5.5, height = 4.5, dpi = 220, bg = "white")
    cat("    Saved panel:", out_panel_file, "\n")
  }

  
}
cat("\nGenerating tissue-class derivative plots (spline-smoothed)...\n")
out_tissue_spline_dir <- file.path(out_dir, "by_tissue_class_derivatives_spline")
if (!dir.exists(out_tissue_spline_dir)) {
  dir.create(out_tissue_spline_dir, recursive = TRUE, showWarnings = FALSE)
}

# Prepare all derivative data for all metrics and classes
  all_deriv_data <- all_data %>%
  arrange(class_name, metric, threshold) %>%
  group_by(class_name, metric) %>%
  mutate(
    deriv = c(NA, diff(mean) / diff(threshold)),
    deriv_se = c(NA, sqrt(se[-1]^2 + se[-n()]^2) / diff(threshold)),
    threshold_mid = c(NA, threshold[-1] - diff(threshold) / 2)
  ) %>%
  filter(!is.na(deriv)) %>%
  ungroup() %>%
  mutate(
    metric = factor(metric, levels = metrics),
    class_label = factor(recode(class_name, !!!class_labels), levels = c('Cortical GM','Subcortical GM','Cerebellar GM','Cerebral WM','Cerebellar WM','CSF'))
  )

# Create spline data for all tissue-metric combinations
spline_deriv_data <- all_deriv_data %>%
  group_by(class_name, metric) %>%
  arrange(threshold_mid) %>%
  do({
    grp <- .
    if (nrow(grp) > 2) {
      spl <- spline(grp$threshold_mid, grp$deriv, n = 150, method = "natural")
      tibble(
        threshold_mid = spl$x,
        deriv_smooth = spl$y,
        class_name = first(grp$class_name),
        class_label = first(grp$class_label),
        metric = first(grp$metric)
      )
    } else {
      tibble(
        threshold_mid = grp$threshold_mid,
        deriv_smooth = grp$deriv,
        class_name = first(grp$class_name),
        class_label = first(grp$class_label),
        metric = first(grp$metric)
      )
    }
  }) %>%
  ungroup()

# Create grouped faceted plots so GM and WM share y-axis ranges.
gm_classes <- c('corticalGM', 'subcorticalGM', 'cerebellarGM')
wm_classes <- c('whiteMatter', 'cerebellarWM')
csf_classes <- c('csf')

# helper to add small padding to limits
pad_limits <- function(rng, pad_frac = 0.05) {
  if (any(!is.finite(rng))) return(rng)
  d <- diff(rng)
  if (d == 0) d <- abs(rng[1]) * 0.1 + 1e-6
  c(rng[1] - pad_frac * d, rng[2] + pad_frac * d)
}

# GM limits (consider both raw deriv points and spline smoothed values)
gm_vals <- c(
  all_deriv_data$deriv[all_deriv_data$class_name %in% gm_classes],
  spline_deriv_data$deriv_smooth[spline_deriv_data$class_name %in% gm_classes]
)
gm_lower <- pad_limits(range(gm_vals, na.rm = TRUE))[1]
gm_rng <- c(gm_lower, 0.1)

# WM + CSF limits (shared second row scale)
wm_csf_vals <- c(
  all_deriv_data$deriv[all_deriv_data$class_name %in% c(wm_classes, csf_classes)],
  spline_deriv_data$deriv_smooth[spline_deriv_data$class_name %in% c(wm_classes, csf_classes)]
)
wm_csf_rng <- pad_limits(range(wm_csf_vals, na.rm = TRUE))

make_y_breaks <- function(lims) {
  pretty(lims, n = 8)
}

make_derivative_panel <- function(data_df, smooth_df, class_key, class_title, y_limits = NULL, line_alpha = 0.9, point_alpha = 0.8, line_y_col = "deriv_smooth") {
  class_data <- data_df %>% filter(class_name == class_key)
  class_smooth <- smooth_df %>% filter(class_name == class_key)
  class_smooth$line_y <- class_smooth[[line_y_col]]

  p <- ggplot(class_data, aes(x = threshold_mid, y = deriv, color = metric, shape = metric)) +
    geom_line(data = class_smooth, aes(y = line_y), linewidth = 1.1, alpha = line_alpha) +
    geom_point(size = 2.5, alpha = point_alpha) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "black", alpha = 0.4, linewidth = 0.8) +
    scale_x_continuous(breaks = scales::pretty_breaks(n = 6), expand = expansion(mult = c(0.02, 0.02))) +
    scale_color_manual(values = metric_colors, name = "Metric") +
    scale_shape_manual(values = c(16, 17, 15, 18, 8), name = "Metric") +
    labs(
      title = class_title,
      x = "Threshold (midpoint)",
      y = "Derivative (d/dthreshold)"
    ) +
    theme_minimal(base_size = 13) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 13),
      panel.grid.major = element_line(color = "gray80", linewidth = 0.6),
      panel.grid.minor = element_line(color = "gray90", linewidth = 0.35),
      plot.caption = element_text(size = 9, color = "gray60"),
      axis.text.x = element_text(color = "black", size = 13),
      axis.text.y = element_text(color = "black", size = 13),
      legend.position = "right",
      legend.text = element_text(size = 9)
    )

  if (!is.null(y_limits)) {
    p <- p + scale_y_continuous(breaks = make_y_breaks, limits = y_limits)
  } else {
    p <- p + scale_y_continuous(breaks = make_y_breaks)
  }

  p
}

save_panel_png <- function(plot_obj, file_path, width = 5, height = 4.5) {
  ggsave(file_path, plot_obj, width = width, height = height, dpi = 220, bg = "white")
}

save_panel_set <- function(panel_defs, out_dir, file_prefix, width = 5, height = 4.5) {
  if (!dir.exists(out_dir)) {
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  }

  panels <- list()
  for (def in panel_defs) {
    panel_plot <- make_derivative_panel(
      data_df = def$data,
      smooth_df = def$smooth,
      class_key = def$class_key,
      class_title = def$class_title,
      y_limits = def$y_limits,
      line_alpha = def$line_alpha,
      point_alpha = def$point_alpha,
      line_y_col = if (!is.null(def$line_y_col)) def$line_y_col else "deriv_smooth"
    )
    panels[[def$class_key]] <- panel_plot
    save_panel_png(panel_plot, file.path(out_dir, sprintf("%s_%s.png", file_prefix, def$class_key)), width = width, height = height)
  }

  panels
}

gm_panel_defs <- list(
  list(data = all_deriv_data, smooth = spline_deriv_data, class_key = 'corticalGM', class_title = 'Cortical GM', y_limits = gm_rng, line_alpha = 0.9, point_alpha = 0.8),
  list(data = all_deriv_data, smooth = spline_deriv_data, class_key = 'subcorticalGM', class_title = 'Subcortical GM', y_limits = gm_rng, line_alpha = 0.9, point_alpha = 0.8),
  list(data = all_deriv_data, smooth = spline_deriv_data, class_key = 'cerebellarGM', class_title = 'Cerebellar GM', y_limits = gm_rng, line_alpha = 0.9, point_alpha = 0.8)
)
wm_panel_defs <- list(
  list(data = all_deriv_data, smooth = spline_deriv_data, class_key = 'whiteMatter', class_title = 'Cerebral WM', y_limits = wm_csf_rng, line_alpha = 0.9, point_alpha = 0.8),
  list(data = all_deriv_data, smooth = spline_deriv_data, class_key = 'cerebellarWM', class_title = 'Cerebellar WM', y_limits = wm_csf_rng, line_alpha = 0.9, point_alpha = 0.8)
)
csf_panel_defs <- list(
  list(data = all_deriv_data, smooth = spline_deriv_data, class_key = 'csf', class_title = 'CSF', y_limits = wm_csf_rng, line_alpha = 0.9, point_alpha = 0.8)
)

gm_panels <- save_panel_set(gm_panel_defs, file.path(out_tissue_spline_dir, "individual_panels"), "spline")
wm_panels <- save_panel_set(wm_panel_defs, file.path(out_tissue_spline_dir, "individual_panels"), "spline")
csf_panels <- save_panel_set(csf_panel_defs, file.path(out_tissue_spline_dir, "individual_panels"), "spline")

gm_panels_noleg <- lapply(gm_panels, function(p) p + theme(legend.position = "none"))
wm_panels_noleg <- lapply(wm_panels, function(p) p + theme(legend.position = "none"))
csf_panels_noleg <- lapply(csf_panels, function(p) p + theme(legend.position = "none"))

legend_plot <- cowplot::get_legend(
  gm_panels[['corticalGM']] +
    theme(
      legend.position = "bottom",
      legend.direction = "horizontal",
      legend.box = "horizontal"
    )
)

combined_panels <- cowplot::plot_grid(
  gm_panels_noleg[['corticalGM']], gm_panels_noleg[['subcorticalGM']], gm_panels_noleg[['cerebellarGM']],
  wm_panels_noleg[['whiteMatter']], wm_panels_noleg[['cerebellarWM']], csf_panels_noleg[['csf']],
  ncol = 3
)

combined_plot <- cowplot::plot_grid(combined_panels, legend_plot, ncol = 1, rel_heights = c(1, 0.14))
out_file <- file.path(out_tissue_spline_dir, "all_derivatives_by_tissue_spline.png")
ggsave(out_file, combined_plot, width = 14, height = 9, dpi = 220, bg = "white")
cat("  Saved:", out_file, "\n")

# =====================================================================
# DERIVATIVE PLOTS BY TISSUE CLASS (ALL METRICS TOGETHER - LINEAR)
# =====================================================================

cat("\nGenerating tissue-class derivative plots (point-to-point)...\n")

out_tissue_linear_dir <- file.path(out_dir, "by_tissue_class_derivatives_linear")
if (!dir.exists(out_tissue_linear_dir)) {
  dir.create(out_tissue_linear_dir, recursive = TRUE, showWarnings = FALSE)
}

# Create grouped linear derivative plots so GM and WM share y-axis ranges.
# Reuse gm_rng and wm_rng from above (computed from spline data) for consistent scaling.
gm_panel_defs_lin <- list(
  list(data = all_deriv_data, smooth = all_deriv_data, class_key = 'corticalGM', class_title = 'Cortical GM', y_limits = gm_rng, line_alpha = 0.8, point_alpha = 0.8, line_y_col = 'deriv'),
  list(data = all_deriv_data, smooth = all_deriv_data, class_key = 'subcorticalGM', class_title = 'Subcortical GM', y_limits = gm_rng, line_alpha = 0.8, point_alpha = 0.8, line_y_col = 'deriv'),
  list(data = all_deriv_data, smooth = all_deriv_data, class_key = 'cerebellarGM', class_title = 'Cerebellar GM', y_limits = gm_rng, line_alpha = 0.8, point_alpha = 0.8, line_y_col = 'deriv')
)
wm_panel_defs_lin <- list(
  list(data = all_deriv_data, smooth = all_deriv_data, class_key = 'whiteMatter', class_title = 'Cerebral WM', y_limits = wm_csf_rng, line_alpha = 0.8, point_alpha = 0.8, line_y_col = 'deriv'),
  list(data = all_deriv_data, smooth = all_deriv_data, class_key = 'cerebellarWM', class_title = 'Cerebellar WM', y_limits = wm_csf_rng, line_alpha = 0.8, point_alpha = 0.8, line_y_col = 'deriv')
)
csf_panel_defs_lin <- list(
  list(data = all_deriv_data, smooth = all_deriv_data, class_key = 'csf', class_title = 'CSF', y_limits = wm_csf_rng, line_alpha = 0.8, point_alpha = 0.8, line_y_col = 'deriv')
)

gm_panels_lin <- save_panel_set(gm_panel_defs_lin, file.path(out_tissue_linear_dir, "individual_panels"), "linear")
wm_panels_lin <- save_panel_set(wm_panel_defs_lin, file.path(out_tissue_linear_dir, "individual_panels"), "linear")
csf_panels_lin <- save_panel_set(csf_panel_defs_lin, file.path(out_tissue_linear_dir, "individual_panels"), "linear")

gm_panels_lin_noleg <- lapply(gm_panels_lin, function(p) p + theme(legend.position = "none"))
wm_panels_lin_noleg <- lapply(wm_panels_lin, function(p) p + theme(legend.position = "none"))
csf_panels_lin_noleg <- lapply(csf_panels_lin, function(p) p + theme(legend.position = "none"))

legend_plot_lin <- cowplot::get_legend(
  gm_panels_lin[['corticalGM']] +
    theme(
      legend.position = "bottom",
      legend.direction = "horizontal",
      legend.box = "horizontal"
    )
)

combined_panels_lin <- cowplot::plot_grid(
  gm_panels_lin_noleg[['corticalGM']], gm_panels_lin_noleg[['subcorticalGM']], gm_panels_lin_noleg[['cerebellarGM']],
  wm_panels_lin_noleg[['whiteMatter']], wm_panels_lin_noleg[['cerebellarWM']], csf_panels_lin_noleg[['csf']],
  ncol = 3
)

combined_plot_lin <- cowplot::plot_grid(combined_panels_lin, legend_plot_lin, ncol = 1, rel_heights = c(1, 0.14))
out_file <- file.path(out_tissue_linear_dir, "all_derivatives_by_tissue_linear.png")
ggsave(out_file, combined_plot_lin, width = 14, height = 9, dpi = 220, bg = "white")
cat("  Saved:", out_file, "\n")

# =====================================================================
# DERIVATIVE PLOTS (SPLINE SMOOTHED VERSION)
# =====================================================================

cat("\nGenerating derivative plots with spline smoothing...\n")

out_deriv_dir <- file.path(out_dir, "derivatives_spline")
if (!dir.exists(out_deriv_dir)) {
  dir.create(out_deriv_dir, recursive = TRUE, showWarnings = FALSE)
}

for (metric in metrics) {
  
  plot_data_base <- all_data %>%
    filter(metric == !!metric) %>%
    arrange(class_name, threshold) %>%
    mutate(
      class_name = factor(class_name, levels = plot_order),
      class_label = recode(class_name, !!!class_labels)
    )
  
  if (nrow(plot_data_base) == 0) {
    next
  }
  
  # Compute derivatives at midpoints for each class
  deriv_data <- plot_data_base %>%
    group_by(class_name) %>%
    arrange(threshold) %>%
    mutate(
      # Discrete derivative
      deriv = c(NA, diff(mean) / diff(threshold)),
      deriv_se = c(NA, sqrt(se[-1]^2 + se[-n()]^2) / diff(threshold)),
      threshold_mid = c(NA, threshold[-1] - diff(threshold) / 2)
    ) %>%
    filter(!is.na(deriv)) %>%
    ungroup() %>%
    mutate(class_label = recode(class_name, !!!class_labels))
  
  if (nrow(deriv_data) == 0) {
    next
  }
  
  # Generate spline data for interpolation (using base spline, like MATLAB)
  spline_data <- deriv_data %>%
    group_by(class_name) %>%
    arrange(threshold_mid) %>%
    do({
      grp <- .
      if (nrow(grp) > 2) {
        # Use base R's spline() for interpolation through all points (like MATLAB)
        spl <- spline(grp$threshold_mid, grp$deriv, n = 150, method = "natural")
        tibble(
          threshold_mid = spl$x,
          deriv_smooth = spl$y,
          class_name = first(grp$class_name),
          class_label = first(grp$class_label)
        )
      } else {
        tibble(
          threshold_mid = grp$threshold_mid,
          deriv_smooth = grp$deriv,
          class_name = first(grp$class_name),
          class_label = first(grp$class_label)
        )
      }
    }) %>%
    ungroup()
  
  p <- ggplot(deriv_data, aes(x = threshold_mid, y = deriv, color = class_name, shape = class_name)) +
    geom_line(data = spline_data, aes(y = deriv_smooth), 
              linewidth = 1.1, alpha = 0.9) +
    geom_point(size = 3, alpha = 0.8) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "black", alpha = 0.4, linewidth = 0.8) +
    scale_x_continuous(breaks = unique(deriv_data$threshold_mid),
                       expand = expansion(mult = c(0.02, 0.02))) +
    scale_color_manual(values = palette_v4[seq_along(plot_order)], name = "Tissue Class") +
    scale_shape_manual(values = c(16, 17, 15, 18, 8, 4), name = "Tissue Class") +
    labs(
      title = sprintf("Tissue derivatives | %s (spline-interpolated, x=midpoints)", metric),
      x = "Threshold (midpoint between steps)",
      y = "Derivative (d/dthreshold)",
      caption = "Derivative calculated between consecutive thresholds at midpoint; curves interpolated through all points"
    ) +
    theme_minimal(base_size = 13) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 13),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "gray90"),
      plot.caption = element_text(size = 9, color = "gray60"),
      axis.text.x = element_text(color = "black", size = 13),
      axis.text.y = element_text(color = "black", size = 13),
      legend.position = "right",
      legend.text = element_text(size = 10)
    )
  
  out_file <- file.path(out_deriv_dir, sprintf("%s_derivatives_spline.png", tolower(metric)))
  ggsave(out_file, p, width = 14, height = 9, dpi = 220, bg = "white")
  cat("  Saved:", out_file, "\n")
}

# =====================================================================
# DERIVATIVE PLOTS (LINEAR VERSION - POINT TO POINT)
# =====================================================================

cat("\nGenerating derivative plots with point-to-point lines...\n")

out_deriv_linear_dir <- file.path(out_dir, "derivatives_linear")
if (!dir.exists(out_deriv_linear_dir)) {
  dir.create(out_deriv_linear_dir, recursive = TRUE, showWarnings = FALSE)
}

for (metric in metrics) {
  
  plot_data_base <- all_data %>%
    filter(metric == !!metric) %>%
    arrange(class_name, threshold) %>%
    mutate(
      class_name = factor(class_name, levels = plot_order),
      class_label = recode(class_name, !!!class_labels)
    )
  
  if (nrow(plot_data_base) == 0) {
    next
  }
  
  # Compute derivatives at midpoints for each class
  deriv_data <- plot_data_base %>%
    group_by(class_name) %>%
    arrange(threshold) %>%
    mutate(
      # Discrete derivative
      deriv = c(NA, diff(mean) / diff(threshold)),
      deriv_se = c(NA, sqrt(se[-1]^2 + se[-n()]^2) / diff(threshold)),
      threshold_mid = c(NA, threshold[-1] - diff(threshold) / 2)
    ) %>%
    filter(!is.na(deriv)) %>%
    ungroup() %>%
    mutate(class_label = recode(class_name, !!!class_labels))
  
  if (nrow(deriv_data) == 0) {
    next
  }
  
  p <- ggplot(deriv_data, aes(x = threshold_mid, y = deriv, color = class_name, shape = class_name)) +
    geom_line(linewidth = 1.1, alpha = 0.8) +
    geom_point(size = 3, alpha = 0.8) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "black", alpha = 0.4, linewidth = 0.8) +
    scale_x_continuous(breaks = unique(deriv_data$threshold_mid),
                       expand = expansion(mult = c(0.02, 0.02))) +
    scale_color_manual(values = palette_v4[seq_along(plot_order)], name = "Tissue Class") +
    scale_shape_manual(values = c(16, 17, 15, 18, 8, 4), name = "Tissue Class") +
    labs(
      title = sprintf("Tissue derivatives | %s (point-to-point, x=midpoints)", metric),
      x = "Threshold (midpoint between steps)",
      y = "Derivative (d/dthreshold)",
      caption = "Derivative calculated between consecutive thresholds at midpoint"
    ) +
    theme_minimal(base_size = 13) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 13),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "gray90"),
      plot.caption = element_text(size = 9, color = "gray60"),
      axis.text.x = element_text(color = "black", size = 13),
      axis.text.y = element_text(color = "black", size = 13),
      legend.position = "right",
      legend.text = element_text(size = 10)
    )
  
  out_file <- file.path(out_deriv_linear_dir, sprintf("%s_derivatives_linear.png", tolower(metric)))
  ggsave(out_file, p, width = 14, height = 9, dpi = 220, bg = "white")
  cat("  Saved:", out_file, "\n")
}

cat("\n=== All plots generated successfully ===\n")
cat("Output directory:", out_dir, "\n")
