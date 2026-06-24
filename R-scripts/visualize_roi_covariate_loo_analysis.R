library(ggplot2)
library(dplyr)
library(tidyr)
library(stringr)
library(see)
library(scales)

args <- commandArgs(trailingOnly = TRUE)
input_csv <- if (length(args) >= 1 && nzchar(args[1])) args[1] else Sys.getenv('LOO_SUMMARY_CSV', unset = '')
out_dir <- if (length(args) >= 2 && nzchar(args[2])) args[2] else Sys.getenv('LOO_PLOT_DIR', unset = '')

if (!nzchar(input_csv)) {
  stop('Provide the LOO summary CSV path as the first argument or set LOO_SUMMARY_CSV.')
}
if (!file.exists(input_csv)) {
  stop(sprintf('Input CSV does not exist: %s', input_csv))
}
if (!nzchar(out_dir)) {
  out_dir <- file.path(dirname(input_csv), 'loo_plots_v3')
}
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

analysis_data <- read.csv(input_csv, stringsAsFactors = FALSE)

required_cols <- c(
  'roi', 'metric', 'left_out_covariate',
  'delta_r2', 'full_r2', 'reduced_r2',
  'full_beta', 'std_full_beta'
)
missing_cols <- setdiff(required_cols, names(analysis_data))
if (length(missing_cols) > 0) {
  stop(sprintf('Input CSV is missing required columns: %s', paste(missing_cols, collapse = ', ')))
}

covariate_order <- c('age', 'gender', 'TIV', 'curvature', 'thickness')
metric_order <- c('R1', 'Ratio', 'ICVF')

covariate_palette <- c(
  'age' = '#2F4B7C',
  'gender' = '#D1495B',
  'TIV' = '#2A9D8F',
  'curvature' = '#E9C46A',
  'thickness' = '#F4A261'
)

metric_palette <- c(
  'R1' = '#1C9E77',
  'Ratio' = '#D85E05',
  'ICVF' = '#7560B2'
)

plot_specs <- list(
  list(column = 'delta_r2', label = 'Delta R²', suffix = 'delta_r2'),
  list(column = 'full_beta', label = 'Beta slope from full model', suffix = 'beta_raw'),
  list(column = 'std_full_beta', label = 'Standardized beta slope from standardized full model', suffix = 'beta_std')
)

pretty_covariate <- function(x) {
  dplyr::recode(x,
    'age' = 'Age',
    'gender' = 'Sex',
    'TIV' = 'TIV',
    'curvature' = 'Curvature',
    'thickness' = 'Thickness',
    .default = x
  )
}

pretty_metric <- function(x) {
  dplyr::recode(x,
    'R1' = 'R1',
    'Ratio' = 'Ratio',
    'ICVF' = 'ICVF',
    .default = x
  )
}

make_plot <- function(data, value_col, value_label, out_file, zero_floor = FALSE, hline_zero = FALSE) {
  plot_data <- data %>%
    mutate(
      left_out_covariate = factor(left_out_covariate, levels = covariate_order),
      metric = dplyr::case_when(
        tolower(metric) == 'r1' ~ 'R1',
        tolower(metric) == 'ratio' ~ 'Ratio',
        tolower(metric) == 'icvf' ~ 'ICVF',
        TRUE ~ as.character(metric)
      ),
      metric = factor(metric, levels = metric_order)
    ) %>%
    filter(is.finite(.data[[value_col]]))

  if (nrow(plot_data) == 0) {
    stop(sprintf('No finite rows available for %s.', value_col))
  }

  stats <- plot_data %>%
    group_by(left_out_covariate, metric) %>%
    summarise(
      median_value = median(.data[[value_col]], na.rm = TRUE),
      mean_value = mean(.data[[value_col]], na.rm = TRUE),
      .groups = 'drop'
    )

  print(paste('Summary for', value_col))
  print(stats)

  p <- ggplot(plot_data, aes(x = metric, y = .data[[value_col]], fill = metric)) +
    { if (hline_zero) geom_hline(yintercept = 0, linetype = 'dashed', color = 'grey40', linewidth = 0.5) } +
    geom_violinhalf(position = position_nudge(x = 0.12), width = 0.9) +
    geom_boxplot(position = position_nudge(x = 0.00), width = 0.08, outlier.shape = NA) +
    stat_summary(
      fun = mean,
      geom = 'point',
      shape = 23,
      size = 2,
      color = 'white',
      position = position_nudge(x = 0.00)
    ) +
    facet_wrap(~ left_out_covariate, nrow = 1, labeller = labeller(left_out_covariate = pretty_covariate)) +
    scale_fill_manual(values = metric_palette) +
    scale_x_discrete(labels = pretty_metric, expand = expansion(add = c(0.6, 0.9))) +
    labs(
      title = value_label,
      x = 'Metric',
      y = value_label,
      fill = 'Metric'
    ) +
    theme_classic(base_size = 13) +
    scale_y_continuous(
      labels = function(x) formatC(x, format = 'f', digits = 2),
      breaks = pretty_breaks(n = 10),
      limits = if (zero_floor) c(0, NA) else c(NA, NA),
      expand = if (zero_floor) expansion(mult = c(0, 0.05)) else expansion(mult = c(0.05, 0.05))
    ) +
    theme(
      plot.title = element_text(family = 'Times New Roman', face = 'bold', size = 16, hjust = 0.5),
      strip.background = element_rect(fill = 'grey95', color = 'grey80'),
      strip.text = element_text(face = 'bold'),
      panel.grid.major.y = element_line(color = 'grey75', linewidth = 0.6),
      panel.grid.minor.y = element_blank(),
      panel.grid.major.x = element_blank(),
      panel.grid.minor.x = element_blank(),
      panel.background = element_blank(),
      panel.border = element_rect(color = 'black', fill = NA, linewidth = 1.5),
      axis.text.x = element_text(angle = 15, hjust = 1),
      legend.position = 'bottom'
    )

  ggsave(out_file, p, width = 15.5, height = 5.6, dpi = 300)
  return(p)
}

plot_files <- list()
for (spec in plot_specs) {
  out_file <- file.path(out_dir, paste0('loo_v3_', spec$suffix, '.png'))
  plot_files[[spec$suffix]] <- out_file
  zero_floor <- spec$suffix %in% c('delta_r2')
  hline_zero <- spec$suffix %in% c('beta_raw', 'beta_std')
  make_plot(analysis_data, spec$column, spec$label, out_file, zero_floor = zero_floor, hline_zero = hline_zero)
}

summary_file <- file.path(out_dir, 'loo_v3_plot_summary.csv')
plot_summary <- analysis_data %>%
  group_by(left_out_covariate, metric) %>%
  summarise(
    mean_delta_r2 = mean(delta_r2, na.rm = TRUE),
    mean_full_beta = mean(full_beta, na.rm = TRUE),
    mean_std_full_beta = mean(std_full_beta, na.rm = TRUE),
    .groups = 'drop'
  )
write.csv(plot_summary, summary_file, row.names = FALSE)

cat('Saved LOO v3 plots in:\n')
cat(out_dir, '\n')
cat('Saved plot summary in:\n')
cat(summary_file, '\n')