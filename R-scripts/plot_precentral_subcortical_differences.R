#!/usr/bin/env Rscript
# Plots thresholded cortical vs subcortical relative differences in a single LOO-inspired panel.
# Usage:
# Rscript plot_precentral_subcortical_differences.R /path/to/precentral_subcortical_subject_differences.csv /path/to/outdir

args <- commandArgs(trailingOnly = TRUE)
input_csv <- if (length(args) >= 1 && nzchar(args[1])) args[1] else Sys.getenv('PRECENTRAL_DIFF_CSV', unset = '')
out_dir <- if (length(args) >= 2 && nzchar(args[2])) args[2] else Sys.getenv('OUT_DIR', unset = '.')

if (input_csv == '') {
  stop('Provide path to precentral_subcortical_subject_differences.csv as first arg or set PRECENTRAL_DIFF_CSV')
}
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

library(ggplot2)
library(dplyr)
library(see)
library(scales)

dat <- read.csv(input_csv, stringsAsFactors = FALSE)
if (nrow(dat) == 0) stop('Input CSV contains no rows')

metric_cols <- c(r1 = '#1C9E77', ratio = '#D85E05', icvf = '#7560B2')
metric_levels <- c('r1', 'ratio', 'icvf')
jitter_color <- 'black'

pretty_metric <- function(x) {
  dplyr::recode(x,
    'r1' = 'R1',
    'ratio' = 'Ratio',
    'icvf' = 'ICVF',
    .default = x
  )
}

plot_data <- dat %>%
  mutate(
    metric = factor(metric, levels = metric_levels),
    metric_label = factor(metric_label, levels = c('R1', 'Ratio', 'ICVF'))
  ) %>%
  filter(is.finite(rel_diff_pct))

if (nrow(plot_data) == 0) {
  stop('No finite rel_diff_pct rows available for plotting.')
}

p_rel <- ggplot(plot_data, aes(x = metric, y = rel_diff_pct)) +
  geom_violinhalf(aes(fill = metric), alpha = 1, position = position_nudge(x = 0.15), color = 'black') +
  geom_point(
    position = position_jitter(width = 0.03),
    size = 2.1,
    alpha = 0.55,
    shape = 16,
    color = jitter_color
  ) +
  geom_boxplot(
    aes(fill = metric),
    position = position_nudge(x = 0.10),
    width = 0.05,
    alpha = 1,
    outlier.shape = NA,
    linewidth = 0.35,
    color = 'black'
  ) +
  stat_summary(
    fun = mean,
    geom = 'point',
    shape = 23,
    size = 2,
    color = 'white',
    position = position_nudge(x = 0.10)
  ) +
  scale_fill_manual(values = metric_cols) +
  scale_x_discrete(labels = pretty_metric, limits = metric_levels) +
  scale_y_continuous(labels = function(x) format(x, nsmall = 2), breaks = scales::pretty_breaks(n = 10)) +
  labs(
    x = 'Metric',
    y = 'Relative difference (%)',
    title = 'Distribution of relative differences (subcortical - cortical)'
  ) +
  theme_classic() +
  theme(
    plot.title = element_text(family = 'Times New Roman', face = 'bold', size = 16, hjust = 0.5),
    panel.grid.major = element_line(color = 'grey80', linewidth = 0.5),
    panel.grid.minor = element_line(color = 'grey90', linewidth = 0.25),
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank(),
    panel.background = element_blank(),
    legend.position = 'none'
  )

out_rel <- file.path(out_dir, 'precentral_subcortical_rel_diff_distribution.png')
ggsave(out_rel, plot = p_rel, width = 8.5, height = 4.8, dpi = 300)

message('Saved: ', out_rel)

invisible(list(rel = out_rel))
