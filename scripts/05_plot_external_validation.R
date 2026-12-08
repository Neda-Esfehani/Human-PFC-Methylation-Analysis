#!/usr/bin/env Rscript

script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))))
source(file.path(script_dir, "lib", "gtm_utils.R"))
suppressPackageStartupMessages(library(ggplot2))

config_path <- parse_config_argument(
  "Plot independent external cell-type proportion validation"
)
config <- read_pipeline_config(config_path)
input_dir <- result_path(config, "03_external_validation", "results")
output_dir <- ensure_dir(result_path(config, "figures", "03_external_validation"))

direct_values <- fread(file.path(input_dir, "direct_proportion_values.tsv"))
direct_metrics <- fread(
  file.path(input_dir, "direct_proportion_metrics_by_cell_type.tsv")
)
bulkstyle_values <- fread(file.path(input_dir, "bulkstyle_proportion_values.tsv"))
bulkstyle_metrics <- fread(
  file.path(input_dir, "bulkstyle_proportion_metrics_by_cell_type.tsv")
)
method_summary <- fread(file.path(input_dir, "proportion_method_summary.tsv"))

cell_type_order <- CELL_TYPE_DISPLAY_ORDER
cell_type_labels <- setNames(cell_type_order, cell_type_order)
cell_type_labels["Micro"] <- "Micro/Endo"
for (table in list(
  direct_values, direct_metrics, bulkstyle_values, bulkstyle_metrics
)) {
  table[, cell_type := factor(cell_type, levels = cell_type_order)]
}

bulkstyle_labels <- bulkstyle_metrics[, .(
  cell_type,
  x = 0.04,
  y = 0.96,
  label = sprintf("r = %.3f\nRMSE = %.3f", pearson, rmse)
)]
p1 <- ggplot(
  bulkstyle_values,
  aes(true_fraction, estimated_fraction, color = cell_type)
) +
  geom_abline(slope = 1, intercept = 0, color = "grey55", linetype = 2) +
  geom_point(alpha = 0.55, size = 1.3) +
  geom_text(
    data = bulkstyle_labels,
    aes(x, y, label = label),
    inherit.aes = FALSE,
    hjust = 0,
    vjust = 1,
    size = 3.2,
    color = "black"
  ) +
  facet_wrap(~cell_type, labeller = as_labeller(cell_type_labels, default = label_value)) +
  scale_color_manual(values = CELL_TYPE_PALETTE, guide = "none") +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(
    x = "True external cell fraction",
    y = "Estimated cell fraction",
    title = "External pseudobulk cell-type proportion recovery",
    subtitle = "Bulk-style inferGEx; five-class unseen-donor validation"
  ) +
  theme_classic(base_size = 10) +
  theme(plot.title = element_text(face = "bold"))

metric_long <- melt(
  bulkstyle_metrics,
  id.vars = "cell_type",
  measure.vars = c("pearson", "rmse"),
  variable.name = "metric",
  value.name = "value"
)
metric_long[, metric := factor(
  metric,
  levels = c("pearson", "rmse"),
  labels = c("Pearson correlation", "RMSE")
)]
p2 <- ggplot(metric_long, aes(cell_type, value, fill = cell_type)) +
  geom_col(width = 0.68) +
  geom_text(aes(label = sprintf("%.3f", value)), vjust = -0.35, size = 3.2) +
  facet_wrap(~metric, ncol = 1, scales = "free_y") +
  scale_fill_manual(values = CELL_TYPE_PALETTE, guide = "none") +
  scale_x_discrete(labels = cell_type_labels) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(
    x = NULL,
    y = NULL,
    title = "External proportion accuracy by cell type",
    subtitle = sprintf(
      "%d unseen-donor snmC-seq/snmC-seq2 pseudobulks",
      uniqueN(bulkstyle_values$mixture_id)
    )
  ) +
  theme_classic(base_size = 10) +
  theme(
    strip.background = element_rect(fill = "grey94", color = NA),
    strip.text = element_text(face = "bold"),
    plot.title = element_text(face = "bold")
  )

p3 <- ggplot(bulkstyle_metrics, aes(cell_type, bias, fill = cell_type)) +
  geom_hline(yintercept = 0, color = "grey45", linewidth = 0.4) +
  geom_col(width = 0.68) +
  geom_text(
    aes(
      label = sprintf("%+.3f", bias),
      vjust = ifelse(bias >= 0, -0.4, 1.4)
    ),
    size = 3.2
  ) +
  scale_fill_manual(values = CELL_TYPE_PALETTE, guide = "none") +
  scale_x_discrete(labels = cell_type_labels) +
  scale_y_continuous(expand = expansion(mult = c(0.15, 0.15))) +
  labs(
    x = NULL,
    y = "Mean estimated minus true fraction",
    title = "External proportion bias"
  ) +
  theme_classic(base_size = 10) +
  theme(plot.title = element_text(face = "bold"))

method_plot <- melt(
  method_summary,
  id.vars = "method",
  measure.vars = c("median_mixture_pearson", "median_mixture_rmse"),
  variable.name = "metric",
  value.name = "value"
)
method_plot[, method := factor(
  method,
  levels = c(
    "Direct encoded-cell aggregation",
    "Bulk-style encoding and inferGEx"
  ),
  labels = c("Direct aggregation", "Bulk-style inferGEx")
)]
method_plot[, metric := factor(
  metric,
  levels = c("median_mixture_pearson", "median_mixture_rmse"),
  labels = c("Median per-mixture Pearson", "Median per-mixture RMSE")
)]
p4 <- ggplot(method_plot, aes(method, value, fill = method)) +
  geom_hline(yintercept = 0, color = "grey45", linewidth = 0.4) +
  geom_col(width = 0.62) +
  geom_text(
    aes(
      label = sprintf("%.3f", value),
      vjust = ifelse(value >= 0, -0.4, 1.4)
    ),
    size = 3.2
  ) +
  facet_wrap(~metric, ncol = 1, scales = "free_y") +
  scale_fill_manual(
    values = c("Direct aggregation" = "#6C757D", "Bulk-style inferGEx" = "#2A9D8F"),
    guide = "none"
  ) +
  scale_y_continuous(expand = expansion(mult = c(0.15, 0.15))) +
  labs(
    x = NULL,
    y = NULL,
    title = "Effect of bulk-style preprocessing on external transfer"
  ) +
  theme_classic(base_size = 10) +
  theme(
    strip.background = element_rect(fill = "grey94", color = NA),
    strip.text = element_text(face = "bold"),
    plot.title = element_text(face = "bold")
  )

p5 <- ggplot(
  direct_values,
  aes(true_fraction, estimated_fraction, color = cell_type)
) +
  geom_abline(slope = 1, intercept = 0, color = "grey55", linetype = 2) +
  geom_point(alpha = 0.55, size = 1.3) +
  facet_wrap(~cell_type, labeller = as_labeller(cell_type_labels, default = label_value)) +
  scale_color_manual(values = CELL_TYPE_PALETTE, guide = "none") +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(
    x = "True external cell fraction",
    y = "Estimated cell fraction",
    title = "Direct encoded-cell aggregation sensitivity analysis"
  ) +
  theme_classic(base_size = 10) +
  theme(plot.title = element_text(face = "bold"))

for (specification in list(
  list("external_bulkstyle_true_vs_estimated", p1, 8, 5.5),
  list("external_bulkstyle_per_celltype_pearson_rmse", p2, 7, 7),
  list("external_bulkstyle_bias", p3, 7, 4.5),
  list("external_proportion_method_comparison", p4, 7, 6),
  list("external_direct_sensitivity_true_vs_estimated", p5, 8, 5.5)
)) {
  ggsave(
    file.path(output_dir, paste0(specification[[1]], ".pdf")),
    specification[[2]],
    width = specification[[3]],
    height = specification[[4]]
  )
  ggsave(
    file.path(output_dir, paste0(specification[[1]], ".png")),
    specification[[2]],
    width = specification[[3]],
    height = specification[[4]],
    dpi = 320,
    bg = "white"
  )
}

message_time("External proportion-validation figures complete: %s", output_dir)
