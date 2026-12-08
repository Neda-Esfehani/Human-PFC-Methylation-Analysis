#!/usr/bin/env Rscript

script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))))
source(file.path(script_dir, "lib", "gtm_utils.R"))
suppressPackageStartupMessages({
  library(ggplot2)
  library(scales)
})

config_path <- parse_config_argument("Plot GTM cross-validation outputs")
config <- read_pipeline_config(config_path)
input_dir <- result_path(config, "02_training", "cross_validation")
output_dir <- ensure_dir(result_path(config, "figures", "02_training"))
predictions <- fread(file.path(input_dir, "proportion_predictions.tsv"))
metrics <- fread(file.path(input_dir, "mixture_metrics.tsv"))
cell_type_metrics <- fread(file.path(input_dir, "cell_type_metrics.tsv"))
predictions[, cell_type := factor(cell_type, levels = CELL_TYPE_DISPLAY_ORDER)]
p1 <- ggplot(predictions, aes(true_proportion, estimated_proportion, color = cell_type)) +
  geom_abline(slope = 1, intercept = 0, color = "grey55", linetype = 2) +
  geom_point(alpha = 0.55, size = 1.3) +
  facet_wrap(~cell_type) +
  scale_color_manual(values = CELL_TYPE_PALETTE, guide = "none") +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(x = "True cell fraction", y = "Estimated cell fraction") +
  theme_classic(base_size = 10)

p2 <- ggplot(metrics, aes(pearson)) +
  geom_histogram(binwidth = 0.05, boundary = 0, fill = "grey45", color = "white") +
  geom_vline(xintercept = median(metrics$pearson, na.rm = TRUE), linetype = 2) +
  coord_cartesian(xlim = c(-1, 1)) +
  labs(x = "Per-mixture Pearson correlation", y = "Mixtures") +
  theme_classic(base_size = 10)

cell_type_metrics[, cell_type := factor(cell_type, levels = CELL_TYPE_DISPLAY_ORDER)]
cell_type_long <- melt(
  cell_type_metrics,
  id.vars = "cell_type",
  measure.vars = c("pearson", "rmse"),
  variable.name = "metric",
  value.name = "value"
)
cell_type_long[, metric := factor(
  metric,
  levels = c("pearson", "rmse"),
  labels = c("Pearson correlation", "RMSE")
)]

p3 <- ggplot(cell_type_long, aes(cell_type, value, fill = cell_type)) +
  geom_col(width = 0.68) +
  geom_text(
    aes(label = sprintf("%.3f", value)),
    vjust = -0.35, size = 3.2
  ) +
  facet_wrap(~metric, ncol = 1, scales = "free_y") +
  scale_fill_manual(values = CELL_TYPE_PALETTE, guide = "none") +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.15))
  ) +
  labs(
    x = NULL,
    y = NULL,
    title = "Cell-type-specific pseudobulk recovery",
    subtitle = sprintf(
      "%d held-out pseudobulks across %d folds",
      uniqueN(predictions[, .(fold, mixture_id)]),
      uniqueN(predictions$fold)
    )
  ) +
  theme_classic(base_size = 10) +
  theme(
    strip.background = element_rect(fill = "grey94", color = NA),
    strip.text = element_text(face = "bold"),
    plot.title = element_text(face = "bold")
  )

ggsave(file.path(output_dir, "cv_true_vs_estimated.pdf"), p1, width = 8, height = 5.5)
ggsave(file.path(output_dir, "cv_true_vs_estimated.png"), p1, width = 8, height = 5.5, dpi = 320)
ggsave(file.path(output_dir, "cv_mixture_correlations.pdf"), p2, width = 6, height = 4)
ggsave(file.path(output_dir, "cv_mixture_correlations.png"), p2, width = 6, height = 4, dpi = 320)
ggsave(file.path(output_dir, "cv_per_celltype_pearson_rmse.pdf"), p3, width = 7, height = 7)
ggsave(
  file.path(output_dir, "cv_per_celltype_pearson_rmse.png"),
  p3, width = 7, height = 7, dpi = 320, bg = "white"
)
