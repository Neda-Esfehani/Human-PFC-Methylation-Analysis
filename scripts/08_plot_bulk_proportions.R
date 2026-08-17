#!/usr/bin/env Rscript

script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))))
source(file.path(script_dir, "lib", "gtm_utils.R"))
suppressPackageStartupMessages({
  library(ggplot2)
  library(scales)
})

config_path <- parse_config_argument("Plot estimated real-bulk cell-type proportions")
config <- read_pipeline_config(config_path)
input_dir <- result_path(config, "04_bulk", "proportions")
output_dir <- ensure_dir(result_path(config, "figures", "04_bulk"))

proportions <- fread(file.path(input_dir, "cell_type_proportions_long.tsv"))
metadata <- fread(config$bulk$sample_metadata_csv)
sample_id_column <- config$bulk$sample_id_column
setnames(metadata, sample_id_column, "sample_id")
metadata[, sample_id := as.character(sample_id)]
metadata[, age_numeric := suppressWarnings(as.numeric(age))]
plot_data <- merge(
  proportions,
  metadata[, .(sample_id, age = age_numeric, sex)],
  by = "sample_id",
  all.x = TRUE
)
if (nrow(plot_data) != nrow(proportions)) stop("Bulk metadata merge changed row count")

sample_order <- unique(plot_data[order(age, sex, sample_id), sample_id])
plot_data[, sample_id := factor(sample_id, levels = sample_order)]
plot_data[, cell_type := factor(cell_type, levels = CELL_TYPE_DISPLAY_ORDER)]

composition_plot <- ggplot(
  plot_data,
  aes(x = sample_id, y = proportion, fill = cell_type)
) +
  geom_col(width = 0.86, color = "white", linewidth = 0.18) +
  scale_fill_manual(values = CELL_TYPE_PALETTE, drop = FALSE) +
  scale_y_continuous(labels = percent_format(accuracy = 1), expand = c(0, 0)) +
  labs(x = NULL, y = "Estimated cell-type proportion", fill = "Cell type") +
  theme_classic(base_size = 10) +
  theme(
    axis.text.x = element_text(angle = 60, hjust = 1),
    axis.ticks.x = element_blank(),
    legend.position = "top"
  )

distribution_plot <- ggplot(
  plot_data,
  aes(x = cell_type, y = proportion, fill = cell_type)
) +
  geom_boxplot(width = 0.58, outlier.shape = NA, alpha = 0.75) +
  geom_jitter(width = 0.12, height = 0, size = 1.6, alpha = 0.75) +
  scale_fill_manual(values = CELL_TYPE_PALETTE, guide = "none", drop = FALSE) +
  scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(0, NA)) +
  labs(x = NULL, y = "Estimated cell-type proportion") +
  theme_classic(base_size = 10)

width <- max(9, 0.32 * length(sample_order) + 2)
ggsave(
  file.path(output_dir, "cell_type_proportions_by_sample.pdf"),
  composition_plot, width = width, height = 5
)
ggsave(
  file.path(output_dir, "cell_type_proportions_by_sample.png"),
  composition_plot, width = width, height = 5, dpi = 320
)
ggsave(
  file.path(output_dir, "cell_type_proportion_distributions.pdf"),
  distribution_plot, width = 6.5, height = 4.5
)
ggsave(
  file.path(output_dir, "cell_type_proportion_distributions.png"),
  distribution_plot, width = 6.5, height = 4.5, dpi = 320
)
message_time("Bulk proportion figures written to %s", output_dir)
