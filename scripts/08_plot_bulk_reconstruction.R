#!/usr/bin/env Rscript

script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))))
source(file.path(script_dir, "lib", "gtm_utils.R"))
suppressPackageStartupMessages({
  library(ggplot2)
  library(scales)
})

config_path <- parse_config_argument("Plot reconstructed bulk cell-type proportions")
config <- read_pipeline_config(config_path)
input_dir <- result_path(config, "04_bulk", "reconstruction")
output_dir <- ensure_dir(result_path(config, "figures", "04_bulk"))
proportions <- fread(file.path(input_dir, "cell_type_proportions.tsv"))
metadata <- fread(config$bulk$sample_metadata_csv)
sample_id_column <- config$bulk$sample_id_column
setnames(metadata, sample_id_column, "sample_id")
metadata[, sample_id := as.character(sample_id)]
long <- melt(
  proportions,
  id.vars = "sample_id",
  variable.name = "cell_type",
  value.name = "proportion"
)
long <- merge(long, metadata[, .(sample_id, age, sex)], by = "sample_id", all.x = TRUE)
sample_order <- unique(long[order(age, sex), sample_id])
long[, sample_id := factor(sample_id, levels = sample_order)]
long[, cell_type := factor(cell_type, levels = CELL_TYPE_DISPLAY_ORDER)]

plot <- ggplot(long, aes(sample_id, proportion, fill = cell_type)) +
  geom_col(width = 0.86) +
  scale_fill_manual(values = CELL_TYPE_PALETTE) +
  scale_y_continuous(labels = percent_format(accuracy = 1), expand = c(0, 0)) +
  labs(x = NULL, y = "Reconstructed cell-type proportion", fill = "Cell type") +
  theme_classic(base_size = 10) +
  theme(
    axis.text.x = element_text(angle = 60, hjust = 1),
    axis.ticks.x = element_blank(),
    legend.position = "top"
  )
width <- max(8, 0.35 * uniqueN(long$sample_id) + 3)
ggsave(file.path(output_dir, "cell_type_proportions.pdf"), plot, width = width, height = 5)
ggsave(
  file.path(output_dir, "cell_type_proportions.png"),
  plot, width = width, height = 5, dpi = 320
)
