#!/usr/bin/env Rscript

script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))))
source(file.path(script_dir, "lib", "gtm_utils.R"))
suppressPackageStartupMessages({
  library(ggplot2)
  library(ggrepel)
})

config_path <- parse_config_argument("Plot MDD-control analysis results")
config <- read_pipeline_config(config_path)
input_dir <- result_path(config, "05_mdd")
output_dir <- ensure_dir(result_path(config, "figures", "05_mdd"))
results <- fread(file.path(input_dir, "mdd_results.tsv"))
comparison <- fread(file.path(input_dir, "primary_vs_sensitivity.tsv"))

primary <- results[
  analysis_set == "primary_all_samples" & feature_space == "exact_channel"
]
primary[, cell_type := factor(cell_type, levels = CELL_TYPE_DISPLAY_ORDER)]
primary[, significance := fifelse(
  fdr_cell_type < 0.10, "FDR < 0.10",
  fifelse(p_value < 0.01, "P < 0.01", fifelse(p_value < 0.05, "P < 0.05", "NS"))
)]
primary[, significance := factor(
  significance, levels = c("NS", "P < 0.05", "P < 0.01", "FDR < 0.10")
)]
labels <- primary[order(p_value), head(.SD, 3), by = cell_type]
volcano <- ggplot(
  primary,
  aes(effect_case_minus_control, -log10(pmax(p_value, .Machine$double.xmin)))
) +
  geom_hline(yintercept = -log10(0.05), linetype = 2, color = "grey55") +
  geom_point(aes(color = significance), size = 1.1, alpha = 0.75) +
  geom_text_repel(
    data = labels, aes(label = genomic_bin), size = 2.2,
    max.overlaps = Inf, min.segment.length = 0
  ) +
  facet_wrap(~cell_type, nrow = 1, scales = "free_x") +
  scale_color_manual(values = c(
    "NS" = "grey78", "P < 0.05" = "#457B9D",
    "P < 0.01" = "#E76F51", "FDR < 0.10" = "black"
  )) +
  labs(x = "MDD - control effect", y = expression(-log[10](P)), color = NULL) +
  theme_classic(base_size = 10) +
  theme(legend.position = "bottom")

stability <- comparison[feature_space == "exact_channel"]
stability[, cell_type := factor(cell_type, levels = CELL_TYPE_DISPLAY_ORDER)]
stability_plot <- ggplot(
  stability,
  aes(primary_effect, sensitivity_effect, color = cell_type)
) +
  geom_hline(yintercept = 0, color = "grey80") +
  geom_vline(xintercept = 0, color = "grey80") +
  geom_abline(slope = 1, intercept = 0, linetype = 2, color = "grey50") +
  geom_point(alpha = 0.55, size = 1) +
  facet_wrap(~cell_type, nrow = 1, scales = "free") +
  scale_color_manual(values = CELL_TYPE_PALETTE, guide = "none") +
  labs(
    x = "Primary adjusted effect",
    y = "Shared-age sensitivity adjusted effect"
  ) +
  theme_classic(base_size = 10) +
  theme(legend.position = "none")

ggsave(file.path(output_dir, "mdd_volcano.pdf"), volcano, width = 14, height = 4.5)
ggsave(file.path(output_dir, "mdd_volcano.png"), volcano, width = 14, height = 4.5, dpi = 320)
ggsave(file.path(output_dir, "mdd_effect_stability.pdf"), stability_plot, width = 14, height = 4.3)
ggsave(
  file.path(output_dir, "mdd_effect_stability.png"),
  stability_plot, width = 14, height = 4.3, dpi = 320
)
