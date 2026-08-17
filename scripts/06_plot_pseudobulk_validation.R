#!/usr/bin/env Rscript

script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))))
source(file.path(script_dir, "lib", "gtm_utils.R"))
suppressPackageStartupMessages(library(ggplot2))

config_path <- parse_config_argument("Plot held-out pseudobulk reconstruction validation")
config <- read_pipeline_config(config_path)
input_dir <- result_path(config, "03_validation", "pseudobulk")
output_dir <- ensure_dir(result_path(config, "figures", "03_validation"))
profiles <- fread(file.path(input_dir, "profile_metrics_by_mixture.tsv"))
theta <- fread(file.path(input_dir, "proportion_values_by_mixture.tsv"))
feature_recovery <- fread(file.path(input_dir, "feature_recovery_summary.tsv"))
profiles[, cell_type := factor(cell_type, levels = CELL_TYPE_DISPLAY_ORDER)]
theta[, cell_type := factor(cell_type, levels = CELL_TYPE_DISPLAY_ORDER)]
feature_recovery[, cell_type := factor(cell_type, levels = CELL_TYPE_DISPLAY_ORDER)]

p1 <- ggplot(profiles, aes(cell_type, pearson, fill = cell_type)) +
  geom_violin(trim = FALSE, alpha = 0.7, color = NA) +
  geom_boxplot(width = 0.16, outlier.shape = NA, fill = "white") +
  scale_fill_manual(values = CELL_TYPE_PALETTE, guide = "none") +
  coord_cartesian(ylim = c(-1, 1)) +
  labs(x = NULL, y = "Pearson correlation across features") +
  theme_classic(base_size = 10)

p2 <- ggplot(theta, aes(true_fraction, inferred_fraction, color = cell_type)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, color = "grey55") +
  geom_point(alpha = 0.55, size = 1.2) +
  facet_wrap(~cell_type) +
  scale_color_manual(values = CELL_TYPE_PALETTE, guide = "none") +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(x = "True cell fraction", y = "Reconstructed activity fraction") +
  theme_classic(base_size = 10)

p3 <- ggplot(feature_recovery[is.finite(recovery_pearson)], aes(recovery_pearson)) +
  geom_histogram(binwidth = 0.05, boundary = 0, fill = "grey45", color = "white") +
  geom_vline(xintercept = c(0.4, 0.7), linetype = 2, color = "grey45") +
  facet_wrap(~cell_type, ncol = 1, scales = "free_y") +
  coord_cartesian(xlim = c(-1, 1)) +
  labs(x = "Fisher-combined feature recovery correlation", y = "Features") +
  theme_classic(base_size = 9)

for (specification in list(
  list("profile_recovery", p1, 7, 4.5),
  list("proportion_recovery", p2, 8, 5.5),
  list("feature_recovery", p3, 7, 9)
)) {
  ggsave(
    file.path(output_dir, paste0(specification[[1]], ".pdf")),
    specification[[2]], width = specification[[3]], height = specification[[4]]
  )
  ggsave(
    file.path(output_dir, paste0(specification[[1]], ".png")),
    specification[[2]], width = specification[[3]], height = specification[[4]], dpi = 320
  )
}
