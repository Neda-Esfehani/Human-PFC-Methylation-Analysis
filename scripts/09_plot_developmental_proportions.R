#!/usr/bin/env Rscript

script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))))
source(file.path(script_dir, "lib", "gtm_utils.R"))
suppressPackageStartupMessages({
  library(ggplot2)
  library(scales)
})

config_path <- parse_config_argument("Plot developmental cell-type proportion results")
config <- read_pipeline_config(config_path)
input_dir <- result_path(config, "05_developmental_proportions")
output_dir <- ensure_dir(result_path(config, "figures", "05_developmental_proportions"))

sample_data <- fread(file.path(input_dir, "analysis_sample_data.tsv"))
models <- fread(file.path(input_dir, "cell_type_clr_models.tsv"))
qc <- fread(file.path(input_dir, "technical_qc_correlations.tsv"))

cell_types <- CELL_TYPE_DISPLAY_ORDER
sample_data[, sex := factor(sex, levels = c("F", "M"))]
long <- melt(
  sample_data,
  id.vars = c("sample_id", "age", "sex", "repository"),
  measure.vars = cell_types,
  variable.name = "cell_type",
  value.name = "proportion"
)
long[, cell_type := factor(cell_type, levels = cell_types)]

trajectory_plot <- ggplot(
  long,
  aes(age, proportion, color = cell_type, fill = cell_type)
) +
  geom_point(aes(shape = sex), size = 2, alpha = 0.8) +
  geom_smooth(
    aes(linetype = sex), method = "lm", formula = y ~ x,
    se = TRUE, linewidth = 0.8, alpha = 0.12
  ) +
  facet_wrap(~cell_type, ncol = 3, scales = "free_y") +
  scale_color_manual(values = CELL_TYPE_PALETTE, guide = "none", drop = FALSE) +
  scale_fill_manual(values = CELL_TYPE_PALETTE, guide = "none", drop = FALSE) +
  scale_shape_manual(values = c(F = 16, M = 17)) +
  scale_linetype_manual(values = c(F = "solid", M = "dashed")) +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  labs(
    x = "Age (years)",
    y = "Estimated cell-type proportion",
    shape = "Sex",
    linetype = "Sex",
    title = "Developmental cell-type composition"
  ) +
  theme_classic(base_size = 10) +
  theme(
    strip.background = element_rect(fill = "grey94", color = NA),
    strip.text = element_text(face = "bold"),
    legend.position = "top",
    plot.title = element_text(face = "bold")
  )

effects <- models[
  term == "age_centered" &
    analysis_set %in% c("primary_age_sex", "repository_adjusted")
]
effects[, model := factor(
  analysis_set,
  levels = c("primary_age_sex", "repository_adjusted"),
  labels = c("Age + sex", "Age + sex + repository")
)]
effects[, cell_type := factor(cell_type, levels = cell_types)]
effects[, `:=`(
  confidence_low = estimate - qt(0.975, degrees_freedom) * robust_se,
  confidence_high = estimate + qt(0.975, degrees_freedom) * robust_se
)]

effect_plot <- ggplot(
  effects,
  aes(cell_type, estimate, color = cell_type, shape = model)
) +
  geom_hline(yintercept = 0, color = "grey55", linewidth = 0.4) +
  geom_errorbar(
    aes(ymin = confidence_low, ymax = confidence_high),
    width = 0, position = position_dodge(width = 0.42), linewidth = 0.7
  ) +
  geom_point(position = position_dodge(width = 0.42), size = 2.6) +
  scale_color_manual(values = CELL_TYPE_PALETTE, guide = "none", drop = FALSE) +
  scale_shape_manual(values = c(16, 17)) +
  labs(
    x = NULL,
    y = "Annual change in CLR abundance",
    shape = "Model",
    title = "Age-associated changes in relative cell-type composition"
  ) +
  theme_classic(base_size = 10) +
  theme(legend.position = "top", plot.title = element_text(face = "bold"))

qc[, cell_type := factor(cell_type, levels = cell_types)]
qc[, metric := factor(
  metric,
  levels = c(
    "total_coverage_counts", "n_valid_bins", "active_features",
    "active_fraction", "PMI", "RIN"
  ),
  labels = c(
    "Total coverage", "Observed bins", "Active features",
    "Active fraction", "PMI", "RIN"
  )
)]
qc_plot <- ggplot(qc, aes(metric, cell_type, fill = spearman_rho)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(
    aes(label = ifelse(is.finite(spearman_rho), sprintf("%.2f\nn=%d", spearman_rho, n), "NA")),
    size = 3
  ) +
  scale_fill_gradient2(
    low = "#2166AC", mid = "white", high = "#B2182B",
    midpoint = 0, limits = c(-1, 1), na.value = "grey90"
  ) +
  labs(
    x = NULL,
    y = NULL,
    fill = "Spearman rho",
    title = "Technical associations with estimated proportions"
  ) +
  theme_classic(base_size = 10) +
  theme(
    axis.text.x = element_text(angle = 35, hjust = 1),
    axis.ticks = element_blank(),
    plot.title = element_text(face = "bold")
  )

clr_columns <- paste0("clr_", cell_types)
pca <- prcomp(as.matrix(sample_data[, ..clr_columns]), center = TRUE, scale. = FALSE)
pca_data <- data.table(
  sample_id = sample_data$sample_id,
  age = sample_data$age,
  sex = sample_data$sex,
  repository = sample_data$repository,
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2]
)
explained <- 100 * pca$sdev^2 / sum(pca$sdev^2)
pca_plot <- ggplot(pca_data, aes(PC1, PC2, color = age, shape = sex)) +
  geom_point(size = 3, alpha = 0.85) +
  scale_color_viridis_c(option = "C") +
  scale_shape_manual(values = c(F = 16, M = 17)) +
  labs(
    x = sprintf("CLR-PC1 (%.1f%%)", explained[1]),
    y = sprintf("CLR-PC2 (%.1f%%)", explained[2]),
    color = "Age",
    shape = "Sex",
    title = "Relative composition ordination"
  ) +
  theme_classic(base_size = 10) +
  theme(legend.position = "top", plot.title = element_text(face = "bold"))

plots <- list(
  list("developmental_proportion_trajectories", trajectory_plot, 10, 7),
  list("developmental_clr_age_effects", effect_plot, 8, 4.8),
  list("developmental_technical_qc", qc_plot, 8, 4.8),
  list("developmental_composition_pca", pca_plot, 6.5, 5)
)
for (specification in plots) {
  ggsave(
    file.path(output_dir, paste0(specification[[1]], ".pdf")),
    specification[[2]], width = specification[[3]], height = specification[[4]]
  )
  ggsave(
    file.path(output_dir, paste0(specification[[1]], ".png")),
    specification[[2]], width = specification[[3]], height = specification[[4]],
    dpi = 320, bg = "white"
  )
}
message_time("Developmental proportion figures written to %s", output_dir)
