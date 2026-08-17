#!/usr/bin/env Rscript

script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))))
source(file.path(script_dir, "lib", "gtm_utils.R"))
suppressPackageStartupMessages({
  library(ggplot2)
  library(scales)
})

config_path <- parse_config_argument("Plot external hormone overlap and trajectory outputs")
config <- read_pipeline_config(config_path)
input_dir <- result_path(config, "06_hormone")
output_dir <- ensure_dir(result_path(config, "figures", "06_hormone"))
feature_map <- fread(file.path(input_dir, "feature_hormone_map.tsv"))
trajectories <- fread(file.path(input_dir, "hormone_trajectory_by_sample.tsv"))
age_results <- fread(file.path(input_dir, "hormone_age_association.tsv"))
integrated <- fread(file.path(input_dir, "integrated_mdd_hormone_support.tsv"))

overlap_counts <- feature_map[, .(
  n_features = uniqueN(feature),
  n_cpgs = sum(n_cpgs)
), by = .(source_sex, hormone)]
p1 <- ggplot(overlap_counts, aes(hormone, source_sex, fill = n_features)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = n_features), size = 3) +
  scale_fill_viridis_c(option = "C") +
  labs(x = NULL, y = "External source sex", fill = "Features") +
  theme_classic(base_size = 10) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1))

top_groups <- age_results[order(p_value), head(.SD, 2), by = .(source_sex, hormone)]
top_keys <- paste(
  top_groups$source_sex, top_groups$hormone, top_groups$cell_type, sep = "|"
)
plot_trajectory <- trajectories[
  paste(source_sex, hormone, cell_type, sep = "|") %in% top_keys &
    sex == source_sex
]
plot_trajectory[, cell_type := factor(cell_type, levels = CELL_TYPE_DISPLAY_ORDER)]
p2 <- ggplot(
  plot_trajectory,
  aes(age, mean_methylation_oriented_z, color = cell_type)
) +
  geom_point(alpha = 0.65, size = 1.5) +
  geom_smooth(method = "lm", se = TRUE, linewidth = 0.7) +
  facet_grid(source_sex ~ hormone, scales = "free_y") +
  scale_color_manual(values = CELL_TYPE_PALETTE, drop = FALSE) +
  labs(x = "Age (years)", y = "Methylation-oriented reconstructed z-score") +
  theme_classic(base_size = 9) +
  theme(legend.position = "top")

plots <- list(
  list("external_hormone_feature_overlap", p1, 8, 3.5),
  list("hormone_linked_reconstructed_trajectories", p2, 12, 7)
)
if (nrow(integrated)) {
  support_long <- melt(
    integrated,
    id.vars = c("hit_id", "hormone"),
    measure.vars = c("n_external_cpgs", "n_matching_receptor_peaks"),
    variable.name = "support_type",
    value.name = "count"
  )
  p3 <- ggplot(support_long, aes(hormone, hit_id, fill = count)) +
    geom_tile(color = "white", linewidth = 0.25) +
    facet_wrap(~support_type, scales = "free") +
    scale_fill_viridis_c(option = "B") +
    labs(x = NULL, y = "MDD region", fill = "Count") +
    theme_classic(base_size = 8) +
    theme(axis.text.x = element_text(angle = 35, hjust = 1))
  plots[[length(plots) + 1L]] <- list(
    "mdd_hormone_support", p3, 12,
    max(4, 0.35 * uniqueN(integrated$hit_id) + 2)
  )
}

for (specification in plots) {
  ggsave(
    file.path(output_dir, paste0(specification[[1]], ".pdf")),
    specification[[2]], width = specification[[3]], height = specification[[4]]
  )
  ggsave(
    file.path(output_dir, paste0(specification[[1]], ".png")),
    specification[[2]], width = specification[[3]], height = specification[[4]], dpi = 320
  )
}
