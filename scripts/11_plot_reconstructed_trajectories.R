#!/usr/bin/env Rscript

script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))))
source(file.path(script_dir, "lib", "gtm_utils.R"))
suppressPackageStartupMessages({
  library(ComplexHeatmap)
  library(circlize)
  library(ggplot2)
  library(grid)
  library(scales)
})

config_path <- parse_config_argument("Plot reconstructed developmental methylation trajectories")
config <- read_pipeline_config(config_path)
settings <- config$reconstruction
input_dir <- result_path(config, "06_reconstructed_trajectories")
output_dir <- ensure_dir(result_path(config, "figures", "06_reconstructed_trajectories"))

models <- fread(file.path(input_dir, "reconstructed_feature_models.tsv"))
values <- fread(file.path(input_dir, "top_reconstructed_feature_values.tsv"))
heatmap_features <- fread(file.path(input_dir, "heatmap_reconstructed_features.tsv"))
heatmap_values <- fread(file.path(input_dir, "heatmap_reconstructed_feature_values.tsv"))
feature_overlap <- fread(file.path(input_dir, "heatmap_reconstructed_feature_overlap.tsv"))
feature_membership <- fread(file.path(input_dir, "heatmap_reconstructed_feature_membership.tsv"))
primary_space <- as.character(settings$primary_feature_space)
cell_types <- CELL_TYPE_DISPLAY_ORDER

age_results <- models[
  analysis_set == "primary_age_sex" & term == "age_centered" &
    feature_space == primary_space
]
age_results[, cell_type := factor(cell_type, levels = cell_types)]
age_results[, channel := factor(channel, levels = c("meth", "hypo"))]
age_results[, significance := factor(
  fifelse(fdr_cell_type < 0.10, "FDR < 0.10",
    fifelse(p_value < 0.05, "p < 0.05", "NS")),
  levels = c("NS", "p < 0.05", "FDR < 0.10")
)]

stage_results <- models[
  analysis_set == "developmental_stage" & term == "late_vs_child" &
    feature_space == primary_space
]
stage_results[, cell_type := factor(cell_type, levels = cell_types)]
stage_results[, channel := factor(channel, levels = c("meth", "hypo"))]
stage_results[, significance := factor(
  fifelse(fdr_cell_type < 0.10, "FDR < 0.10",
    fifelse(p_value < 0.05, "p < 0.05", "NS")),
  levels = c("NS", "p < 0.05", "FDR < 0.10")
)]

volcano_plot <- ggplot(
  age_results,
  aes(estimate, -log10(pmax(p_value, .Machine$double.xmin)))
) +
  geom_hline(yintercept = -log10(0.05), color = "grey55", linetype = "dashed", linewidth = 0.35) +
  geom_point(
    aes(color = cell_type, alpha = significance, shape = channel),
    size = 1.4
  ) +
  facet_wrap(~cell_type, nrow = 1, scales = "free_x") +
  scale_color_manual(values = CELL_TYPE_PALETTE, guide = "none", drop = FALSE) +
  scale_alpha_manual(values = c("NS" = 0.28, "p < 0.05" = 0.75, "FDR < 0.10" = 1)) +
  scale_shape_manual(values = c("meth" = 15, "hypo" = 18), drop = FALSE) +
  labs(
    x = "Annual change in inferGEx reconstructed feature score",
    y = expression(-log[10](italic(P))),
    alpha = NULL,
    shape = "Feature channel",
    title = "Cell-type-associated developmental methylation candidates"
  ) +
  theme_classic(base_size = 10) +
  theme(
    strip.background = element_rect(fill = "grey94", color = NA),
    strip.text = element_text(face = "bold"),
    legend.position = "top",
    plot.title = element_text(face = "bold")
  )

stage_volcano_plot <- ggplot(
  stage_results,
  aes(methylation_direction_estimate, -log10(pmax(p_value, .Machine$double.xmin)))
) +
  geom_hline(yintercept = -log10(0.05), color = "grey55", linetype = "dashed", linewidth = 0.35) +
  geom_vline(xintercept = 0, color = "grey70", linewidth = 0.3) +
  geom_point(
    aes(color = cell_type, alpha = significance, shape = channel),
    size = 1.4
  ) +
  facet_wrap(~cell_type, nrow = 1, scales = "free_x") +
  scale_color_manual(values = CELL_TYPE_PALETTE, guide = "none", drop = FALSE) +
  scale_alpha_manual(values = c("NS" = 0.28, "p < 0.05" = 0.75, "FDR < 0.10" = 1)) +
  scale_shape_manual(values = c("meth" = 15, "hypo" = 18), drop = FALSE) +
  labs(
    x = "Late-stage minus childhood reconstructed methylation direction score",
    y = expression(-log[10](italic(P))),
    alpha = NULL,
    shape = "Feature channel",
    title = "Cell-type-associated childhood-to-late-stage methylation candidates"
  ) +
  theme_classic(base_size = 10) +
  theme(
    strip.background = element_rect(fill = "grey94", color = NA),
    strip.text = element_text(face = "bold"),
    legend.position = "top",
    plot.title = element_text(face = "bold")
  )

trajectory_n <- as.integer(settings$trajectory_features_per_cell_type)
trajectory_data <- values[rank_within_cell_type <= trajectory_n]
sex_legend_labels <- c(
  F = "Female",
  M = "Male"
)
trajectory_data[, `:=`(
  cell_type = factor(cell_type, levels = cell_types),
  sex = factor(sex, levels = c("F", "M")),
  panel_label = sprintf(
    "%s | %s\nP=%.2g",
    cell_type, feature_id, p_value
  )
)]
panel_order <- unique(trajectory_data[order(cell_type, rank_within_cell_type), panel_label])
trajectory_data[, panel_label := factor(panel_label, levels = panel_order)]

trajectory_plot <- ggplot(
  trajectory_data,
  aes(age, reconstructed_channel_score, color = cell_type, fill = cell_type)
) +
  geom_point(aes(shape = sex), size = 1.8, alpha = 0.82) +
  geom_smooth(
    aes(linetype = sex), method = "lm", formula = y ~ x,
    se = TRUE, linewidth = 0.7, alpha = 0.12
  ) +
  facet_wrap(~panel_label, ncol = 5, scales = "free_y") +
  scale_color_manual(values = CELL_TYPE_PALETTE, guide = "none", drop = FALSE) +
  scale_fill_manual(values = CELL_TYPE_PALETTE, guide = "none", drop = FALSE) +
  scale_shape_manual(
    values = c(F = 16, M = 17),
    breaks = c("F", "M"),
    labels = sex_legend_labels
  ) +
  scale_linetype_manual(
    values = c(F = "solid", M = "dashed"),
    breaks = c("F", "M"),
    labels = sex_legend_labels
  ) +
  labs(
    x = "Age (years)",
    y = "inferGEx reconstructed feature score (a.u.)",
    shape = "Sex",
    linetype = "Sex",
    title = "Top reconstructed developmental trajectories"
  ) +
  theme_classic(base_size = 9) +
  theme(
    strip.background = element_rect(fill = "grey94", color = NA),
    strip.text = element_text(size = 7.2),
    legend.position = "top",
    legend.key.width = unit(18, "mm"),
    legend.text = element_text(size = 9),
    plot.title = element_text(face = "bold")
  )

stage_levels <- c(
  "childhood", "mid_adolescence", "late_adolescence_young_adult"
)
stage_colors <- c(
  "childhood" = "#4DAF4A",
  "mid_adolescence" = "#FF8C00",
  "late_adolescence_young_adult" = "#984EA3"
)
stage_labels <- c(
  "childhood" = "Childhood",
  "mid_adolescence" = "Mid-adolescence",
  "late_adolescence_young_adult" = "Late adolescence / young adulthood"
)
trajectory_data[, developmental_stage := factor(
  developmental_stage, levels = stage_levels
)]

boxplot_plot <- ggplot(
  trajectory_data,
  aes(developmental_stage, reconstructed_channel_score, fill = developmental_stage)
) +
  geom_boxplot(width = 0.62, outlier.shape = NA, color = "grey25", linewidth = 0.35) +
  geom_point(
    aes(shape = sex),
    position = position_jitterdodge(jitter.width = 0.13, dodge.width = 0.62),
    size = 1.65, alpha = 0.82, color = "grey20"
  ) +
  facet_wrap(~panel_label, ncol = 5, scales = "free_y") +
  scale_fill_manual(values = stage_colors, guide = "none", drop = FALSE) +
  scale_shape_manual(
    values = c(F = 16, M = 17),
    breaks = c("F", "M"),
    labels = sex_legend_labels
  ) +
  scale_x_discrete(labels = stage_labels) +
  labs(
    x = NULL,
    y = "inferGEx reconstructed feature score (a.u.)",
    shape = "Sex",
    title = "Top reconstructed developmental candidates by stage"
  ) +
  theme_classic(base_size = 8.5) +
  theme(
    axis.text.x = element_text(angle = 42, hjust = 1, size = 6.5),
    strip.background = element_rect(fill = "grey94", color = NA),
    strip.text = element_text(size = 7.2),
    legend.position = "top",
    plot.title = element_text(face = "bold")
  )

feature_overlap[, `:=`(
  cell_type_x = factor(cell_type_x, levels = cell_types),
  cell_type_y = factor(cell_type_y, levels = rev(cell_types)),
  display_count = fifelse(
    as.character(cell_type_x) == as.character(cell_type_y), NA_integer_, n_shared_features
  )
)]
overlap_subtitle <- sprintf(
  "%d unique exact features across %d displayed cell-type heatmap rows",
  nrow(feature_membership),
  sum(feature_overlap$n_features_x[
    as.character(feature_overlap$cell_type_x) == as.character(feature_overlap$cell_type_y)
  ])
)
overlap_plot <- ggplot(feature_overlap, aes(cell_type_x, cell_type_y, fill = display_count)) +
  geom_tile(color = "white", linewidth = 0.8) +
  geom_text(aes(label = display_count), size = 3.3, na.rm = TRUE) +
  scale_fill_gradient(
    low = "#F2F2F2", high = "#285A86", na.value = "#E9E9E9",
    breaks = pretty_breaks(n = 4)
  ) +
  coord_equal() +
  labs(
    x = NULL, y = NULL, fill = "Shared\nfeatures",
    title = "Overlap among displayed reconstructed heatmap features",
    subtitle = overlap_subtitle
  ) +
  theme_minimal(base_size = 10) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(face = "bold")
  )

plots <- list(
  list("reconstructed_age_volcano", volcano_plot, 12, 4.5),
  list("reconstructed_stage_volcano", stage_volcano_plot, 12, 4.5),
  list("reconstructed_top_age_trajectories", trajectory_plot, 14, 7.5),
  list("reconstructed_top_age_stage_boxplots", boxplot_plot, 14, 7.5),
  list("reconstructed_top_feature_overlap", overlap_plot, 7, 6)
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

sex_colors <- c("F" = "#F4A3B4", "M" = "#56B4E9")
direction_levels <- c("methylation_gain", "methylation_loss")
direction_labels <- c(
  "methylation_gain" = "Methylation gain",
  "methylation_loss" = "Methylation loss"
)
direction_colors <- c(
  "methylation_gain" = "#D7191C",
  "methylation_loss" = "#2C7BB6"
)
score_colors <- colorRamp2(c(-3, 0, 3), c("#2166AC", "white", "#B2182B"))
age_range <- range(heatmap_values$age, na.rm = TRUE)
age_colors <- colorRamp2(
  c(age_range[1], median(heatmap_values$age, na.rm = TRUE), age_range[2]),
  c("#FFFFCC", "#FD8D3C", "#BD0026")
)

draw_cell_type_heatmap <- function(cell_type) {
  selected_cell_type <- cell_type
  selected <- heatmap_features[cell_type == selected_cell_type]
  plot_data <- heatmap_values[cell_type == selected_cell_type]
  if (!nrow(selected) || !nrow(plot_data)) return(invisible(NULL))

  selected[, direction_order := match(methylation_direction, direction_levels)]
  setorder(selected, direction_order, p_value, feature_id)
  feature_order <- selected$feature_id

  sample_data <- unique(plot_data[, .(
    sample_id, age, developmental_stage, sex
  )])
  setorder(sample_data, age, sample_id)
  sample_order <- sample_data$sample_id
  stage_split <- factor(sample_data$developmental_stage, levels = stage_levels)

  matrix_table <- dcast(
    plot_data,
    feature_id ~ sample_id,
    value.var = "reconstructed_channel_score"
  )
  score_matrix <- as.matrix(
    matrix_table[, setdiff(names(matrix_table), "feature_id"), with = FALSE]
  )
  rownames(score_matrix) <- matrix_table$feature_id
  score_matrix <- score_matrix[feature_order, sample_order, drop = FALSE]
  row_sd <- apply(score_matrix, 1, sd)
  row_sd[!is.finite(row_sd) | row_sd == 0] <- 1
  z_matrix <- sweep(score_matrix, 1, rowMeans(score_matrix), "-")
  z_matrix <- sweep(z_matrix, 1, row_sd, "/")
  z_matrix[!is.finite(z_matrix)] <- 0

  direction <- factor(
    selected$methylation_direction,
    levels = direction_levels,
    labels = unname(direction_labels[direction_levels])
  )
  direction_annotation <- factor(
    selected$methylation_direction,
    levels = direction_levels,
    labels = c("Gain", "Loss")
  )
  names(direction_annotation) <- feature_order
  channel_annotation <- factor(
    selected$channel,
    levels = c("meth", "hypo"),
    labels = c("Meth", "Hypo")
  )
  names(channel_annotation) <- feature_order
  significance <- -log10(pmax(selected$p_value, .Machine$double.xmin))

  sample_annotation <- HeatmapAnnotation(
    Age = sample_data$age,
    Stage = factor(sample_data$developmental_stage, levels = stage_levels),
    Sex = factor(sample_data$sex, levels = c("F", "M")),
    col = list(Age = age_colors, Stage = stage_colors, Sex = sex_colors),
    annotation_name_side = "right",
    simple_anno_size = unit(4, "mm"),
    gap = unit(1, "mm")
  )
  feature_annotation <- rowAnnotation(
    Direction = direction_annotation,
    Channel = channel_annotation,
    `-log10(P)` = anno_barplot(
      significance,
      gp = gpar(fill = "#4DAF4A", col = "grey20"),
      border = FALSE,
      axis_param = list(side = "bottom", labels_rot = 0),
      width = unit(20, "mm")
    ),
    col = list(
      Direction = c("Gain" = "#D7191C", "Loss" = "#2C7BB6"),
      Channel = c("Meth" = "#4D4D4D", "Hypo" = "#E69F00")
    ),
    annotation_name_side = "bottom",
    simple_anno_size = unit(4, "mm"),
    gap = unit(2, "mm")
  )

  heatmap <- Heatmap(
    z_matrix,
    name = "Z-score",
    col = score_colors,
    top_annotation = sample_annotation,
    right_annotation = feature_annotation,
    row_split = direction,
    cluster_row_slices = FALSE,
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    column_split = stage_split,
    cluster_column_slices = FALSE,
    column_gap = unit(1.5, "mm"),
    column_title = NULL,
    show_column_dend = FALSE,
    show_row_names = TRUE,
    row_names_gp = gpar(fontsize = 5),
    column_names_rot = 55,
    column_names_gp = gpar(fontsize = 7),
    row_gap = unit(2, "mm"),
    border = TRUE,
    heatmap_legend_param = list(at = c(-3, -2, -1, 0, 1, 2, 3))
  )

  output_stem <- file.path(
    output_dir, paste0("reconstructed_feature_heatmap_", cell_type)
  )
  figure_title <- sprintf(
    "%s - Top developmentally dynamic direction-specific features", cell_type
  )
  pdf(paste0(output_stem, ".pdf"), width = 14, height = 9, useDingbats = FALSE)
  draw(
    heatmap,
    heatmap_legend_side = "right",
    annotation_legend_side = "right",
    column_title = figure_title,
    column_title_gp = gpar(fontsize = 13, fontface = "bold")
  )
  dev.off()
  png(paste0(output_stem, ".png"), width = 4480, height = 2880, res = 320, bg = "white")
  draw(
    heatmap,
    heatmap_legend_side = "right",
    annotation_legend_side = "right",
    column_title = figure_title,
    column_title_gp = gpar(fontsize = 13, fontface = "bold")
  )
  dev.off()
}

invisible(lapply(cell_types, draw_cell_type_heatmap))
obsolete_heatmaps <- file.path(
  output_dir,
  c("reconstructed_top_feature_heatmap.pdf", "reconstructed_top_feature_heatmap.png")
)
unlink(obsolete_heatmaps[file.exists(obsolete_heatmaps)])
message_time("Reconstructed trajectory figures written to %s", output_dir)
