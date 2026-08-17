#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
})

phi_path <- "/home/nedae/scratch/Thesis/results/02_training/final_model/phi.rds"
output_dir <- "/home/nedae/scratch/Thesis/results/02_training/final_model/figures"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

phi <- as.matrix(readRDS(phi_path))
stopifnot(!is.null(rownames(phi)), !is.null(colnames(phi)))

cell_types <- colnames(phi)
top_n <- 30L

top_features <- unlist(
  lapply(cell_types, function(cell_type) {
    names(sort(phi[, cell_type], decreasing = TRUE))[seq_len(min(top_n, nrow(phi)))]
  }),
  use.names = FALSE
)
feature_group <- rep(cell_types, each = min(top_n, nrow(phi)))

heat_mat <- phi[top_features, cell_types, drop = FALSE]
row_order <- order(
  factor(feature_group, levels = cell_types),
  -heat_mat[cbind(seq_len(nrow(heat_mat)), match(feature_group, cell_types))]
)

heat_mat <- heat_mat[row_order, , drop = FALSE]
feature_group <- feature_group[row_order]
row_split <- factor(
  paste(feature_group, "features"),
  levels = paste(cell_types, "features")
)

heat_mat_display <- sqrt(heat_mat)
legend_breaks <- pretty(range(heat_mat, na.rm = TRUE), n = 5)
legend_breaks <- legend_breaks[legend_breaks >= 0 & legend_breaks <= max(heat_mat, na.rm = TRUE)]

blue_scale <- colorRamp2(
  sqrt(quantile(heat_mat, c(0, 0.35, 0.7, 0.9, 1), na.rm = TRUE)),
  c("#F7FBFF", "#DEEBF7", "#9ECAE1", "#3182BD", "#08519C")
)

draw_heatmap <- function(file, type = c("png", "pdf")) {
  type <- match.arg(type)
  if (type == "png") {
    png(file, width = 7.5, height = 9.0, units = "in", res = 320, bg = "white")
  } else {
    pdf(file, width = 7.5, height = 9.0, useDingbats = FALSE)
  }

  ht <- Heatmap(
    heat_mat_display,
    name = "phi",
    col = blue_scale,
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    show_row_names = FALSE,
    show_column_names = TRUE,
    row_split = row_split,
    row_gap = unit(1.4, "mm"),
    column_names_gp = gpar(fontsize = 11, fontface = "bold"),
    row_title_gp = gpar(fontsize = 10, fontface = "bold"),
    heatmap_legend_param = list(
      title = "Phi",
      at = sqrt(legend_breaks),
      labels = format(legend_breaks, digits = 2, scientific = TRUE),
      legend_height = unit(45, "mm")
    )
  )

  draw(
    ht,
    heatmap_legend_side = "right",
    column_title = "Phi matrix: feature-by-topic distribution",
    column_title_gp = gpar(fontsize = 14, fontface = "bold")
  )
  dev.off()
}

draw_heatmap(file.path(output_dir, "phi_major_celltypes_top30_heatmap.png"), "png")
draw_heatmap(file.path(output_dir, "phi_major_celltypes_top30_heatmap.pdf"), "pdf")
draw_heatmap(file.path(output_dir, "phi_major_celltypes_heatmap.png"), "png")
