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
n_unique <- 10L

# Step 1: identify each cell type's top-30 features (same pool as the
# full heatmap), then keep only features that appear in exactly one
# cell type's top-30 list ("unique" / non-overlapping markers).
top30_list <- lapply(cell_types, function(cell_type) {
  names(sort(phi[, cell_type], decreasing = TRUE))[seq_len(min(top_n, nrow(phi)))]
})
names(top30_list) <- cell_types

all_top30 <- unlist(top30_list, use.names = FALSE)
feature_counts <- table(all_top30)
unique_features <- names(feature_counts)[feature_counts == 1]

# Step 2: for each cell type, take its top `n_unique` features among
# those that are unique to it (highest phi first). Falls back to
# however many unique features exist if fewer than n_unique.
top_features <- unlist(
  lapply(cell_types, function(cell_type) {
    candidates <- intersect(top30_list[[cell_type]], unique_features)
    candidates[seq_len(min(n_unique, length(candidates)))]
  }),
  use.names = FALSE
)
feature_group <- rep(
  cell_types,
  times = vapply(cell_types, function(cell_type) {
    min(n_unique, length(intersect(top30_list[[cell_type]], unique_features)))
  }, integer(1))
)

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

# Row-wise z-score: standardizes each feature across the 5 cell types so
# color reflects relative specificity (how much a feature stands out for
# its own cell type) rather than each cell type's overall phi magnitude.
heat_mat_display <- t(scale(t(heat_mat)))

legend_breaks <- pretty(range(heat_mat_display, na.rm = TRUE), n = 5)
legend_breaks <- legend_breaks[legend_breaks >= min(heat_mat_display, na.rm = TRUE) &
  legend_breaks <= max(heat_mat_display, na.rm = TRUE)]

blue_scale <- colorRamp2(
  quantile(heat_mat_display, c(0, 0.35, 0.7, 0.9, 1), na.rm = TRUE),
  c("#F7FBFF", "#DEEBF7", "#9ECAE1", "#3182BD", "#08519C")
)

draw_heatmap <- function(file, type = c("png", "pdf")) {
  type <- match.arg(type)
  if (type == "png") {
    png(file, width = 7.5, height = 6.0, units = "in", res = 320, bg = "white")
  } else {
    pdf(file, width = 7.5, height = 6.0, useDingbats = FALSE)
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
      title = "Phi\n(row z-score)",
      at = legend_breaks,
      labels = format(legend_breaks, digits = 2),
      legend_height = unit(45, "mm")
    )
  )

  draw(
    ht,
    heatmap_legend_side = "right",
    column_title = "Phi matrix: cell-type-unique top features (row z-score)",
    column_title_gp = gpar(fontsize = 14, fontface = "bold")
  )
  dev.off()
}

draw_heatmap(file.path(output_dir, "phi_unique_celltypes_top10_zscore_heatmap.png"), "png")
draw_heatmap(file.path(output_dir, "phi_unique_celltypes_top10_zscore_heatmap.pdf"), "pdf")
