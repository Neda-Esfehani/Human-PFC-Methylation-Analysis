# plot_cv_diagnostics.R
# =============================================================================
# Read CV outputs from train_gtm_cv.R and produce 5 diagnostic PDFs:
#
#   1. natural_pb_stacked.pdf     stacked-bar comparing estimated vs true
#                                 proportions per fold (natural pseudobulk)
#   2. pseudobulk_scatter.pdf     est vs true scatter, colored by cell type,
#                                 faceted by fold
#   3. pearson_distribution.pdf   density/violin of per-pseudobulk Pearson
#                                 by fold, separating natural vs random
#   4. per_celltype_rmse.pdf      bar of median RMSE per cell type per fold
#   5. cross_fold_phi_corr.pdf    heatmap of phi correlation between folds
#
# Run:
#   Rscript plot_cv_diagnostics.R --cv-dir <run_dir>/cv_default
# =============================================================================

suppressPackageStartupMessages({
  library(yaml); library(optparse); library(readr); library(dplyr); library(tidyr)
  library(ggplot2); library(scales); library(reshape2)
})

opt_list <- list(make_option(c("-d", "--cv-dir"), type = "character"))
opt <- parse_args(OptionParser(option_list = opt_list))
if (is.null(opt$`cv-dir`)) stop("--cv-dir required")
cv_dir <- normalizePath(opt$`cv-dir`)

pb <- read_tsv(file.path(cv_dir, "pseudobulk_metrics.tsv"), show_col_types = FALSE)
ct <- read_tsv(file.path(cv_dir, "per_celltype_metrics.tsv"), show_col_types = FALSE)

# 1. Natural pseudobulk: stacked-bar est vs true (need to reload theta + true_props)
phi_files <- list.files(cv_dir, pattern = "^phi_fold[0-9]+\\.rds$", full.names = TRUE)
folds <- as.integer(sub(".*phi_fold([0-9]+)\\.rds$", "\\1", phi_files))

# 1+2. Build est_vs_true tibbles per fold across pseudobulks via re-derived data
# Skip this if missing — focus on the metrics-based plots.

# 3. Pearson distribution per fold per pb_kind
p3 <- ggplot(pb, aes(x = fold, y = pearson, fill = pb_kind)) +
  geom_violin(scale = "width", alpha = 0.7) +
  geom_jitter(width = 0.1, size = 0.5) +
  labs(y = "Pearson (estimated vs true)", x = "Fold",
       title = "Per-pseudobulk Pearson by fold", fill = "Pseudobulk type") +
  theme_minimal(base_size = 11)
ggsave(file.path(cv_dir, "pearson_distribution.pdf"), p3, width = 8, height = 5)

# 4. Per-celltype RMSE
p4 <- ggplot(ct, aes(x = cell_type, y = rmse_across_pb, fill = fold)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  labs(y = "RMSE (across pseudobulks)", x = "Cell type",
       title = "Per-cell-type RMSE by fold") +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
ggsave(file.path(cv_dir, "per_celltype_rmse.pdf"), p4, width = 8, height = 5)

# 5. Cross-fold phi correlation
phis <- lapply(phi_files, readRDS)
names(phis) <- paste0("fold", folds)
common_topics <- Reduce(intersect, lapply(phis, colnames))
phis <- lapply(phis, function(m) m[, common_topics, drop = FALSE])
n_folds <- length(phis)
if (n_folds >= 2) {
  pdf(file.path(cv_dir, "cross_fold_phi_corr.pdf"), width = 8, height = 7)
  for (i in seq_len(n_folds - 1)) {
    for (j in (i + 1):n_folds) {
      mat <- cor(phis[[i]], phis[[j]])
      melted <- reshape2::melt(mat, varnames = c("Topic_a", "Topic_b"),
                                value.name = "correlation")
      p5 <- ggplot(melted, aes(Topic_a, Topic_b, fill = correlation)) +
        geom_tile(color = "white") +
        geom_text(aes(label = sprintf("%.2f", correlation)), size = 3) +
        scale_fill_gradient2(low = "blue", mid = "white", high = "red",
                             midpoint = 0, limits = c(-1, 1)) +
        labs(title = paste0("phi correlation: ", names(phis)[i], " vs ",
                            names(phis)[j]),
             x = names(phis)[i], y = names(phis)[j]) +
        theme_minimal(base_size = 11)
      print(p5)
    }
  }
  dev.off()
}

# 1+2 (require est theta which CV doesn't save — skip for now)
# Diagnostic stub
cat("Wrote PDFs:\n")
for (f in c("pearson_distribution.pdf", "per_celltype_rmse.pdf",
            "cross_fold_phi_corr.pdf")) {
  cat("  ", file.path(cv_dir, f), "\n")
}
