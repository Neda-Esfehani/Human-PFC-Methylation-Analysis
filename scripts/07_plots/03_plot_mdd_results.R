#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(optparse)
})

`%||%` <- function(a, b) if (!is.null(a)) a else b

opt_list <- list(
  make_option(c("-i", "--input-dir"), type = "character"),
  make_option(c("-o", "--out-dir"), type = "character")
)
opt <- parse_args(OptionParser(option_list = opt_list))
if (is.null(opt$`input-dir`)) stop("--input-dir is required")
out_dir <- opt$`out-dir` %||% file.path(opt$`input-dir`, "figures")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

res <- fread(file.path(opt$`input-dir`, "mdd_control_feature_results.tsv"))
summary <- fread(file.path(opt$`input-dir`, "mdd_control_summary.tsv"))

p1 <- ggplot(res, aes(x = logFC, y = -log10(p_value), color = fdr_celltype < 0.10)) +
  geom_point(alpha = 0.45, size = 0.8) +
  facet_wrap(~ cell_type, scales = "free_y") +
  scale_color_manual(values = c("grey55", "#B3261E"), guide = "none") +
  geom_hline(yintercept = -log10(0.05), linetype = 2, color = "grey40") +
  labs(x = "Adjusted case-control coefficient", y = "-log10(P)", title = "MDD/control reconstructed feature tests") +
  theme_bw(base_size = 10)
ggsave(file.path(out_dir, "mdd_feature_volcano.png"), p1, width = 10, height = 6, dpi = 300)
ggsave(file.path(out_dir, "mdd_feature_volcano.pdf"), p1, width = 10, height = 6)

p2 <- ggplot(summary, aes(x = cell_type, y = fdr_hits, fill = cell_type)) +
  geom_col(width = 0.75, show.legend = FALSE) +
  labs(x = NULL, y = "Cell-type FDR hits", title = "MDD/control FDR-qualified features") +
  theme_bw(base_size = 10)
ggsave(file.path(out_dir, "mdd_fdr_hit_counts.png"), p2, width = 6, height = 4, dpi = 300)
ggsave(file.path(out_dir, "mdd_fdr_hit_counts.pdf"), p2, width = 6, height = 4)

cat("Wrote MDD plots to", out_dir, "\n")
