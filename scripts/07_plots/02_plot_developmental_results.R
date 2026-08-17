#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(optparse)
})

opt_list <- list(
  make_option(c("-i", "--input-dir"), type = "character"),
  make_option(c("-o", "--out-dir"), type = "character")
)
opt <- parse_args(OptionParser(option_list = opt_list))
if (is.null(opt$`input-dir`)) stop("--input-dir is required")
`%||%` <- function(a, b) if (!is.null(a)) a else b
out_dir <- opt$`out-dir` %||% file.path(opt$`input-dir`, "figures")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

res <- fread(file.path(opt$`input-dir`, "developmental_feature_results.tsv"))
summary <- fread(file.path(opt$`input-dir`, "developmental_summary.tsv"))

p1 <- ggplot(res, aes(x = logFC, y = -log10(p_value))) +
  geom_point(alpha = 0.35, size = 0.8) +
  facet_wrap(~ cell_type, scales = "free_y") +
  geom_hline(yintercept = -log10(0.05), linetype = 2, color = "grey40") +
  labs(x = "Age coefficient", y = "-log10(P)", title = "Developmental age effects") +
  theme_bw(base_size = 10)
ggsave(file.path(out_dir, "developmental_age_volcano.png"), p1, width = 10, height = 6, dpi = 300)
ggsave(file.path(out_dir, "developmental_age_volcano.pdf"), p1, width = 10, height = 6)

p2 <- ggplot(summary, aes(x = cell_type, y = nominal_p005, fill = cell_type)) +
  geom_col(width = 0.75, show.legend = FALSE) +
  labs(x = NULL, y = "Features with nominal P < 0.05", title = "Nominal developmental signal by cell type") +
  theme_bw(base_size = 10)
ggsave(file.path(out_dir, "developmental_nominal_counts.png"), p2, width = 6, height = 4, dpi = 300)
ggsave(file.path(out_dir, "developmental_nominal_counts.pdf"), p2, width = 6, height = 4)

cat("Wrote developmental plots to", out_dir, "\n")
