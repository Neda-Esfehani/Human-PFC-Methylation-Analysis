# infer_bulk_decon.R
# =============================================================================
# Apply phi_full from train_gtm_full.R to a bulk count matrix.
#
# Outputs (under <bulk-dir>/decon/):
#   bulk_theta.rds          (sample × topic) raw inferred proportions
#   bulk_proportions.tsv    (sample × cell_type) sub-topics aggregated
#   stacked_bars.pdf        cell-type composition per sample (ordered by age)
#   decon_summary.json
#
# Run:
#   Rscript infer_bulk_decon.R --config config.yaml \
#       --full-model-dir <ext>/full_model --bulk-dir <bulk_run_dir>
# =============================================================================

suppressPackageStartupMessages({
  library(SpaTM)
  library(SingleCellExperiment)
  library(Matrix)
  library(yaml)
  library(optparse)
  library(jsonlite)
  library(readr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(scales)
})

this_file_dir <- (function() {
  args <- commandArgs(trailingOnly = FALSE)
  m <- regmatches(args, regexpr("(?<=--file=).+", args, perl = TRUE))
  if (length(m) > 0) return(dirname(normalizePath(m[1])))
  if (!is.null(sys.frames()[[1]]$ofile)) return(dirname(normalizePath(sys.frames()[[1]]$ofile)))
  getwd()
})()
source(normalizePath(file.path(this_file_dir, "..", "lib", "gtm_helpers.R")))

`%||%` <- function(a, b) if (!is.null(a)) a else b

opt_list <- list(
  make_option(c("-c", "--config"), type = "character"),
  make_option(c("-f", "--full-model-dir"), type = "character"),
  make_option(c("-b", "--bulk-dir"), type = "character"))
opt <- parse_args(OptionParser(option_list = opt_list))
for (k in c("config", "full-model-dir", "bulk-dir")) {
  if (is.null(opt[[k]])) stop("--", k, " is required")
}

cfg <- yaml::read_yaml(opt$config)
fm_dir <- normalizePath(opt$`full-model-dir`)
bulk_dir <- normalizePath(opt$`bulk-dir`)
out_dir <- file.path(bulk_dir, "decon")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

phi_full <- readRDS(file.path(fm_dir, "phi_full.rds"))
cat(sprintf("Loaded phi: %d features × %d topics — %s\n",
            nrow(phi_full), ncol(phi_full),
            paste(colnames(phi_full), collapse = ", ")))

bulk_counts <- as(load_scipy_csc_npz(file.path(bulk_dir, "bulk_counts.npz")),
                   "CsparseMatrix")
samples_df <- read_tsv(file.path(bulk_dir, "bulk_samples.tsv"), show_col_types = FALSE)
stopifnot(ncol(bulk_counts) == nrow(samples_df))
stopifnot(nrow(bulk_counts) == nrow(phi_full))
rownames(bulk_counts) <- rownames(phi_full)
colnames(bulk_counts) <- samples_df$sample_id

cat(sprintf("Loaded bulk: %d features × %d samples (nnz %d)\n",
            nrow(bulk_counts), ncol(bulk_counts), Matrix::nnzero(bulk_counts)))

zero_samples <- which(colSums(bulk_counts) == 0)
if (length(zero_samples)) {
  cat("WARNING: samples with zero counts:",
      paste(samples_df$sample_id[zero_samples], collapse = ", "), "\n")
}

K_total <- ncol(phi_full)
sce_bulk <- SingleCellExperiment(
  assays = list(counts = bulk_counts),
  colData = DataFrame(sample_id = colnames(bulk_counts)),
  rowData = DataFrame(feature_id = rownames(bulk_counts)))
scte_bulk <- SingleCellTopicExperiment(sce_bulk, guided = FALSE, K = K_total, verbal = FALSE)

t0 <- Sys.time()
scte_bulk <- inferTopics(
  scte_bulk, phi = phi_full,
  num_threads = as.integer(cfg$training$num_threads %||% 8),
  maxiter = as.integer(cfg$cv$infer_maxiter %||% 100),
  burnin = as.integer(cfg$cv$infer_burnin %||% 1), verbal = TRUE)
scte_bulk <- buildTheta(scte_bulk)
cat(sprintf("Inference time: %.1fs\n",
            as.numeric(difftime(Sys.time(), t0, units = "secs"))))

est_theta <- theta(scte_bulk)
colnames(est_theta) <- colnames(phi_full)
rownames(est_theta) <- colnames(bulk_counts)
saveRDS(est_theta, file.path(out_dir, "bulk_theta.rds"))

agg <- aggregate_subtopics(est_theta, colnames(est_theta))
rs <- rowSums(agg)
agg_norm <- sweep(agg, 1, ifelse(rs > 0, rs, 1), "/")

agg_wide <- as.data.frame(agg_norm)
agg_wide$sample_id <- rownames(agg_wide)
agg_wide <- agg_wide %>% select(sample_id, everything())
write_tsv(agg_wide, file.path(out_dir, "bulk_proportions.tsv"))

prop_df <- agg_wide %>%
  pivot_longer(-sample_id, names_to = "cell_type", values_to = "proportion")

# Order samples by age if metadata is available
sample_meta_path <- cfg$bulk$sample_metadata_csv
if (!is.null(sample_meta_path) && file.exists(sample_meta_path)) {
  meta <- read_csv(sample_meta_path, show_col_types = FALSE)
  sid_col <- cfg$bulk$sample_id_column %||% "sample_id"
  if (sid_col %in% colnames(meta) && "age" %in% colnames(meta)) {
    meta_sub <- meta[, c(sid_col, "age", "sex")]
    colnames(meta_sub)[1] <- "sample_id"
    meta_sub$sample_id <- as.character(meta_sub$sample_id)
    prop_df <- left_join(prop_df, meta_sub, by = "sample_id")
    sample_order <- meta_sub %>%
      filter(sample_id %in% prop_df$sample_id) %>%
      arrange(age, sex) %>% pull(sample_id)
    prop_df$sample_id <- factor(prop_df$sample_id, levels = sample_order)
  }
}

p <- ggplot(prop_df, aes(x = sample_id, y = proportion, fill = cell_type)) +
  geom_col(width = 0.85) +
  scale_y_continuous(labels = percent_format(accuracy = 1), expand = c(0, 0)) +
  labs(x = NULL, y = "Estimated cell-type proportion",
       title = "Bulk methylation deconvolution",
       subtitle = sprintf("%d samples; phi from full-data GTM", ncol(bulk_counts)),
       fill = "Cell type") +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 60, hjust = 1, size = 9),
        panel.grid.major.x = element_blank())

ggsave(file.path(out_dir, "stacked_bars.pdf"), p,
       width = max(8, 0.4 * ncol(bulk_counts) + 4), height = 5)

summary_obj <- list(
  config_file = opt$config, full_model_dir = fm_dir, bulk_dir = bulk_dir,
  n_samples = ncol(bulk_counts), n_features = nrow(bulk_counts),
  topic_names = colnames(phi_full),
  median_proportion_per_celltype = as.list(round(colMeans(agg_norm), 4)))
write(jsonlite::toJSON(summary_obj, pretty = TRUE, auto_unbox = TRUE),
      file = file.path(out_dir, "decon_summary.json"))

cat("\nMean proportions per cell type across samples:\n")
print(round(colMeans(agg_norm), 4))
cat("\n[", format(Sys.time()), "] Done. Outputs:", out_dir, "\n")
