# train_gtm_full.R
# =============================================================================
# Trains GTM on ALL cells (no CV split) and saves the production phi.
# Run AFTER train_gtm_cv.R confirms CV metrics are healthy.
#
# Run:
#   Rscript train_gtm_full.R --config config.yaml \
#       --extraction-dir <run_dir> [--out-tag full_model]
# =============================================================================

suppressPackageStartupMessages({
  library(SpaTM)
  library(SingleCellExperiment)
  library(Matrix)
  library(yaml)
  library(optparse)
  library(jsonlite)
  library(readr)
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
  make_option(c("-e", "--extraction-dir"), type = "character"),
  make_option(c("--out-tag"), type = "character", default = "full_model")
)
opt <- parse_args(OptionParser(option_list = opt_list))
if (is.null(opt$config) || is.null(opt$`extraction-dir`)) {
  stop("Both --config and --extraction-dir are required")
}

cfg <- yaml::read_yaml(opt$config)
ext_dir <- normalizePath(opt$`extraction-dir`)
out_dir <- file.path(ext_dir, opt$`out-tag`)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
cat("[", format(Sys.time()), "] Training full-data model in:", out_dir, "\n")

counts <- as(load_scipy_csc_npz(file.path(ext_dir, "counts.npz")), "CsparseMatrix")
cells <- read_tsv(file.path(ext_dir, "cells.tsv"), show_col_types = FALSE)
feats <- read_tsv(file.path(ext_dir, "features.tsv"), show_col_types = FALSE)
stopifnot(nrow(feats) == nrow(counts), nrow(cells) == ncol(counts))
dimnames(counts) <- list(feats$feature_id, cells$cell_id)

ct_levels <- sort(unique(as.character(cells$cell_type)))
cells$cell_type <- factor(as.character(cells$cell_type), levels = ct_levels)
cat(sprintf("Loaded counts: %d features × %d cells, %d nonzero\n",
            nrow(counts), ncol(counts), Matrix::nnzero(counts)))
cat("Cells per type:\n"); print(table(cells$cell_type))

sce <- SingleCellExperiment(
  assays  = list(counts = counts),
  colData = DataFrame(cell_type = cells$cell_type),
  rowData = DataFrame(feature_id = feats$feature_id))

scte <- SingleCellTopicExperiment(
  sce, guided = TRUE, labels = "cell_type",
  balanced = isTRUE(cfg$training$balanced), verbal = TRUE)

L <- as.integer(cfg$training$topics_per_celltype %||% 1)
if (L > 1) {
  cat("Expanding alpha for", L, "sub-topics per cell type...\n")
  a_orig <- alphaPrior(scte); K0 <- ncol(a_orig)
  a_exp <- a_orig[, rep(seq_len(K0), each = L)]
  rownames(a_exp) <- rownames(a_orig)
  colnames(a_exp) <- paste0(rep(colnames(a_orig), each = L),
                            "_t", rep(seq_len(L), times = K0))
  a_exp[a_exp == 0] <- 0.01
  alphaPrior(scte) <- a_exp
  K_total <- ncol(a_exp)
  betaPrior(scte) <- matrix(0.001, nrow = nrow(scte), ncol = K_total)
  ndk(scte) <- matrix(0, nrow = ncol(scte), ncol = K_total)
  nwk(scte) <- matrix(0, nrow = nrow(scte), ncol = K_total)
  theta(scte) <- matrix(0, nrow = ncol(scte), ncol = K_total)
  phi(scte) <- matrix(0, nrow = nrow(scte), ncol = K_total)
}
K_total <- ncol(alphaPrior(scte))
cat("K_total =", K_total, "\n")

t0 <- Sys.time()
scte <- GTM(
  scte, K = K_total, D = ncol(scte),
  num_threads = as.integer(cfg$training$num_threads %||% 8),
  maxiter = as.integer(cfg$training$maxiter %||% 100), verbal = TRUE,
  zero_gamma = isTRUE(cfg$training$zero_gamma),
  rand_gamma = isTRUE(cfg$training$rand_gamma),
  thresh = as.numeric(cfg$training$thresh %||% 1e-8),
  burnin = as.integer(cfg$training$burnin %||% 1))
scte <- buildPhi(scte); scte <- buildTheta(scte)
elapsed <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
cat(sprintf("Training time: %.1fs\n", elapsed))

phi_full <- phi(scte)
rownames(phi_full) <- feats$feature_id
saveRDS(phi_full,    file.path(out_dir, "phi_full.rds"))
saveRDS(theta(scte), file.path(out_dir, "theta_train.rds"))
saveRDS(ndk(scte),   file.path(out_dir, "ndk_full.rds"))

eff_bins <- apply(phi_full, 2, function(p) 1 / sum(p^2))
cat("Effective bins per topic:\n"); print(round(eff_bins))
cat("Per-topic column sums (should be ~1):\n"); print(round(colSums(phi_full), 4))

summary_obj <- list(
  config_file = opt$config, extraction_dir = ext_dir,
  n_cells = ncol(scte), n_features = nrow(scte), K_total = K_total,
  topic_names = colnames(phi_full), train_seconds = elapsed,
  effective_bins_per_topic = as.list(eff_bins))
write(jsonlite::toJSON(summary_obj, pretty = TRUE, auto_unbox = TRUE),
      file = file.path(out_dir, "full_training_summary.json"))

cat("\n[", format(Sys.time()), "] Done.\n")
