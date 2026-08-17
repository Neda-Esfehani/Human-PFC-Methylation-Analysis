# train_gtm_cv.R
# =============================================================================
# 5-fold cross-validation training of GTM-decon on the extracted single-cell
# methylation count matrix.
#
# For each fold:
#   - Train on 4/5 of the cells (stratified by cell_type)
#   - Build held-out pseudobulks (1 natural + N random Dirichlet-mixed)
#   - Apply trained phi via inferTopics, compare estimated proportions to truth
#   - Save phi/theta/ndk for each fold
#
# Outputs (under <extraction-dir>/<cv-tag>/):
#   phi_fold<N>.rds, theta_fold<N>.rds, ndk_fold<N>.rds, true_props_fold<N>.rds
#   pseudobulk_metrics.tsv      (per-fold per-pseudobulk Pearson + RMSE)
#   per_celltype_metrics.tsv    (per-fold per-celltype across pseudobulks)
#   cv_summary.json
#
# Run:
#   Rscript train_gtm_cv.R --config config.yaml \
#       --extraction-dir <run_dir> [--cv-tag cv_default]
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
  make_option(c("--cv-tag"), type = "character", default = "cv_default")
)
opt <- parse_args(OptionParser(option_list = opt_list))
if (is.null(opt$config) || is.null(opt$`extraction-dir`)) {
  stop("Both --config and --extraction-dir are required")
}

cfg <- yaml::read_yaml(opt$config)
ext_dir <- normalizePath(opt$`extraction-dir`)
out_dir <- file.path(ext_dir, opt$`cv-tag`)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
cat("[", format(Sys.time()), "] CV outputs in:", out_dir, "\n")

# Load extraction outputs
counts <- as(load_scipy_csc_npz(file.path(ext_dir, "counts.npz")), "CsparseMatrix")
cells <- read_tsv(file.path(ext_dir, "cells.tsv"), show_col_types = FALSE)
feats <- read_tsv(file.path(ext_dir, "features.tsv"), show_col_types = FALSE)
stopifnot(nrow(feats) == nrow(counts), nrow(cells) == ncol(counts))
dimnames(counts) <- list(feats$feature_id, cells$cell_id)

# CRITICAL: enforce alphabetical level ordering so topic identity is stable
# across folds. Without this, factor levels follow first-appearance order
# and topic columns get scrambled per fold.
ct_levels <- sort(unique(as.character(cells$cell_type)))
cells$cell_type <- factor(as.character(cells$cell_type), levels = ct_levels)
cat("Cells per type:\n"); print(table(cells$cell_type))

# Stratified k-fold split
folds <- stratified_kfold_split(cells, n_folds = as.integer(cfg$cv$n_folds %||% 5),
                                seed = as.integer(cfg$cv$seed %||% 42))
cat("Fold sizes:\n"); print(table(paste0("fold", folds)))

L <- as.integer(cfg$training$topics_per_celltype %||% 1)

all_pb_metrics <- list()
all_ct_metrics <- list()

for (fold in sort(unique(folds))) {
  cat(sprintf("==========  fold%d  ==========\n", fold))
  test_idx  <- which(folds == fold)
  train_idx <- which(folds != fold)
  cat(sprintf("  train=%d  test=%d\n", length(train_idx), length(test_idx)))

  # Train SCE — preserve factor levels via factor(as.character(...), levels=ct_levels)
  ct_train <- factor(as.character(cells$cell_type[train_idx]), levels = ct_levels)
  sce_tr <- SingleCellExperiment(
    assays  = list(counts = counts[, train_idx]),
    colData = DataFrame(cell_type = ct_train),
    rowData = DataFrame(feature_id = feats$feature_id))

  scte <- SingleCellTopicExperiment(
    sce_tr, guided = TRUE, labels = "cell_type",
    balanced = isTRUE(cfg$training$balanced), verbal = FALSE)

  if (L > 1) {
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

  t0 <- Sys.time()
  scte <- GTM(
    scte, K = K_total, D = ncol(scte),
    num_threads = as.integer(cfg$training$num_threads %||% 8),
    maxiter = as.integer(cfg$training$maxiter %||% 100),
    verbal = FALSE,
    zero_gamma = isTRUE(cfg$training$zero_gamma),
    rand_gamma = isTRUE(cfg$training$rand_gamma),
    thresh = as.numeric(cfg$training$thresh %||% 1e-8),
    burnin = as.integer(cfg$training$burnin %||% 1)
  )
  scte <- buildPhi(scte); scte <- buildTheta(scte)
  cat(sprintf("  Train time: %.1fs\n",
              as.numeric(difftime(Sys.time(), t0, units = "secs"))))

  phi_fold <- phi(scte)
  rownames(phi_fold) <- feats$feature_id
  saveRDS(phi_fold,    file.path(out_dir, sprintf("phi_fold%d.rds", fold)))
  saveRDS(theta(scte), file.path(out_dir, sprintf("theta_fold%d.rds", fold)))
  saveRDS(ndk(scte),   file.path(out_dir, sprintf("ndk_fold%d.rds", fold)))

  # Build pseudobulks from held-out cells
  test_cells <- cells[test_idx, ]
  test_counts <- counts[, test_idx]
  natural <- build_natural_pseudobulk(test_counts, test_cells)
  random_pb <- build_random_pseudobulks(
    test_counts, test_cells,
    n_pseudobulks = as.integer(cfg$cv$n_random_pseudobulks_per_fold %||% 20),
    n_cells = as.integer(cfg$cv$random_pseudobulk_n_cells %||% 500),
    alpha = as.numeric(cfg$cv$random_pseudobulk_dirichlet_alpha %||% 1.0),
    seed = as.integer(cfg$cv$seed %||% 42) + fold)

  pb_counts <- cbind(natural$counts, random_pb$counts)
  # True proportions matrix aligned to all cell-types in ct_levels
  n_pb <- ncol(pb_counts)
  true_props <- matrix(0, nrow = n_pb, ncol = length(ct_levels))
  colnames(true_props) <- ct_levels
  rownames(true_props) <- c("natural", paste0("random_", seq_len(ncol(random_pb$counts))))
  for (ct in names(natural$props)) true_props[1, ct] <- natural$props[[ct]]
  for (ct in colnames(random_pb$props)) true_props[-1, ct] <- random_pb$props[, ct]

  saveRDS(true_props, file.path(out_dir, sprintf("true_props_fold%d.rds", fold)))

  # Inference
  rownames(pb_counts) <- feats$feature_id
  sce_pb <- SingleCellExperiment(
    assays = list(counts = pb_counts),
    colData = DataFrame(pb_id = colnames(pb_counts) %||% as.character(1:n_pb)),
    rowData = DataFrame(feature_id = feats$feature_id))
  scte_pb <- SingleCellTopicExperiment(sce_pb, guided = FALSE, K = K_total, verbal = FALSE)
  t1 <- Sys.time()
  scte_pb <- inferTopics(
    scte_pb, phi = phi_fold,
    num_threads = as.integer(cfg$training$num_threads %||% 8),
    maxiter = as.integer(cfg$cv$infer_maxiter %||% 100),
    burnin = as.integer(cfg$cv$infer_burnin %||% 1),
    verbal = FALSE)
  scte_pb <- buildTheta(scte_pb)
  cat(sprintf("  Inference time: %.1fs\n",
              as.numeric(difftime(Sys.time(), t1, units = "secs"))))

  est_theta <- theta(scte_pb)
  colnames(est_theta) <- colnames(phi_fold)
  est_props <- aggregate_subtopics(est_theta, colnames(est_theta))
  # Align column order to true_props
  common_ct <- intersect(colnames(est_props), colnames(true_props))
  est_props <- est_props[, common_ct, drop = FALSE]
  true_props_aligned <- true_props[, common_ct, drop = FALSE]

  pbm <- compute_pseudobulk_metrics(est_props, true_props_aligned)
  pbm$fold <- paste0("fold", fold)
  pbm$pb_kind <- c("natural", rep("random", n_pb - 1))
  all_pb_metrics[[length(all_pb_metrics) + 1]] <- pbm
  cat(sprintf("  Median Pearson over pseudobulks: %.3f\n", median(pbm$pearson, na.rm = TRUE)))
  cat(sprintf("  Median RMSE:    %.4f\n", median(pbm$rmse, na.rm = TRUE)))

  ctm <- compute_per_celltype_metrics(est_props, true_props_aligned)
  ctm$fold <- paste0("fold", fold)
  all_ct_metrics[[length(all_ct_metrics) + 1]] <- ctm
}

pb_all <- bind_rows(all_pb_metrics)
ct_all <- bind_rows(all_ct_metrics)
write_tsv(pb_all, file.path(out_dir, "pseudobulk_metrics.tsv"))
write_tsv(ct_all, file.path(out_dir, "per_celltype_metrics.tsv"))

summary_obj <- list(
  config_file = opt$config, extraction_dir = ext_dir, cv_tag = opt$`cv-tag`,
  n_folds = length(unique(folds)),
  median_pearson = median(pb_all$pearson, na.rm = TRUE),
  median_rmse = median(pb_all$rmse, na.rm = TRUE))
write(jsonlite::toJSON(summary_obj, pretty = TRUE, auto_unbox = TRUE),
      file = file.path(out_dir, "cv_summary.json"))

cat("\n[", format(Sys.time()), "] CV done. Median Pearson across all pseudobulks:",
    round(median(pb_all$pearson, na.rm = TRUE), 3), "\n")
