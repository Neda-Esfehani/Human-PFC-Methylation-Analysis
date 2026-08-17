#!/usr/bin/env Rscript

# Reconstruct cell-type-associated methylation profiles from bulk methylation.
#
# Inputs:
#   - phi_full.rds from the full single-cell GTM reference model
#   - bulk_counts.npz and bulk_samples.tsv from the bulk binarization step
#
# Outputs under <out-dir>:
#   - inferGEx_raw_result.rds
#   - deconv_full_results.rds
#   - theta_bulk_reconstructed.rds
#   - celltype_proportions_reconstructed.tsv
#   - reconstruction_summary.tsv

suppressPackageStartupMessages({
  library(SpaTM)
  library(SingleCellExperiment)
  library(Matrix)
  library(S4Vectors)
  library(data.table)
  library(optparse)
  library(yaml)
  library(readr)
})

this_file_dir <- (function() {
  args <- commandArgs(trailingOnly = FALSE)
  m <- regmatches(args, regexpr("(?<=--file=).+", args, perl = TRUE))
  if (length(m) > 0) return(dirname(normalizePath(m[1])))
  getwd()
})()
source(normalizePath(file.path(this_file_dir, "..", "lib", "gtm_helpers.R")))

`%||%` <- function(a, b) if (!is.null(a)) a else b

opt_list <- list(
  make_option(c("-c", "--config"), type = "character", default = "config/pipeline.yaml"),
  make_option(c("-m", "--model-dir"), type = "character"),
  make_option(c("-b", "--bulk-dir"), type = "character"),
  make_option(c("-o", "--out-dir"), type = "character"),
  make_option(c("--alpha"), type = "double", default = 0.1),
  make_option(c("--maxiter"), type = "integer", default = 150),
  make_option(c("--threads"), type = "integer", default = NA_integer_),
  make_option(c("--keep-chr-y"), action = "store_true", default = FALSE)
)
opt <- parse_args(OptionParser(option_list = opt_list))
if (is.null(opt$`model-dir`) || is.null(opt$`bulk-dir`)) {
  stop("--model-dir and --bulk-dir are required")
}

cfg <- yaml::read_yaml(opt$config)
model_dir <- normalizePath(opt$`model-dir`)
bulk_dir <- normalizePath(opt$`bulk-dir`)
out_dir <- opt$`out-dir` %||% file.path(bulk_dir, "inferGEx_full_reconstruction")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

threads <- if (is.na(opt$threads)) as.integer(cfg$training$num_threads %||% 4) else opt$threads
theta_floor <- 1e-15

message_ts <- function(msg, ...) {
  if (length(list(...)) > 0) msg <- sprintf(msg, ...)
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), msg))
}

normalize_sample_id <- function(x) {
  x <- as.character(x)
  x <- sub("^X(?=[0-9])", "", x, perl = TRUE)
  gsub(".", "-", x, fixed = TRUE)
}

is_chr_y <- function(feature_ids) {
  chrom <- sub(":.*$", "", as.character(feature_ids))
  chrom <- sub("^chr", "", chrom, ignore.case = TRUE)
  tolower(chrom) == "y"
}

inferGEx_alpha <- function(scte, phi, alpha = 0.1, num_threads = 1L,
                           maxiter = 100L, verbal = TRUE) {
  SpaTM:::infer_gex_cpp(
    counts(scte),
    celltypes = scte$int_cell,
    genes = rowData(scte)$gene_ints,
    alpha = alpha,
    ncol(phi),
    ncol(scte),
    nrow(scte),
    ndk(scte),
    phi,
    num_threads,
    maxiter,
    verbal
  )
}

reconstruct_one_sample <- function(res, feature_names, topic_names,
                                   bulk_count_vec, theta_floor = 1e-15) {
  gamma <- as.matrix(res$cell_gamma)
  gamma[!is.finite(gamma)] <- 0
  mtx <- as.matrix(res$cell_mtx)
  if (nrow(gamma) != nrow(mtx)) stop("nrow(cell_gamma) != nrow(cell_mtx)")

  feat_idx <- as.integer(mtx[, 3])
  if (min(feat_idx, na.rm = TRUE) == 0L) feat_idx <- feat_idx + 1L
  if (any(feat_idx < 1 | feat_idx > length(feature_names), na.rm = TRUE)) {
    stop("Feature indices in cell_mtx[,3] are out of bounds")
  }

  contrib <- matrix(
    0,
    nrow = length(feature_names),
    ncol = length(topic_names),
    dimnames = list(feature_names, topic_names)
  )
  feature_values <- bulk_count_vec[feat_idx]
  feature_values[!is.finite(feature_values)] <- 0

  for (i in seq_len(nrow(mtx))) {
    contrib[feat_idx[i], ] <- contrib[feat_idx[i], ] + gamma[i, ] * feature_values[i]
  }

  celltype_signal <- colSums(contrib, na.rm = TRUE)
  theta <- celltype_signal / pmax(sum(celltype_signal), 1e-12)
  meth_mat <- matrix(
    NA_real_,
    nrow = length(feature_names),
    ncol = length(topic_names),
    dimnames = list(feature_names, topic_names)
  )
  valid <- is.finite(theta) & theta > theta_floor
  if (any(valid)) {
    meth_mat[, valid] <- sweep(contrib[, valid, drop = FALSE], 2, theta[valid], "/")
  }

  list(contribution_mat = contrib, theta = theta, meth_mat = meth_mat)
}

message_ts("Loading reference phi from %s", model_dir)
phi_full <- readRDS(file.path(model_dir, "phi_full.rds"))
phi_full <- as.matrix(phi_full)
storage.mode(phi_full) <- "double"
phi_full[!is.finite(phi_full)] <- 0
phi_full[phi_full < 0] <- 0
phi_full <- phi_full + 1e-8
phi_full <- sweep(phi_full, 2, pmax(colSums(phi_full), 1e-12), "/")

message_ts("Loading bulk matrix from %s", bulk_dir)
bulk_counts <- as(load_scipy_csc_npz(file.path(bulk_dir, "bulk_counts.npz")), "CsparseMatrix")
samples <- read_tsv(file.path(bulk_dir, "bulk_samples.tsv"), show_col_types = FALSE)
stopifnot(nrow(phi_full) == nrow(bulk_counts), ncol(bulk_counts) == nrow(samples))
rownames(bulk_counts) <- rownames(phi_full)
colnames(bulk_counts) <- normalize_sample_id(samples$sample_id)

chr_y <- is_chr_y(rownames(phi_full))
if (!isTRUE(opt$`keep-chr-y`) && any(chr_y)) {
  message_ts("Removing chrY features before reconstruction: %d", sum(chr_y))
  phi_full <- phi_full[!chr_y, , drop = FALSE]
  bulk_counts <- bulk_counts[!chr_y, , drop = FALSE]
}

bulk_sce <- SingleCellExperiment(
  assays = list(counts = bulk_counts),
  colData = DataFrame(sample_id = colnames(bulk_counts)),
  rowData = DataFrame(feature_id = rownames(bulk_counts))
)
bulk_scte <- SingleCellTopicExperiment(bulk_sce, guided = FALSE, K = ncol(phi_full))

message_ts(
  "Running inferGEx: %d features, %d topics, %d samples, alpha=%g, maxiter=%d, threads=%d",
  nrow(phi_full), ncol(phi_full), ncol(bulk_counts), opt$alpha, opt$maxiter, threads
)
raw_result <- inferGEx_alpha(
  bulk_scte,
  phi = phi_full,
  alpha = opt$alpha,
  num_threads = threads,
  maxiter = opt$maxiter,
  verbal = TRUE
)
names(raw_result) <- colnames(bulk_counts)
saveRDS(raw_result, file.path(out_dir, "inferGEx_raw_result.rds"))

bad_gamma <- vapply(raw_result, function(res) {
  any(!is.finite(as.matrix(res$cell_gamma)))
}, logical(1))
if (any(bad_gamma)) {
  stop("inferGEx returned non-finite gamma for: ", paste(names(raw_result)[bad_gamma], collapse = ", "))
}

message_ts("Reconstructing feature-by-cell-type methylation profiles")
deconv <- lapply(seq_len(ncol(bulk_counts)), function(i) {
  reconstruct_one_sample(
    raw_result[[i]],
    feature_names = rownames(bulk_counts),
    topic_names = colnames(phi_full),
    bulk_count_vec = as.numeric(bulk_counts[, i]),
    theta_floor = theta_floor
  )
})
names(deconv) <- colnames(bulk_counts)
saveRDS(deconv, file.path(out_dir, "deconv_full_results.rds"))

theta_bulk <- do.call(rbind, lapply(deconv, `[[`, "theta"))
colnames(theta_bulk) <- colnames(phi_full)
rownames(theta_bulk) <- names(deconv)
saveRDS(theta_bulk, file.path(out_dir, "theta_bulk_reconstructed.rds"))
fwrite(data.table(sample_id = rownames(theta_bulk), theta_bulk),
       file.path(out_dir, "celltype_proportions_reconstructed.tsv"), sep = "\t")

summary <- data.table(
  n_samples = ncol(bulk_counts),
  n_features = nrow(bulk_counts),
  n_topics = ncol(phi_full),
  removed_chr_y = ifelse(isTRUE(opt$`keep-chr-y`), 0L, sum(chr_y)),
  alpha = opt$alpha,
  maxiter = opt$maxiter,
  threads = threads
)
fwrite(summary, file.path(out_dir, "reconstruction_summary.tsv"), sep = "\t")
message_ts("Done. Reconstruction outputs: %s", out_dir)
