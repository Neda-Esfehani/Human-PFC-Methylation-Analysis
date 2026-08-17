#!/usr/bin/env Rscript

# Test developmental age and sex effects in reconstructed cell-type profiles.
#
# Model per reconstructed feature and cell type:
#   reconstructed_signal ~ age + sex
#
# Outputs:
#   developmental_feature_results.tsv
#   top_developmental_features.tsv
#   sex_effect_results.tsv
#   sample_metadata_used.tsv

suppressPackageStartupMessages({
  library(data.table)
  library(limma)
  library(optparse)
  library(yaml)
})

`%||%` <- function(a, b) if (!is.null(a)) a else b

opt_list <- list(
  make_option(c("-c", "--config"), type = "character", default = "config/pipeline.yaml"),
  make_option(c("-r", "--reconstruction-dir"), type = "character"),
  make_option(c("-m", "--metadata"), type = "character"),
  make_option(c("-o", "--out-dir"), type = "character")
)
opt <- parse_args(OptionParser(option_list = opt_list))
if (is.null(opt$`reconstruction-dir`)) stop("--reconstruction-dir is required")

cfg <- yaml::read_yaml(opt$config)
reconstruction_dir <- normalizePath(opt$`reconstruction-dir`)
metadata_path <- opt$metadata %||% cfg$paths$sample_metadata_csv
out_dir <- opt$`out-dir` %||% file.path(reconstruction_dir, "developmental_analysis")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

normalize_sample_id <- function(x) {
  x <- as.character(x)
  x <- sub("^X(?=[0-9])", "", x, perl = TRUE)
  gsub(".", "-", x, fixed = TRUE)
}

match_metadata <- function(sample_names, metadata) {
  id_cols <- intersect(c("sample_id", "sample_id_clean", "sample", "SampleID"), names(metadata))
  if (!length(id_cols)) stop("Metadata must contain a sample ID column")
  lookup <- rbindlist(lapply(id_cols, function(id_col) {
    data.table(key = normalize_sample_id(metadata[[id_col]]), row_id = seq_len(nrow(metadata)))
  }))
  lookup <- unique(lookup[!is.na(key) & nzchar(key)])
  idx <- lookup[match(normalize_sample_id(sample_names), key), row_id]
  if (anyNA(idx)) stop("Could not match metadata for: ", paste(sample_names[is.na(idx)], collapse = ", "))
  metadata[idx]
}

deconv <- readRDS(file.path(reconstruction_dir, "deconv_full_results.rds"))
sample_names <- names(deconv)
metadata <- fread(metadata_path)
metadata <- match_metadata(sample_names, metadata)
metadata[, sample_id := sample_names]
metadata[, age := as.numeric(age)]
metadata[, sex := factor(as.character(sex))]
fwrite(metadata, file.path(out_dir, "sample_metadata_used.tsv"), sep = "\t")

min_nonzero <- as.integer(cfg$analysis$min_nonzero_samples %||% 5)
min_sd <- as.numeric(cfg$analysis$min_sd %||% 0.01)
top_n <- as.integer(cfg$analysis$top_developmental_features_per_celltype %||% 100)

fit_one_celltype <- function(cell_type) {
  y <- sapply(deconv, function(x) as.numeric(x$meth_mat[, cell_type]))
  rownames(y) <- rownames(deconv[[1]]$meth_mat)
  colnames(y) <- sample_names
  y[!is.finite(y)] <- 0
  keep <- rowSums(abs(y) > 1e-12) >= min_nonzero & apply(y, 1, sd, na.rm = TRUE) >= min_sd
  y <- y[keep, , drop = FALSE]

  design <- model.matrix(~ age + sex, data = metadata)
  fit <- eBayes(lmFit(y, design), trend = TRUE)

  age_tab <- topTable(fit, coef = "age", number = Inf, sort.by = "none")
  age_dt <- as.data.table(age_tab, keep.rownames = "feature_id")
  age_dt[, `:=`(
    cell_type = cell_type,
    effect = "age",
    p_value = P.Value,
    fdr_celltype = adj.P.Val
  )]

  sex_coef <- grep("^sex", colnames(design), value = TRUE)[1]
  sex_dt <- NULL
  if (!is.na(sex_coef)) {
    sex_tab <- topTable(fit, coef = sex_coef, number = Inf, sort.by = "none")
    sex_dt <- as.data.table(sex_tab, keep.rownames = "feature_id")
    sex_dt[, `:=`(
      cell_type = cell_type,
      effect = sex_coef,
      p_value = P.Value,
      fdr_celltype = adj.P.Val
    )]
  }

  list(age = age_dt, sex = sex_dt)
}

cell_types <- colnames(deconv[[1]]$meth_mat)
fits <- lapply(cell_types, fit_one_celltype)
age_results <- rbindlist(lapply(fits, `[[`, "age"), fill = TRUE)
sex_results <- rbindlist(lapply(fits, `[[`, "sex"), fill = TRUE)
age_results[, fdr_global := p.adjust(p_value, method = "BH")]
sex_results[, fdr_global := p.adjust(p_value, method = "BH")]

setorder(age_results, cell_type, p_value)
top_features <- age_results[, head(.SD, top_n), by = cell_type]

fwrite(age_results, file.path(out_dir, "developmental_feature_results.tsv"), sep = "\t")
fwrite(top_features, file.path(out_dir, "top_developmental_features.tsv"), sep = "\t")
fwrite(sex_results, file.path(out_dir, "sex_effect_results.tsv"), sep = "\t")

summary <- age_results[, .(
  n_features = .N,
  nominal_p005 = sum(p_value < 0.05, na.rm = TRUE),
  fdr010 = sum(fdr_celltype < 0.10, na.rm = TRUE),
  min_p = min(p_value, na.rm = TRUE),
  min_fdr = min(fdr_celltype, na.rm = TRUE)
), by = cell_type]
fwrite(summary, file.path(out_dir, "developmental_summary.tsv"), sep = "\t")
cat("Wrote developmental analysis to", out_dir, "\n")
