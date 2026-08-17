#!/usr/bin/env Rscript

# Test diagnosis-associated differences in reconstructed cell-type profiles.
#
# MDD definition is configurable. By default, case samples are those with
# cause_of_death == "Suicide"; this should be described as suicide-defined
# putative MDD unless clinical diagnosis is independently available.
#
# Model per reconstructed feature and cell type:
#   reconstructed_signal ~ diagnosis + age + sex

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
out_dir <- opt$`out-dir` %||% file.path(reconstruction_dir, "mdd_control_analysis")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

normalize_sample_id <- function(x) {
  x <- as.character(x)
  x <- sub("^X(?=[0-9])", "", x, perl = TRUE)
  gsub(".", "-", x, fixed = TRUE)
}

match_metadata <- function(sample_names, metadata) {
  id_cols <- intersect(c("sample_id", "sample_id_clean", "sample", "SampleID"), names(metadata))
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

diagnosis_column <- cfg$analysis$diagnosis_column %||% "cause_of_death"
case_value <- cfg$analysis$diagnosis_case_value %||% "Suicide"
case_label <- cfg$analysis$diagnosis_case_label %||% "Putative_MDD"
control_label <- cfg$analysis$diagnosis_control_label %||% "Control"
if (!diagnosis_column %in% names(metadata)) {
  stop("Diagnosis column not found in metadata: ", diagnosis_column)
}
metadata[, diagnosis := fifelse(as.character(get(diagnosis_column)) == case_value, case_label, control_label)]
metadata[, diagnosis := factor(diagnosis, levels = c(control_label, case_label))]
fwrite(metadata, file.path(out_dir, "sample_metadata_with_diagnosis.tsv"), sep = "\t")

min_nonzero <- as.integer(cfg$analysis$min_nonzero_samples %||% 5)
min_sd <- as.numeric(cfg$analysis$min_sd %||% 0.01)
fdr_threshold <- as.numeric(cfg$analysis$fdr_threshold %||% 0.10)

fit_one_celltype <- function(cell_type) {
  y <- sapply(deconv, function(x) as.numeric(x$meth_mat[, cell_type]))
  rownames(y) <- rownames(deconv[[1]]$meth_mat)
  colnames(y) <- sample_names
  y[!is.finite(y)] <- 0
  keep <- rowSums(abs(y) > 1e-12) >= min_nonzero & apply(y, 1, sd, na.rm = TRUE) >= min_sd
  y <- y[keep, , drop = FALSE]

  design <- model.matrix(~ diagnosis + age + sex, data = metadata)
  coef_name <- paste0("diagnosis", case_label)
  if (!coef_name %in% colnames(design)) stop("Diagnosis coefficient not found: ", coef_name)
  fit <- eBayes(lmFit(y, design), trend = TRUE)
  tab <- topTable(fit, coef = coef_name, number = Inf, sort.by = "none")
  dt <- as.data.table(tab, keep.rownames = "feature_id")
  dt[, `:=`(
    cell_type = cell_type,
    coefficient = coef_name,
    p_value = P.Value,
    fdr_celltype = adj.P.Val
  )]
  dt
}

results <- rbindlist(lapply(colnames(deconv[[1]]$meth_mat), fit_one_celltype), fill = TRUE)
results[, fdr_global := p.adjust(p_value, method = "BH")]
setorder(results, p_value)
hits <- results[fdr_celltype < fdr_threshold]

summary <- results[, .(
  n_features = .N,
  nominal_p005 = sum(p_value < 0.05, na.rm = TRUE),
  fdr_hits = sum(fdr_celltype < fdr_threshold, na.rm = TRUE),
  min_p = min(p_value, na.rm = TRUE),
  min_fdr_celltype = min(fdr_celltype, na.rm = TRUE),
  min_fdr_global = min(fdr_global, na.rm = TRUE)
), by = cell_type]

fwrite(results, file.path(out_dir, "mdd_control_feature_results.tsv"), sep = "\t")
fwrite(hits, file.path(out_dir, "mdd_control_fdr_hits.tsv"), sep = "\t")
fwrite(summary, file.path(out_dir, "mdd_control_summary.tsv"), sep = "\t")

cat("Wrote MDD/control feature analysis to", out_dir, "\n")
