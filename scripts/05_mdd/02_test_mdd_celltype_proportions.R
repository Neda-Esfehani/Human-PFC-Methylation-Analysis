#!/usr/bin/env Rscript

# Test diagnosis association with inferred cell-type proportions.
#
# This is complementary to feature-level MDD testing. It asks whether the
# inferred cell-type composition differs by diagnosis after age/sex adjustment.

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
out_dir <- opt$`out-dir` %||% file.path(reconstruction_dir, "mdd_control_analysis", "theta")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

normalize_sample_id <- function(x) {
  x <- as.character(x)
  x <- sub("^X(?=[0-9])", "", x, perl = TRUE)
  gsub(".", "-", x, fixed = TRUE)
}

theta <- fread(file.path(reconstruction_dir, "celltype_proportions_reconstructed.tsv"))
metadata <- fread(metadata_path)
id_cols <- intersect(c("sample_id", "sample_id_clean", "sample", "SampleID"), names(metadata))
lookup <- rbindlist(lapply(id_cols, function(id_col) {
  data.table(key = normalize_sample_id(metadata[[id_col]]), row_id = seq_len(nrow(metadata)))
}))
lookup <- unique(lookup[!is.na(key) & nzchar(key)])
idx <- lookup[match(normalize_sample_id(theta$sample_id), key), row_id]
if (anyNA(idx)) stop("Could not match metadata for theta samples")
metadata <- metadata[idx]
metadata[, sample_id := theta$sample_id]
metadata[, age := as.numeric(age)]
metadata[, sex := factor(as.character(sex))]

diagnosis_column <- cfg$analysis$diagnosis_column %||% "cause_of_death"
case_value <- cfg$analysis$diagnosis_case_value %||% "Suicide"
case_label <- cfg$analysis$diagnosis_case_label %||% "Putative_MDD"
control_label <- cfg$analysis$diagnosis_control_label %||% "Control"
metadata[, diagnosis := fifelse(as.character(get(diagnosis_column)) == case_value, case_label, control_label)]
metadata[, diagnosis := factor(diagnosis, levels = c(control_label, case_label))]

cell_cols <- setdiff(names(theta), "sample_id")
y <- t(as.matrix(theta[, ..cell_cols]))
colnames(y) <- theta$sample_id
design <- model.matrix(~ diagnosis + age + sex, data = metadata)
coef_name <- paste0("diagnosis", case_label)
fit <- eBayes(lmFit(y, design), trend = TRUE)
tab <- as.data.table(topTable(fit, coef = coef_name, number = Inf, sort.by = "none"),
                     keep.rownames = "cell_type")
tab[, `:=`(p_value = P.Value, fdr = adj.P.Val)]
fwrite(tab, file.path(out_dir, "theta_mdd_results.tsv"), sep = "\t")
fwrite(metadata, file.path(out_dir, "theta_sample_metadata.tsv"), sep = "\t")
cat("Wrote theta MDD analysis to", out_dir, "\n")
