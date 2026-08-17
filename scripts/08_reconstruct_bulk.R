#!/usr/bin/env Rscript

script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))))
source(file.path(script_dir, "lib", "gtm_utils.R"))
suppressPackageStartupMessages({
  library(SpaTM)
  library(SingleCellExperiment)
  library(S4Vectors)
  library(jsonlite)
})

config_path <- parse_config_argument("Reconstruct cell-type-resolved profiles from real bulk")
config <- read_pipeline_config(config_path)
model_dir <- result_path(config, "02_training", "final_model")
bulk_dir <- result_path(config, "04_bulk", "encoded")
output_dir <- ensure_dir(result_path(config, "04_bulk", "reconstruction"))

phi_matrix <- as.matrix(readRDS(file.path(model_dir, "phi.rds")))
bulk_counts <- as(load_scipy_csc_npz(file.path(bulk_dir, "bulk_counts.npz")), "dgCMatrix")
samples <- fread(file.path(bulk_dir, "samples.tsv"))
features <- fread(file.path(bulk_dir, "features.tsv"))
stopifnot(
  nrow(phi_matrix) == nrow(bulk_counts),
  nrow(features) == nrow(bulk_counts),
  nrow(samples) == ncol(bulk_counts)
)
if (!identical(rownames(phi_matrix), as.character(features$feature_id))) {
  stop("Final phi and encoded bulk feature order differ")
}
dimnames(bulk_counts) <- list(features$feature_id, as.character(samples$sample_id))

excluded_chromosomes <- as.character(unlist(config$bulk$exclude_chromosomes))
keep <- !features$chrom %in% excluded_chromosomes
phi_matrix <- phi_matrix[keep, , drop = FALSE]
bulk_counts <- bulk_counts[keep, , drop = FALSE]
features <- features[keep]
phi_matrix[!is.finite(phi_matrix) | phi_matrix < 0] <- 0
phi_matrix <- phi_matrix + 1e-8
phi_matrix <- sweep(phi_matrix, 2, pmax(colSums(phi_matrix), 1e-15), "/")

if (any(grepl("_t[0-9]+$", colnames(phi_matrix)))) {
  stop("Bulk profile reconstruction currently requires one topic per cell type")
}
topic_names <- colnames(phi_matrix)
sce <- SingleCellExperiment(
  assays = list(counts = bulk_counts),
  colData = DataFrame(sample_id = colnames(bulk_counts)),
  rowData = DataFrame(feature_id = rownames(bulk_counts))
)
experiment <- SingleCellTopicExperiment(
  sce, guided = FALSE, K = ncol(phi_matrix), verbal = FALSE
)

alpha_candidates <- as.numeric(unlist(config$validation$infergex_alpha_candidates))
run_inference <- function(alpha) {
  infer_gex(
    experiment, phi_matrix, alpha,
    as.integer(config$validation$inference_threads),
    as.integer(config$validation$inference_iterations)
  )
}
raw_results <- NULL
alpha_used <- NA_real_
for (alpha in alpha_candidates) {
  candidate <- run_inference(alpha)
  failed <- vapply(candidate, function(result) {
    any(!is.finite(as.matrix(result$cell_gamma)))
  }, logical(1))
  if (!any(failed)) {
    raw_results <- candidate
    alpha_used <- alpha
    break
  }
  message_time("inferGEx alpha %g returned non-finite assignments; retrying", alpha)
}
if (is.null(raw_results)) stop("inferGEx failed for every configured alpha")
names(raw_results) <- colnames(bulk_counts)
saveRDS(raw_results, file.path(output_dir, "infergex_raw_results.rds"))

reconstruction <- lapply(seq_len(ncol(bulk_counts)), function(sample_index) {
  reconstruct_infergex_sample(
    raw_results[[sample_index]],
    as.numeric(bulk_counts[, sample_index]),
    rownames(bulk_counts),
    topic_names
  )
})
names(reconstruction) <- colnames(bulk_counts)
saveRDS(reconstruction, file.path(output_dir, "reconstructed_profiles.rds"))

theta_matrix <- do.call(rbind, lapply(reconstruction, `[[`, "theta"))
rownames(theta_matrix) <- names(reconstruction)
colnames(theta_matrix) <- topic_names
saveRDS(theta_matrix, file.path(output_dir, "cell_type_proportions.rds"))
fwrite(
  data.table(sample_id = rownames(theta_matrix), theta_matrix),
  file.path(output_dir, "cell_type_proportions.tsv"),
  sep = "\t"
)
write_json(
  list(
    config = normalizePath(config_path),
    n_samples = ncol(bulk_counts),
    n_features = nrow(bulk_counts),
    excluded_chromosomes = excluded_chromosomes,
    topic_names = topic_names,
    infergex_alpha = alpha_used,
    mean_cell_type_proportions = as.list(colMeans(theta_matrix))
  ),
  file.path(output_dir, "summary.json"),
  pretty = TRUE, auto_unbox = TRUE
)
capture.output(sessionInfo(), file = file.path(output_dir, "session_info.txt"))
message_time("Bulk reconstruction complete: %s", output_dir)

