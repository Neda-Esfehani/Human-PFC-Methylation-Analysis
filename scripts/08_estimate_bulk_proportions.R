#!/usr/bin/env Rscript

script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))))
source(file.path(script_dir, "lib", "gtm_utils.R"))
suppressPackageStartupMessages({
  library(SpaTM)
  library(SingleCellExperiment)
  library(S4Vectors)
  library(jsonlite)
})

config_path <- parse_config_argument("Estimate cell-type proportions in real bulk samples")
config <- read_pipeline_config(config_path)
model_dir <- result_path(config, "02_training", "final_model")
bulk_dir <- result_path(config, "04_bulk", "encoded")
output_dir <- ensure_dir(result_path(config, "04_bulk", "proportions"))

phi_matrix <- as.matrix(readRDS(file.path(model_dir, "phi.rds")))
bulk_counts <- as(load_scipy_csc_npz(file.path(bulk_dir, "bulk_counts.npz")), "dgCMatrix")
samples <- fread(file.path(bulk_dir, "samples.tsv"))
features <- fread(file.path(bulk_dir, "features.tsv"))
expected_samples <- as.integer(config$bulk$expected_samples_after_exclusion)

stopifnot(
  nrow(phi_matrix) == nrow(bulk_counts),
  nrow(features) == nrow(bulk_counts),
  nrow(samples) == ncol(bulk_counts),
  nrow(samples) == expected_samples
)
if (!identical(rownames(phi_matrix), as.character(features$feature_id))) {
  stop("Final phi and encoded bulk feature order differ")
}
if (any(grepl("_t[0-9]+$", colnames(phi_matrix)))) {
  stop("Real-bulk proportion estimation currently requires one topic per cell class")
}

dimnames(bulk_counts) <- list(features$feature_id, as.character(samples$sample_id))
excluded_chromosomes <- as.character(unlist(config$bulk$exclude_chromosomes))
keep <- !features$chrom %in% excluded_chromosomes
features <- features[keep]
bulk_counts <- bulk_counts[keep, , drop = FALSE]
phi_matrix <- phi_matrix[keep, , drop = FALSE]
phi_matrix[!is.finite(phi_matrix) | phi_matrix < 0] <- 0
phi_matrix <- phi_matrix + 1e-8
phi_matrix <- sweep(phi_matrix, 2, pmax(colSums(phi_matrix), 1e-15), "/")
topic_names <- colnames(phi_matrix)

infergex_topic_fraction <- function(raw_result, counts_vector) {
  gamma <- as.matrix(raw_result$cell_gamma)
  assignment <- as.matrix(raw_result$cell_mtx)
  if (nrow(gamma) != nrow(assignment)) {
    stop("inferGEx gamma and assignment rows differ")
  }
  feature_index <- as.integer(assignment[, 3])
  if (min(feature_index, na.rm = TRUE) == 0L) feature_index <- feature_index + 1L
  if (any(feature_index < 1L | feature_index > length(counts_vector))) {
    stop("inferGEx returned out-of-range feature indices")
  }
  assigned_signal <- as.numeric(counts_vector[feature_index])
  assigned_signal[!is.finite(assigned_signal)] <- 0
  topic_signal <- colSums(gamma * assigned_signal)
  setNames(topic_signal / pmax(sum(topic_signal), 1e-15), topic_names)
}

alpha_candidates <- as.numeric(unlist(config$validation$infergex_alpha_candidates))
n_samples <- ncol(bulk_counts)
sce <- SingleCellExperiment(
  assays = list(counts = bulk_counts),
  colData = DataFrame(sample_id = colnames(bulk_counts)),
  rowData = DataFrame(feature_id = rownames(bulk_counts))
)
experiment <- SingleCellTopicExperiment(
  sce, guided = FALSE, K = ncol(phi_matrix), verbal = FALSE
)

raw_results <- NULL
alpha_used <- NA_real_
for (candidate_index in seq_along(alpha_candidates)) {
  alpha <- alpha_candidates[candidate_index]
  set.seed(as.integer(config$project$seed) + 200000L + candidate_index)
  candidate <- infer_gex(
    experiment,
    phi_matrix,
    alpha,
    as.integer(config$validation$inference_threads),
    as.integer(config$bulk$infergex_iterations)
  )
  finite_gamma <- vapply(
    candidate,
    function(sample_result) all(is.finite(as.matrix(sample_result$cell_gamma))),
    logical(1)
  )
  if (length(candidate) == n_samples && all(finite_gamma)) {
    raw_results <- candidate
    alpha_used <- alpha
    break
  }
  message_time(
    "Joint inferGEx alpha %g returned invalid assignments for %d/%d samples",
    alpha, sum(!finite_gamma), n_samples
  )
}
if (is.null(raw_results)) {
  stop("Joint inferGEx failed for every configured alpha")
}
names(raw_results) <- colnames(bulk_counts)
alpha_used_by_sample <- rep(alpha_used, n_samples)

proportions <- t(vapply(seq_len(n_samples), function(sample_index) {
  infergex_topic_fraction(
    raw_results[[sample_index]], bulk_counts[, sample_index]
  )
}, numeric(length(topic_names))))
dimnames(proportions) <- list(colnames(bulk_counts), topic_names)
message_time(
  "Jointly estimated %d samples with alpha %g and %d iterations",
  n_samples, alpha_used, as.integer(config$bulk$infergex_iterations)
)

if (any(!is.finite(proportions)) || any(abs(rowSums(proportions) - 1) > 1e-8)) {
  stop("Estimated cell-type proportions are invalid or do not sum to one")
}

wide <- data.table(sample_id = rownames(proportions), proportions)
long <- melt(
  wide,
  id.vars = "sample_id",
  variable.name = "cell_type",
  value.name = "proportion"
)
alpha_table <- data.table(
  sample_id = rownames(proportions),
  infergex_alpha = alpha_used_by_sample
)
activation <- data.table(
  sample_id = colnames(bulk_counts),
  active_features = Matrix::colSums(bulk_counts),
  active_fraction = Matrix::colSums(bulk_counts) / nrow(bulk_counts)
)

fwrite(wide, file.path(output_dir, "cell_type_proportions.tsv"), sep = "\t")
fwrite(long, file.path(output_dir, "cell_type_proportions_long.tsv"), sep = "\t")
fwrite(alpha_table, file.path(output_dir, "infergex_alpha_by_sample.tsv"), sep = "\t")
fwrite(activation, file.path(output_dir, "feature_activation_by_sample.tsv"), sep = "\t")
saveRDS(proportions, file.path(output_dir, "cell_type_proportions.rds"))
saveRDS(raw_results, file.path(output_dir, "infergex_raw_results.rds"))
write_json(
  list(
    config = normalizePath(config_path),
    n_samples = n_samples,
    sample_ids = rownames(proportions),
    n_features = nrow(bulk_counts),
    excluded_chromosomes = excluded_chromosomes,
    topic_names = topic_names,
    inference_mode = "joint_across_all_retained_bulk_samples",
    inference_iterations = as.integer(config$bulk$infergex_iterations),
    infergex_alpha_counts = as.list(table(alpha_used_by_sample)),
    mean_cell_type_proportions = as.list(colMeans(proportions))
  ),
  file.path(output_dir, "summary.json"),
  pretty = TRUE,
  auto_unbox = TRUE
)
capture.output(sessionInfo(), file = file.path(output_dir, "session_info.txt"))
message_time("Bulk proportion estimation complete: %s", output_dir)
