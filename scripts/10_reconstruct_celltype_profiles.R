#!/usr/bin/env Rscript

script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))))
source(file.path(script_dir, "lib", "gtm_utils.R"))
suppressPackageStartupMessages(library(jsonlite))

config_path <- parse_config_argument("Reconstruct cell-type-associated encoded feature profiles")
config <- read_pipeline_config(config_path)
settings <- config$reconstruction

model_dir <- result_path(config, "02_training", "final_model")
encoded_dir <- result_path(config, "04_bulk", "encoded")
proportion_dir <- result_path(config, "04_bulk", "proportions")
output_dir <- ensure_dir(result_path(config, "05_reconstruction"))

phi <- as.matrix(readRDS(file.path(model_dir, "phi.rds")))
counts <- as(load_scipy_csc_npz(file.path(encoded_dir, "bulk_counts.npz")), "dgCMatrix")
features <- fread(file.path(encoded_dir, "features.tsv"))
samples <- fread(file.path(encoded_dir, "samples.tsv"))
raw_results <- readRDS(file.path(proportion_dir, "infergex_raw_results.rds"))
reported_proportions <- fread(file.path(proportion_dir, "cell_type_proportions.tsv"))
alpha_table <- fread(file.path(proportion_dir, "infergex_alpha_by_sample.tsv"))

expected_samples <- as.integer(config$bulk$expected_samples_after_exclusion)
stopifnot(
  nrow(features) == nrow(counts),
  nrow(samples) == ncol(counts),
  nrow(samples) == expected_samples,
  length(raw_results) == expected_samples,
  nrow(reported_proportions) == expected_samples
)
if (!identical(rownames(phi), as.character(features$feature_id))) {
  stop("Final phi and encoded bulk feature order differ")
}
dimnames(counts) <- list(features$feature_id, as.character(samples$sample_id))

excluded_chromosomes <- as.character(unlist(config$bulk$exclude_chromosomes))
keep <- !features$chrom %in% excluded_chromosomes
features <- features[keep]
counts <- counts[keep, , drop = FALSE]
phi <- phi[keep, , drop = FALSE]
feature_names <- as.character(features$feature_id)
topic_names <- colnames(phi)

if (!identical(names(raw_results), colnames(counts))) {
  stop("Stored inferGEx result names differ from encoded bulk sample order")
}
if (!identical(as.character(reported_proportions$sample_id), colnames(counts))) {
  stop("Stored proportion table differs from encoded bulk sample order")
}

theta_floor <- as.numeric(settings$theta_floor)
reconstruction <- vector("list", ncol(counts))
names(reconstruction) <- colnames(counts)
qc <- vector("list", ncol(counts))

for (sample_index in seq_len(ncol(counts))) {
  sid <- colnames(counts)[sample_index]
  reconstructed <- reconstruct_infergex_sample(
    raw_results[[sample_index]],
    as.numeric(counts[, sample_index]),
    feature_names,
    topic_names,
    theta_floor
  )
  expected <- as.numeric(counts[, sample_index])
  recovered <- rowSums(reconstructed$contribution)
  reported <- as.numeric(reported_proportions[sample_id == sid, ..topic_names])
  selected_alpha <- alpha_table[sample_id == sid, infergex_alpha]
  if (length(reported) != length(topic_names) || length(selected_alpha) != 1L) {
    stop("Could not align stored stage-8 outputs for sample ", sid)
  }

  reconstruction[[sample_index]] <- list(
    contribution = reconstructed$contribution,
    theta = reconstructed$theta,
    profile = reconstructed$profile
  )
  qc[[sample_index]] <- data.table(
    sample_id = sid,
    infergex_alpha = selected_alpha,
    active_features = sum(expected > 0),
    assigned_features = sum(recovered > 0),
    max_signal_recomposition_error = max(abs(recovered - expected)),
    max_proportion_difference = max(abs(reconstructed$theta - reported)),
    minimum_topic_fraction = min(reconstructed$theta),
    maximum_reconstructed_score = max(reconstructed$profile, na.rm = TRUE)
  )
  message_time("Reconstructed sample %d/%d: %s", sample_index, ncol(counts), sid)
}

qc <- rbindlist(qc)
# inferGEx cell_gamma contains unnormalized feature-topic weights. The original
# reconstruction therefore did not constrain topic contributions to recompose
# the observed encoded feature vector; retain the discrepancy as QC only.
if (any(!is.finite(qc$max_signal_recomposition_error))) {
  stop("Reconstructed contribution diagnostic is non-finite")
}
if (any(!is.finite(qc$max_proportion_difference)) ||
    any(qc$max_proportion_difference > 1e-8)) {
  stop("Reconstructed topic fractions differ from stage-8 proportions")
}

theta <- do.call(rbind, lapply(reconstruction, `[[`, "theta"))
rownames(theta) <- names(reconstruction)
colnames(theta) <- topic_names

saveRDS(reconstruction, file.path(output_dir, "reconstructed_profiles.rds"))
saveRDS(theta, file.path(output_dir, "reconstructed_topic_fractions.rds"))
fwrite(
  data.table(sample_id = rownames(theta), theta),
  file.path(output_dir, "reconstructed_topic_fractions.tsv"),
  sep = "\t"
)
fwrite(features, file.path(output_dir, "features.tsv"), sep = "\t")
fwrite(qc, file.path(output_dir, "reconstruction_qc.tsv"), sep = "\t")
write_json(
  list(
    config = normalizePath(config_path),
    n_samples = nrow(theta),
    n_features = nrow(phi),
    n_cell_types = ncol(phi),
    cell_types = topic_names,
    excluded_chromosomes = excluded_chromosomes,
    reconstruction = "inferGEx unnormalized gamma-weighted encoded feature contribution divided by topic fraction",
    interpretation = "topic-normalized encoded feature score; not a direct CpG beta value",
    recomposition_qc = "diagnostic only; inferGEx gamma rows are unnormalized and contributions are not constrained to sum to the encoded bulk signal",
    maximum_signal_recomposition_error = max(qc$max_signal_recomposition_error),
    maximum_proportion_difference = max(qc$max_proportion_difference)
  ),
  file.path(output_dir, "summary.json"),
  pretty = TRUE,
  auto_unbox = TRUE
)
capture.output(sessionInfo(), file = file.path(output_dir, "session_info.txt"))
message_time("Reconstruction complete: %s", output_dir)
