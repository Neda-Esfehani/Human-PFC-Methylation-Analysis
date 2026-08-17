#!/usr/bin/env Rscript

script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))))
source(file.path(script_dir, "lib", "gtm_utils.R"))
suppressPackageStartupMessages({
  library(SpaTM)
  library(jsonlite)
})

config_path <- parse_config_argument("Train the final guided GTM reference")
config <- read_pipeline_config(config_path)
reference_dir <- result_path(config, "01_reference", "selected")
output_dir <- ensure_dir(result_path(config, "02_training", "final_model"))
counts_matrix <- as(load_scipy_csc_npz(file.path(reference_dir, "counts.npz")), "dgCMatrix")
cells <- fread(file.path(reference_dir, "cells.tsv"))
features <- fread(file.path(reference_dir, "features.tsv"))
dimnames(counts_matrix) <- list(features$feature_id, cells$cell_id)

set.seed(as.integer(config$project$seed))
started <- Sys.time()
model <- fit_guided_gtm(counts_matrix, cells, features, config, verbose = TRUE)
phi_matrix <- phi(model)
rownames(phi_matrix) <- features$feature_id
saveRDS(phi_matrix, file.path(output_dir, "phi.rds"))
saveRDS(theta(model), file.path(output_dir, "training_theta.rds"))
saveRDS(ndk(model), file.path(output_dir, "training_ndk.rds"))
effective_features <- apply(phi_matrix, 2, function(values) 1 / sum(values^2))
write_json(
  list(
    config = normalizePath(config_path),
    n_cells = ncol(counts_matrix),
    n_features = nrow(counts_matrix),
    n_topics = ncol(phi_matrix),
    topic_names = colnames(phi_matrix),
    elapsed_seconds = as.numeric(difftime(Sys.time(), started, units = "secs")),
    effective_features_per_topic = as.list(effective_features),
    phi_column_sums = as.list(colSums(phi_matrix))
  ),
  file.path(output_dir, "summary.json"),
  pretty = TRUE, auto_unbox = TRUE
)
capture.output(sessionInfo(), file = file.path(output_dir, "session_info.txt"))
message_time("Final model complete: %s", output_dir)
