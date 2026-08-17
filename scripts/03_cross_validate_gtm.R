#!/usr/bin/env Rscript

script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))))
source(file.path(script_dir, "lib", "gtm_utils.R"))
suppressPackageStartupMessages({
  library(SpaTM)
  library(SingleCellExperiment)
  library(S4Vectors)
  library(jsonlite)
})

config_path <- parse_config_argument("Cross-validate guided GTM on held-out pseudobulks")
config <- read_pipeline_config(config_path)
reference_dir <- result_path(config, "01_reference", "selected")
output_dir <- ensure_dir(result_path(config, "02_training", "cross_validation"))

counts_matrix <- as(load_scipy_csc_npz(file.path(reference_dir, "counts.npz")), "dgCMatrix")
cells <- fread(file.path(reference_dir, "cells.tsv"))
features <- fread(file.path(reference_dir, "features.tsv"))
stopifnot(nrow(counts_matrix) == nrow(features), ncol(counts_matrix) == nrow(cells))
dimnames(counts_matrix) <- list(features$feature_id, cells$cell_id)

folds <- stratified_folds(
  cells$cell_type,
  as.integer(config$validation$folds),
  as.integer(config$project$seed)
)
fold_table <- data.table(cell_id = cells$cell_id, cell_type = cells$cell_type, fold = folds)
fwrite(fold_table, file.path(output_dir, "fold_assignments.tsv"), sep = "\t")

all_predictions <- list()
all_metrics <- list()
for (fold in seq_len(as.integer(config$validation$folds))) {
  message_time("Cross-validation fold %d", fold)
  training_index <- which(folds != fold)
  testing_index <- which(folds == fold)
  model <- fit_guided_gtm(
    counts_matrix[, training_index, drop = FALSE],
    cells[training_index],
    features,
    config
  )
  fold_phi <- phi(model)
  rownames(fold_phi) <- features$feature_id
  saveRDS(fold_phi, file.path(output_dir, sprintf("phi_fold%02d.rds", fold)))
  saveRDS(theta(model), file.path(output_dir, sprintf("theta_train_fold%02d.rds", fold)))

  mixtures <- sample_mixture_counts(
    counts_matrix[, testing_index, drop = FALSE],
    cells$cell_type[testing_index],
    as.integer(config$validation$mixtures_per_fold),
    as.integer(config$validation$cells_per_mixture),
    as.numeric(config$validation$dirichlet_alpha),
    as.integer(config$validation$minimum_cells_per_type),
    as.integer(config$project$seed) + fold
  )
  estimated <- infer_topic_proportions(mixtures$counts, fold_phi, config)
  true <- mixtures$proportions[, colnames(estimated), drop = FALSE]
  prediction <- rbindlist(lapply(seq_len(nrow(estimated)), function(index) {
    data.table(
      fold = fold,
      mixture_id = rownames(estimated)[index],
      cell_type = colnames(estimated),
      true_proportion = as.numeric(true[index, ]),
      estimated_proportion = as.numeric(estimated[index, ])
    )
  }))
  all_predictions[[fold]] <- prediction
  metrics <- prediction[, .(
    pearson = if (sd(true_proportion) > 0 && sd(estimated_proportion) > 0) {
      cor(true_proportion, estimated_proportion)
    } else NA_real_,
    rmse = sqrt(mean((estimated_proportion - true_proportion)^2))
  ), by = .(fold, mixture_id)]
  all_metrics[[fold]] <- metrics
}

predictions <- rbindlist(all_predictions)
metrics <- rbindlist(all_metrics)
cell_type_metrics <- predictions[, .(
  pearson = cor(true_proportion, estimated_proportion),
  rmse = sqrt(mean((estimated_proportion - true_proportion)^2)),
  bias = mean(estimated_proportion - true_proportion)
), by = cell_type]
fwrite(predictions, file.path(output_dir, "proportion_predictions.tsv"), sep = "\t")
fwrite(metrics, file.path(output_dir, "mixture_metrics.tsv"), sep = "\t")
fwrite(cell_type_metrics, file.path(output_dir, "cell_type_metrics.tsv"), sep = "\t")
write_json(
  list(
    config = normalizePath(config_path),
    n_folds = uniqueN(predictions$fold),
    n_mixtures = uniqueN(predictions[, .(fold, mixture_id)]),
    median_pearson = median(metrics$pearson, na.rm = TRUE),
    median_rmse = median(metrics$rmse, na.rm = TRUE)
  ),
  file.path(output_dir, "summary.json"),
  pretty = TRUE, auto_unbox = TRUE
)
message_time("Cross-validation complete: %s", output_dir)

