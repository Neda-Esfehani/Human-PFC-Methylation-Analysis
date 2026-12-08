#!/usr/bin/env Rscript

script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))))
source(file.path(script_dir, "lib", "gtm_utils.R"))
suppressPackageStartupMessages({
  library(SpaTM)
  library(SingleCellExperiment)
  library(S4Vectors)
  library(jsonlite)
})

config_path <- parse_config_argument(
  "Validate the final GTM on independent external single-cell pseudobulks"
)
config <- read_pipeline_config(config_path)
settings <- config$external_validation
prepared_dir <- result_path(config, "03_external_validation", "prepared")
reference_dir <- result_path(config, "01_reference", "selected")
model_dir <- result_path(config, "02_training", "final_model")
output_dir <- ensure_dir(result_path(config, "03_external_validation", "results"))

encoded_counts <- as(
  load_scipy_csc_npz(file.path(prepared_dir, "encoded_counts.npz")),
  "dgCMatrix"
)
raw_mc <- as(load_scipy_csc_npz(file.path(prepared_dir, "raw_mc.npz")), "dgCMatrix")
raw_cov <- as(load_scipy_csc_npz(file.path(prepared_dir, "raw_cov.npz")), "dgCMatrix")
cells <- fread(file.path(prepared_dir, "cells.tsv"))
features <- fread(file.path(prepared_dir, "features.tsv"))
raw_features <- fread(file.path(prepared_dir, "raw_features.tsv"))
training_counts <- as(
  load_scipy_csc_npz(file.path(reference_dir, "counts.npz")),
  "dgCMatrix"
)
training_cells <- fread(file.path(reference_dir, "cells.tsv"))
phi_matrix <- as.matrix(readRDS(file.path(model_dir, "phi.rds")))

stopifnot(
  nrow(encoded_counts) == nrow(features),
  ncol(encoded_counts) == nrow(cells),
  nrow(raw_mc) == nrow(raw_features),
  ncol(raw_mc) == nrow(cells),
  nrow(training_counts) == nrow(features),
  ncol(training_counts) == nrow(training_cells),
  identical(rownames(phi_matrix), as.character(features$feature_id))
)
dimnames(encoded_counts) <- list(features$feature_id, cells$cell_id)
dimnames(raw_mc) <- list(raw_features$genomic_bin, cells$cell_id)
dimnames(raw_cov) <- list(raw_features$genomic_bin, cells$cell_id)

# Match the deployed real-bulk proportion workflow by removing configured chromosomes.
excluded_chromosomes <- as.character(unlist(config$bulk$exclude_chromosomes))
keep_feature <- !features$chrom %in% excluded_chromosomes
features <- features[keep_feature]
encoded_counts <- encoded_counts[keep_feature, , drop = FALSE]
training_counts <- training_counts[keep_feature, , drop = FALSE]
phi_matrix <- phi_matrix[features$feature_id, , drop = FALSE]
phi_matrix[!is.finite(phi_matrix) | phi_matrix < 0] <- 0
phi_matrix <- phi_matrix + 1e-8
phi_matrix <- sweep(phi_matrix, 2, pmax(colSums(phi_matrix), 1e-15), "/")

cell_types <- sort(unique(as.character(cells$cell_type)))
model_cell_types <- sort(colnames(phi_matrix))
if (!all(cell_types %in% model_cell_types)) {
  stop("An external cell class is absent from the final model topics")
}
if (any(grepl("_t[0-9]+$", colnames(phi_matrix)))) {
  stop("External proportion validation currently requires one topic per cell class")
}
if (!setequal(cell_types, model_cell_types)) {
  stop("External validation must contain all five model cell classes")
}
phi_matrix <- phi_matrix[, model_cell_types, drop = FALSE]
feature_names <- features$feature_id
feature_bins <- sub("__(hypo|meth)$", "", feature_names)
feature_channels <- ifelse(grepl("__hypo$", feature_names), "hypo", "meth")
feature_to_raw <- match(feature_bins, raw_features$genomic_bin)
if (anyNA(feature_to_raw)) stop("External raw matrices are missing model bins")

summarize_activation <- function(counts, metadata, dataset_name) {
  rbindlist(lapply(sort(unique(as.character(metadata$cell_type))), function(cell_type) {
    cell_index <- which(metadata$cell_type == cell_type)
    subset <- counts[, cell_index, drop = FALSE]
    data.table(
      dataset = dataset_name,
      cell_type = cell_type,
      n_cells = length(cell_index),
      mean_active_features_per_cell = mean(Matrix::colSums(subset)),
      mean_active_fraction = sum(subset) / (nrow(subset) * ncol(subset)),
      mean_hypo_active_fraction = sum(subset[features$channel == "hypo", ]) /
        (sum(features$channel == "hypo") * ncol(subset)),
      mean_meth_active_fraction = sum(subset[features$channel == "meth", ]) /
        (sum(features$channel == "meth") * ncol(subset))
    )
  }))
}
activation_diagnostic <- rbind(
  summarize_activation(training_counts, training_cells, "Training reference"),
  summarize_activation(encoded_counts, cells, "External snmC-seq/snmC-seq2")
)

safe_cor <- function(x, y, method = "pearson") {
  valid <- is.finite(x) & is.finite(y)
  if (sum(valid) < 3L || sd(x[valid]) <= 1e-12 || sd(y[valid]) <= 1e-12) {
    return(NA_real_)
  }
  cor(x[valid], y[valid], method = method)
}

infergex_topic_fraction <- function(
    raw_result, bulk_counts, feature_count, topic_names
) {
  gamma <- as.matrix(raw_result$cell_gamma)
  assignment <- as.matrix(raw_result$cell_mtx)
  if (nrow(gamma) != nrow(assignment)) {
    stop("inferGEx gamma and assignment rows differ")
  }
  feature_index <- as.integer(assignment[, 3])
  if (min(feature_index, na.rm = TRUE) == 0L) {
    feature_index <- feature_index + 1L
  }
  if (any(feature_index < 1L | feature_index > feature_count)) {
    stop("inferGEx returned out-of-range feature indices")
  }
  assigned_signal <- as.numeric(bulk_counts[feature_index])
  assigned_signal[!is.finite(assigned_signal)] <- 0
  topic_signal <- colSums(gamma * assigned_signal)
  setNames(topic_signal / pmax(sum(topic_signal), 1e-15), topic_names)
}

calculate_proportion_metrics <- function(values) {
  list(
    by_mixture = values[, .(
      pearson = safe_cor(true_fraction, estimated_fraction),
      rmse = sqrt(mean((estimated_fraction - true_fraction)^2))
    ), by = mixture_id],
    by_cell_type = values[, .(
      pearson = safe_cor(true_fraction, estimated_fraction),
      rmse = sqrt(mean((estimated_fraction - true_fraction)^2)),
      bias = mean(estimated_fraction - true_fraction)
    ), by = cell_type]
  )
}

n_mixtures <- as.integer(settings$mixtures)
n_cells <- as.integer(settings$cells_per_mixture)
minimum_per_type <- as.integer(settings$minimum_cells_per_type)
pools <- lapply(cell_types, function(cell_type) which(cells$cell_type == cell_type))
names(pools) <- cell_types
if (any(lengths(pools) == 0L)) stop("External data are missing a model cell class")

encoded_mixtures <- matrix(
  0, nrow(encoded_counts), n_mixtures,
  dimnames = list(feature_names, paste0("external_mix", seq_len(n_mixtures)))
)
production_counts <- encoded_mixtures
production_methylation <- matrix(
  NA_real_, nrow(raw_mc), n_mixtures,
  dimnames = list(rownames(raw_mc), colnames(encoded_mixtures))
)
true_fraction <- matrix(
  0, n_mixtures, length(cell_types),
  dimnames = list(colnames(encoded_mixtures), cell_types)
)
mixture_design <- list()

set.seed(as.integer(settings$seed))
for (mixture in seq_len(n_mixtures)) {
  gamma <- rgamma(length(cell_types), shape = as.numeric(settings$dirichlet_alpha))
  target <- gamma / sum(gamma)
  number <- pmax(minimum_per_type, as.integer(round(target * n_cells)))
  while (sum(number) > n_cells) {
    eligible <- which(number > minimum_per_type)
    index <- eligible[which.max(number[eligible] - target[eligible] * n_cells)]
    number[index] <- number[index] - 1L
  }
  while (sum(number) < n_cells) {
    index <- which.max(target - number / sum(number))
    number[index] <- number[index] + 1L
  }
  names(number) <- cell_types
  true_fraction[mixture, ] <- number / sum(number)

  total_weights <- integer(ncol(encoded_counts))
  for (cell_type in cell_types) {
    selected <- sample(pools[[cell_type]], number[[cell_type]], replace = TRUE)
    weights <- tabulate(selected, nbins = ncol(encoded_counts))
    total_weights <- total_weights + weights
  }
  encoded_mixtures[, mixture] <- as.numeric(encoded_counts %*% total_weights)

  mixture_mc <- as.numeric(raw_mc %*% total_weights)
  mixture_cov <- as.numeric(raw_cov %*% total_weights)
  valid <- mixture_cov >= as.numeric(settings$minimum_bulk_bin_coverage)
  methylation <- rep(NA_real_, length(mixture_cov))
  methylation[valid] <- mixture_mc[valid] / mixture_cov[valid]
  production_methylation[, mixture] <- methylation
  if (identical(config$encoding$bulk_mode, "pooled_quantile")) {
    hypo_threshold <- NA_real_
    meth_threshold <- NA_real_
  } else {
    hypo_score <- 1 - methylation
    meth_score <- methylation
    quantile_probability <- 1 - as.numeric(settings$bulk_percentile) / 100
    hypo_threshold <- quantile(
      hypo_score[valid], quantile_probability, na.rm = TRUE, names = FALSE
    )
    meth_threshold <- quantile(
      meth_score[valid], quantile_probability, na.rm = TRUE, names = FALSE
    )
    production_counts[, mixture] <- ifelse(
      feature_channels == "hypo",
      as.integer(valid[feature_to_raw] &
        hypo_score[feature_to_raw] >= hypo_threshold),
      as.integer(valid[feature_to_raw] &
        meth_score[feature_to_raw] >= meth_threshold)
    )
  }
  mixture_design[[mixture]] <- data.table(
    mixture_id = colnames(encoded_mixtures)[mixture],
    cell_type = cell_types,
    n_cells = as.integer(number),
    true_fraction = as.numeric(true_fraction[mixture, ]),
    hypo_threshold = hypo_threshold,
    meth_threshold = meth_threshold
  )
}

if (identical(config$encoding$bulk_mode, "pooled_quantile")) {
  pooled_beta <- as.numeric(production_methylation)
  pooled_beta <- pooled_beta[is.finite(pooled_beta)]
  if (!length(pooled_beta)) stop("No valid external pseudobulk beta values")
  hypo_beta_threshold <- quantile(
    pooled_beta,
    as.numeric(settings$bulk_percentile) / 100,
    na.rm = TRUE,
    names = FALSE
  )
  meth_beta_threshold <- quantile(
    pooled_beta,
    1 - as.numeric(settings$bulk_percentile) / 100,
    na.rm = TRUE,
    names = FALSE
  )
  for (mixture in seq_len(n_mixtures)) {
    methylation <- production_methylation[, mixture]
    valid <- is.finite(methylation)
    production_counts[, mixture] <- ifelse(
      feature_channels == "hypo",
      as.integer(valid[feature_to_raw] &
        methylation[feature_to_raw] <= hypo_beta_threshold),
      as.integer(valid[feature_to_raw] &
        methylation[feature_to_raw] >= meth_beta_threshold)
    )
    mixture_design[[mixture]][, `:=`(
      hypo_threshold = hypo_beta_threshold,
      meth_threshold = meth_beta_threshold
    )]
  }
  message_time(
    "External pooled beta thresholds: hypo <= %.6f, meth >= %.6f",
    hypo_beta_threshold, meth_beta_threshold
  )
}
fwrite(rbindlist(mixture_design), file.path(output_dir, "mixture_design.tsv"), sep = "\t")

message_time("Inferring external pseudobulk cell fractions")
estimated_fraction <- infer_topic_proportions(
  as(encoded_mixtures, "dgCMatrix"), phi_matrix, config
)
estimated_fraction <- estimated_fraction[, model_cell_types, drop = FALSE]
estimated_fraction <- estimated_fraction[, cell_types, drop = FALSE]
estimated_fraction <- sweep(
  estimated_fraction,
  1,
  pmax(rowSums(estimated_fraction), 1e-15),
  "/"
)
direct_values <- rbindlist(lapply(seq_len(n_mixtures), function(mixture) {
  data.table(
    mixture_id = rownames(true_fraction)[mixture],
    cell_type = cell_types,
    true_fraction = as.numeric(true_fraction[mixture, ]),
    estimated_fraction = as.numeric(estimated_fraction[mixture, ])
  )
}))
direct_metrics <- calculate_proportion_metrics(direct_values)

message_time("Running inferGEx on %d external pseudobulks", n_mixtures)
raw_results <- vector("list", n_mixtures)
names(raw_results) <- colnames(production_counts)
alpha_used <- numeric(n_mixtures)
alpha_candidates <- as.numeric(unlist(config$validation$infergex_alpha_candidates))
for (mixture in seq_len(n_mixtures)) {
  one_count <- as(
    matrix(
      production_counts[, mixture],
      ncol = 1,
      dimnames = list(feature_names, colnames(production_counts)[mixture])
    ),
    "dgCMatrix"
  )
  bulk_sce <- SingleCellExperiment(
    assays = list(counts = one_count),
    colData = DataFrame(mixture_id = colnames(one_count)),
    rowData = DataFrame(feature_id = feature_names)
  )
  bulk_experiment <- SingleCellTopicExperiment(
    bulk_sce, guided = FALSE, K = ncol(phi_matrix), verbal = FALSE
  )
  for (candidate_index in seq_along(alpha_candidates)) {
    alpha <- alpha_candidates[candidate_index]
    set.seed(
      as.integer(settings$seed) + 100000L + mixture * 100L + candidate_index
    )
    candidate <- infer_gex(
      bulk_experiment,
      phi_matrix,
      alpha,
      as.integer(config$validation$inference_threads),
      as.integer(config$validation$inference_iterations)
    )[[1]]
    if (all(is.finite(as.matrix(candidate$cell_gamma)))) {
      raw_results[[mixture]] <- candidate
      alpha_used[mixture] <- alpha
      break
    }
  }
  if (is.null(raw_results[[mixture]])) {
    stop("inferGEx failed for external mixture ", mixture)
  }
}

bulkstyle_fraction_all <- matrix(
  0,
  n_mixtures,
  length(model_cell_types),
  dimnames = list(rownames(true_fraction), model_cell_types)
)
for (mixture in seq_len(n_mixtures)) {
  bulkstyle_fraction_all[mixture, ] <- infergex_topic_fraction(
    raw_results[[mixture]],
    production_counts[, mixture],
    length(feature_names),
    model_cell_types
  )
}
bulkstyle_fraction <- bulkstyle_fraction_all[, cell_types, drop = FALSE]
bulkstyle_fraction <- sweep(
  bulkstyle_fraction,
  1,
  pmax(rowSums(bulkstyle_fraction), 1e-15),
  "/"
)

bulkstyle_values <- rbindlist(lapply(cell_types, function(cell_type) {
  data.table(
    mixture_id = rownames(true_fraction),
    cell_type = cell_type,
    true_fraction = true_fraction[, cell_type],
    estimated_fraction = bulkstyle_fraction[, cell_type]
  )
}))
bulkstyle_metrics <- calculate_proportion_metrics(bulkstyle_values)
method_summary <- rbind(
  data.table(
    method = "Direct encoded-cell aggregation",
    median_mixture_pearson = median(direct_metrics$by_mixture$pearson, na.rm = TRUE),
    median_mixture_rmse = median(direct_metrics$by_mixture$rmse, na.rm = TRUE)
  ),
  data.table(
    method = "Bulk-style encoding and inferGEx",
    median_mixture_pearson = median(
      bulkstyle_metrics$by_mixture$pearson, na.rm = TRUE
    ),
    median_mixture_rmse = median(
      bulkstyle_metrics$by_mixture$rmse, na.rm = TRUE
    )
  )
)

fwrite(direct_values, file.path(output_dir, "direct_proportion_values.tsv"), sep = "\t")
fwrite(
  direct_metrics$by_mixture,
  file.path(output_dir, "direct_proportion_metrics_by_mixture.tsv"),
  sep = "\t"
)
fwrite(
  direct_metrics$by_cell_type,
  file.path(output_dir, "direct_proportion_metrics_by_cell_type.tsv"),
  sep = "\t"
)
fwrite(
  bulkstyle_values,
  file.path(output_dir, "bulkstyle_proportion_values.tsv"),
  sep = "\t"
)
fwrite(
  bulkstyle_metrics$by_mixture,
  file.path(output_dir, "bulkstyle_proportion_metrics_by_mixture.tsv"),
  sep = "\t"
)
fwrite(
  bulkstyle_metrics$by_cell_type,
  file.path(output_dir, "bulkstyle_proportion_metrics_by_cell_type.tsv"),
  sep = "\t"
)
fwrite(method_summary, file.path(output_dir, "proportion_method_summary.tsv"), sep = "\t")
fwrite(
  data.table(
    mixture_id = colnames(production_counts),
    infergex_alpha = alpha_used
  ),
  file.path(output_dir, "infergex_alpha_by_mixture.tsv"),
  sep = "\t"
)
fwrite(
  activation_diagnostic,
  file.path(output_dir, "feature_activation_by_dataset.tsv"),
  sep = "\t"
)

write_json(
  list(
    config = normalizePath(config_path),
    external_dataset = settings$mcds_file,
    n_external_cells = nrow(cells),
    cells_per_type = as.list(table(cells$cell_type)),
    validation_cell_types = cell_types,
    model_cell_types = model_cell_types,
    n_features_after_chromosome_exclusion = nrow(encoded_counts),
    excluded_chromosomes = excluded_chromosomes,
    n_mixtures = n_mixtures,
    cells_per_mixture = n_cells,
    direct_median_mixture_pearson = median(
      direct_metrics$by_mixture$pearson, na.rm = TRUE
    ),
    direct_median_mixture_rmse = median(
      direct_metrics$by_mixture$rmse, na.rm = TRUE
    ),
    bulkstyle_median_mixture_pearson = median(
      bulkstyle_metrics$by_mixture$pearson, na.rm = TRUE
    ),
    bulkstyle_median_mixture_rmse = median(
      bulkstyle_metrics$by_mixture$rmse, na.rm = TRUE
    ),
    infergex_alpha_counts = as.list(table(alpha_used)),
    bulkstyle_pearson_by_cell_type = as.list(
      setNames(
        bulkstyle_metrics$by_cell_type$pearson,
        bulkstyle_metrics$by_cell_type$cell_type
      )
    ),
    bulkstyle_rmse_by_cell_type = as.list(
      setNames(
        bulkstyle_metrics$by_cell_type$rmse,
        bulkstyle_metrics$by_cell_type$cell_type
      )
    )
  ),
  file.path(output_dir, "summary.json"),
  pretty = TRUE,
  auto_unbox = TRUE
)
capture.output(sessionInfo(), file = file.path(output_dir, "session_info.txt"))
message_time("External validation complete: %s", output_dir)
