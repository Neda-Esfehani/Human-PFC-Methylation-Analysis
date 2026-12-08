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
  "Validate inferGEx reconstruction using leakage-free held-out pseudobulks"
)
config <- read_pipeline_config(config_path)
reference_dir <- result_path(config, "01_reference", "selected")
cv_dir <- result_path(config, "02_training", "cross_validation")
raw_dir <- result_path(config, "03_validation", "raw_reference")
output_dir <- ensure_dir(result_path(config, "03_validation", "pseudobulk"))

counts_matrix <- as(load_scipy_csc_npz(file.path(reference_dir, "counts.npz")), "dgCMatrix")
cells <- fread(file.path(reference_dir, "cells.tsv"))
features <- fread(file.path(reference_dir, "features.tsv"))
fold_table <- fread(file.path(cv_dir, "fold_assignments.tsv"))
raw_mc <- as(load_scipy_csc_npz(file.path(raw_dir, "raw_mc.npz")), "dgCMatrix")
raw_cov <- as(load_scipy_csc_npz(file.path(raw_dir, "raw_cov.npz")), "dgCMatrix")
raw_features <- fread(file.path(raw_dir, "features.tsv"))
raw_cells <- fread(file.path(raw_dir, "cells.tsv"))

stopifnot(
  identical(as.character(cells$cell_id), as.character(fold_table$cell_id)),
  identical(as.character(cells$cell_id), as.character(raw_cells$cell_id))
)
dimnames(counts_matrix) <- list(features$feature_id, cells$cell_id)

excluded_chromosomes <- as.character(unlist(config$bulk$exclude_chromosomes))
keep <- !features$chrom %in% excluded_chromosomes
counts_matrix <- counts_matrix[keep, , drop = FALSE]
features <- features[keep]
feature_names <- features$feature_id
feature_bins <- sub("__(hypo|meth)$", "", feature_names)
feature_channels <- ifelse(grepl("__hypo$", feature_names), "hypo", "meth")
raw_index <- match(feature_bins, raw_features$genomic_bin)
if (anyNA(raw_index)) stop("Selected validation features are missing from raw mc/cov")
cell_type_levels <- sort(unique(as.character(cells$cell_type)))

safe_cor <- function(x, y, method = "pearson") {
  valid <- is.finite(x) & is.finite(y)
  if (sum(valid) < 3L || sd(x[valid]) <= 1e-12 || sd(y[valid]) <= 1e-12) {
    return(NA_real_)
  }
  cor(x[valid], y[valid], method = method)
}

profile_rows <- list()
theta_rows <- list()
feature_rows <- list()
n_mixtures <- as.integer(config$validation$mixtures_per_fold)
n_cells <- as.integer(config$validation$cells_per_mixture)
minimum_per_type <- as.integer(config$validation$minimum_cells_per_type)
percentile <- as.numeric(config$validation$bulk_percentile)
minimum_coverage <- as.numeric(config$validation$minimum_bin_coverage)
alpha_candidates <- as.numeric(unlist(config$validation$infergex_alpha_candidates))

for (fold in seq_len(as.integer(config$validation$folds))) {
  message_time("Reconstruction validation fold %d", fold)
  held_index <- which(fold_table$fold == fold)
  held_counts <- counts_matrix[, held_index, drop = FALSE]
  held_mc <- raw_mc[, held_index, drop = FALSE]
  held_cov <- raw_cov[, held_index, drop = FALSE]
  held_types <- as.character(cells$cell_type[held_index])
  pools <- lapply(cell_type_levels, function(cell_type) which(held_types == cell_type))
  names(pools) <- cell_type_levels
  if (any(lengths(pools) == 0L)) stop("A validation fold is missing a cell type")

  phi_matrix <- readRDS(file.path(cv_dir, sprintf("phi_fold%02d.rds", fold)))
  phi_matrix <- phi_matrix[feature_names, , drop = FALSE]
  topic_names <- colnames(phi_matrix)
  if (!identical(sort(topic_names), sort(cell_type_levels))) {
    stop("Profile validation currently requires one topic per cell type")
  }
  phi_matrix <- phi_matrix[, cell_type_levels, drop = FALSE]

  production_counts <- matrix(
    0, length(feature_names), n_mixtures,
    dimnames = list(feature_names, paste0("fold", fold, "_mixture", seq_len(n_mixtures)))
  )
  target_fraction <- matrix(
    0, n_mixtures, length(cell_type_levels),
    dimnames = list(colnames(production_counts), cell_type_levels)
  )
  true_profiles <- array(
    0, c(length(feature_names), length(cell_type_levels), n_mixtures),
    dimnames = list(feature_names, cell_type_levels, colnames(production_counts))
  )

  set.seed(as.integer(config$project$seed) + 1000L + fold)
  for (mixture in seq_len(n_mixtures)) {
    gamma <- rgamma(length(cell_type_levels), shape = config$validation$dirichlet_alpha)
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
    names(number) <- cell_type_levels
    target_fraction[mixture, ] <- number / sum(number)

    total_weights <- integer(length(held_index))
    type_sums <- matrix(
      0, length(feature_names), length(cell_type_levels),
      dimnames = list(feature_names, cell_type_levels)
    )
    for (cell_type in cell_type_levels) {
      sampled <- sample(pools[[cell_type]], number[[cell_type]], replace = TRUE)
      weights <- tabulate(sampled, nbins = length(held_index))
      total_weights <- total_weights + weights
      type_sums[, cell_type] <- as.numeric(held_counts %*% weights)
    }
    raw_profile <- sweep(type_sums, 2, number, "/")
    true_profiles[, , mixture] <- sweep(
      raw_profile, 2, pmax(colSums(raw_profile), 1e-15), "/"
    )

    mixture_mc <- as.numeric(held_mc %*% total_weights)
    mixture_cov <- as.numeric(held_cov %*% total_weights)
    valid <- mixture_cov >= minimum_coverage
    fraction <- rep(NA_real_, length(mixture_cov))
    fraction[valid] <- mixture_mc[valid] / mixture_cov[valid]
    hypo_score <- 1 - fraction
    meth_score <- fraction
    probability <- 1 - percentile / 100
    hypo_cut <- quantile(hypo_score[valid], probability, na.rm = TRUE, names = FALSE)
    meth_cut <- quantile(meth_score[valid], probability, na.rm = TRUE, names = FALSE)
    production_counts[, mixture] <- ifelse(
      feature_channels == "hypo",
      as.integer(valid[raw_index] & hypo_score[raw_index] >= hypo_cut),
      as.integer(valid[raw_index] & meth_score[raw_index] >= meth_cut)
    )
  }

  reconstructed_profiles <- true_profiles
  inferred_fraction <- target_fraction
  alpha_used <- numeric(n_mixtures)
  for (mixture in seq_len(n_mixtures)) {
    one_count <- as(
      matrix(
        production_counts[, mixture], ncol = 1,
        dimnames = list(feature_names, colnames(production_counts)[mixture])
      ),
      "dgCMatrix"
    )
    sce <- SingleCellExperiment(
      assays = list(counts = one_count),
      colData = DataFrame(sample_id = colnames(one_count)),
      rowData = DataFrame(feature_id = feature_names)
    )
    experiment <- SingleCellTopicExperiment(
      sce, guided = FALSE, K = ncol(phi_matrix), verbal = FALSE
    )
    raw_result <- NULL
    for (alpha in alpha_candidates) {
      candidate <- infer_gex(
        experiment, phi_matrix, alpha,
        as.integer(config$validation$inference_threads),
        as.integer(config$validation$inference_iterations)
      )[[1]]
      if (all(is.finite(as.matrix(candidate$cell_gamma)))) {
        raw_result <- candidate
        alpha_used[mixture] <- alpha
        break
      }
    }
    if (is.null(raw_result)) stop("inferGEx failed for fold ", fold, ", mixture ", mixture)
    reconstructed <- reconstruct_infergex_sample(
      raw_result, production_counts[, mixture], feature_names, cell_type_levels
    )
    reconstructed_profiles[, , mixture] <- reconstructed$profile_normalized
    inferred_fraction[mixture, ] <- reconstructed$theta
  }

  profile_rows[[fold]] <- rbindlist(lapply(seq_len(n_mixtures), function(mixture) {
    rbindlist(lapply(cell_type_levels, function(cell_type) {
      truth <- true_profiles[, cell_type, mixture]
      estimate <- reconstructed_profiles[, cell_type, mixture]
      data.table(
        fold = fold,
        mixture_id = dimnames(true_profiles)[[3]][mixture],
        cell_type = cell_type,
        pearson = safe_cor(truth, estimate),
        spearman = safe_cor(truth, estimate, "spearman"),
        rmse = sqrt(mean((truth - estimate)^2, na.rm = TRUE)),
        mae = mean(abs(truth - estimate), na.rm = TRUE)
      )
    }))
  }))
  theta_rows[[fold]] <- rbindlist(lapply(cell_type_levels, function(cell_type) {
    data.table(
      fold = fold,
      mixture_id = rownames(target_fraction),
      cell_type = cell_type,
      true_fraction = target_fraction[, cell_type],
      inferred_fraction = inferred_fraction[, cell_type],
      infergex_alpha = alpha_used
    )
  }))
  feature_rows[[fold]] <- rbindlist(lapply(cell_type_levels, function(cell_type) {
    data.table(
      fold = fold,
      feature = feature_names,
      cell_type = cell_type,
      pearson = vapply(seq_along(feature_names), function(index) {
        safe_cor(
          true_profiles[index, cell_type, ],
          reconstructed_profiles[index, cell_type, ]
        )
      }, numeric(1)),
      rmse = vapply(seq_along(feature_names), function(index) {
        sqrt(mean(
          (true_profiles[index, cell_type, ] -
             reconstructed_profiles[index, cell_type, ])^2,
          na.rm = TRUE
        ))
      }, numeric(1))
    )
  }))
}

profile_metrics <- rbindlist(profile_rows)
theta_values <- rbindlist(theta_rows)
feature_fold_metrics <- rbindlist(feature_rows)
profile_summary <- profile_metrics[, .(
  n = .N,
  median_pearson = median(pearson, na.rm = TRUE),
  q25_pearson = quantile(pearson, 0.25, na.rm = TRUE),
  q75_pearson = quantile(pearson, 0.75, na.rm = TRUE),
  median_spearman = median(spearman, na.rm = TRUE),
  median_rmse = median(rmse, na.rm = TRUE)
), by = cell_type]
theta_summary <- theta_values[, .(
  pearson = safe_cor(true_fraction, inferred_fraction),
  rmse = sqrt(mean((true_fraction - inferred_fraction)^2)),
  bias = mean(inferred_fraction - true_fraction)
), by = cell_type]
feature_summary <- feature_fold_metrics[, .(
  n_estimable_folds = sum(is.finite(pearson)),
  recovery_pearson = if (sum(is.finite(pearson))) {
    tanh(mean(atanh(pmin(pmax(pearson[is.finite(pearson)], -0.999999), 0.999999))))
  } else NA_real_,
  median_rmse = median(rmse, na.rm = TRUE)
), by = .(feature, cell_type)]

fwrite(profile_metrics, file.path(output_dir, "profile_metrics_by_mixture.tsv"), sep = "\t")
fwrite(profile_summary, file.path(output_dir, "profile_summary_by_cell_type.tsv"), sep = "\t")
fwrite(theta_values, file.path(output_dir, "proportion_values_by_mixture.tsv"), sep = "\t")
fwrite(theta_summary, file.path(output_dir, "proportion_summary_by_cell_type.tsv"), sep = "\t")
fwrite(feature_fold_metrics, file.path(output_dir, "feature_metrics_by_fold.tsv"), sep = "\t")
fwrite(feature_summary, file.path(output_dir, "feature_recovery_summary.tsv"), sep = "\t")
write_json(
  list(
    config = normalizePath(config_path),
    folds = as.integer(config$validation$folds),
    mixtures_per_fold = n_mixtures,
    cells_per_mixture = n_cells,
    production_encoding_percentile = percentile,
    minimum_bin_coverage = minimum_coverage
  ),
  file.path(output_dir, "summary.json"),
  pretty = TRUE, auto_unbox = TRUE
)
capture.output(sessionInfo(), file = file.path(output_dir, "session_info.txt"))
message_time("Pseudobulk reconstruction validation complete: %s", output_dir)

