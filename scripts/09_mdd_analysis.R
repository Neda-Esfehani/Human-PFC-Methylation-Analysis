#!/usr/bin/env Rscript

script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))))
source(file.path(script_dir, "lib", "gtm_utils.R"))
suppressPackageStartupMessages(library(limma))

config_path <- parse_config_argument("Test reconstructed methylation profiles for MDD-control differences")
config <- read_pipeline_config(config_path)
reconstruction_dir <- result_path(config, "04_bulk", "reconstruction")
output_dir <- ensure_dir(result_path(config, "05_mdd"))
reconstruction <- readRDS(file.path(reconstruction_dir, "reconstructed_profiles.rds"))

excluded <- as.character(unlist(config$bulk$exclude_sample_ids))
reconstruction <- reconstruction[setdiff(names(reconstruction), excluded)]
sample_ids <- names(reconstruction)
metadata <- fread(config$bulk$sample_metadata_csv)
sample_id_column <- config$bulk$sample_id_column
setnames(metadata, sample_id_column, "sample_id")
metadata[, sample_id := as.character(sample_id)]
metadata <- metadata[match(sample_ids, sample_id)]
if (anyNA(metadata$sample_id)) stop("Not every reconstructed sample matched the metadata")

case_values <- as.character(unlist(config$mdd$case_values))
diagnosis_column <- config$mdd$diagnosis_source_column
metadata[, diagnosis := ifelse(
  get(diagnosis_column) %in% case_values,
  config$mdd$case_label,
  config$mdd$control_label
)]
metadata[, diagnosis := factor(
  diagnosis, levels = c(config$mdd$control_label, config$mdd$case_label)
)]
metadata[, sex := factor(sex)]

profile_matrices <- function(reconstructed) {
  cell_types <- colnames(reconstructed[[1]]$profile)
  output <- lapply(cell_types, function(cell_type) {
    matrix <- vapply(
      reconstructed,
      function(sample) sample$profile[, cell_type],
      numeric(nrow(reconstructed[[1]]$profile))
    )
    rownames(matrix) <- rownames(reconstructed[[1]]$profile)
    colnames(matrix) <- names(reconstructed)
    matrix[!is.finite(matrix)] <- 0
    matrix
  })
  names(output) <- cell_types
  output
}

parse_features <- function(feature_names) {
  genomic_bin <- sub("__(hypo|meth)$", "", feature_names)
  pieces <- strsplit(genomic_bin, "[:-]")
  data.table(
    feature = feature_names,
    genomic_bin = genomic_bin,
    channel = fifelse(
      grepl("__hypo$", feature_names), "hypo",
      fifelse(grepl("__meth$", feature_names), "meth", "single")
    ),
    chrom = vapply(pieces, `[`, character(1), 1),
    start = as.numeric(vapply(pieces, `[`, character(1), 2)),
    end = as.numeric(vapply(pieces, `[`, character(1), 3))
  )
}

collapse_channels <- function(matrix) {
  information <- parse_features(rownames(matrix))
  standardized <- t(scale(t(matrix)))
  standardized[!is.finite(standardized)] <- 0
  standardized[information$channel == "hypo", ] <-
    -standardized[information$channel == "hypo", , drop = FALSE]
  groups <- split(seq_len(nrow(standardized)), information$genomic_bin)
  collapsed <- do.call(rbind, lapply(groups, function(indices) {
    colMeans(standardized[indices, , drop = FALSE])
  }))
  rownames(collapsed) <- names(groups)
  colnames(collapsed) <- colnames(matrix)
  collapsed
}

run_model <- function(matrix, sample_metadata, cell_type, feature_space, analysis_set) {
  nonzero <- rowSums(abs(matrix) > 1e-12)
  feature_sd <- apply(matrix, 1, sd)
  keep <- (
    nonzero >= as.integer(config$mdd$minimum_nonzero_samples) &
      is.finite(feature_sd) &
      feature_sd >= as.numeric(config$mdd$minimum_feature_sd)
  )
  filters <- data.table(
    feature = rownames(matrix),
    n_nonzero = nonzero,
    sd = feature_sd,
    retained = keep,
    cell_type = cell_type,
    feature_space = feature_space,
    analysis_set = analysis_set
  )
  matrix <- matrix[keep, , drop = FALSE]
  if (!nrow(matrix)) return(list(results = NULL, filters = filters))

  sample_metadata <- copy(sample_metadata)
  sample_metadata[, age_centered := age - mean(age)]
  design <- model.matrix(~ diagnosis + age_centered + sex, data = sample_metadata)
  if (qr(design)$rank < ncol(design)) stop("MDD design matrix is rank deficient")
  coefficient <- paste0("diagnosis", config$mdd$case_label)
  fit <- eBayes(lmFit(matrix, design), trend = TRUE)
  results <- as.data.table(
    topTable(fit, coef = coefficient, number = Inf, sort.by = "P"),
    keep.rownames = "feature"
  )
  setnames(
    results,
    c("logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B"),
    c("effect_case_minus_control", "mean_signal", "t_statistic", "p_value",
      "fdr_cell_type", "log_odds")
  )
  results[, `:=`(
    cell_type = cell_type,
    feature_space = feature_space,
    analysis_set = analysis_set,
    n_samples = nrow(sample_metadata),
    n_cases = sum(sample_metadata$diagnosis == config$mdd$case_label),
    n_controls = sum(sample_metadata$diagnosis == config$mdd$control_label)
  )]
  list(results = results, filters = filters)
}

matrices <- profile_matrices(reconstruction)
analysis_indices <- list(
  primary_all_samples = seq_along(sample_ids),
  sensitivity_shared_age = which(metadata$age >= as.numeric(config$mdd$sensitivity_minimum_age))
)
result_list <- list()
filter_list <- list()
for (analysis_set in names(analysis_indices)) {
  indices <- analysis_indices[[analysis_set]]
  subset_metadata <- metadata[indices]
  if (uniqueN(subset_metadata$diagnosis) < 2L) {
    warning("Skipping ", analysis_set, ": only one diagnosis class")
    next
  }
  for (cell_type in names(matrices)) {
    exact <- matrices[[cell_type]][, indices, drop = FALSE]
    spaces <- list(
      exact_channel = exact,
      channel_collapsed_z = collapse_channels(exact)
    )
    for (feature_space in names(spaces)) {
      key <- paste(analysis_set, cell_type, feature_space, sep = "|")
      fit <- run_model(
        spaces[[feature_space]], subset_metadata, cell_type, feature_space, analysis_set
      )
      result_list[[key]] <- fit$results
      filter_list[[key]] <- fit$filters
    }
  }
}

results <- rbindlist(result_list, use.names = TRUE, fill = TRUE)
filters <- rbindlist(filter_list, use.names = TRUE, fill = TRUE)
results[, fdr_global := p.adjust(p_value, method = "BH"), by = .(analysis_set, feature_space)]
information <- parse_features(results$feature)
results[, `:=`(
  genomic_bin = information$genomic_bin,
  channel = information$channel,
  chrom = information$chrom,
  start = information$start,
  end = information$end
)]
results[feature_space == "channel_collapsed_z", channel := "collapsed"]
setorder(results, analysis_set, feature_space, cell_type, p_value)

summary <- results[, .(
  n_tested = .N,
  n_nominal_005 = sum(p_value < 0.05),
  n_fdr_cell_type_010 = sum(fdr_cell_type < 0.10),
  n_fdr_global_010 = sum(fdr_global < 0.10),
  minimum_p = min(p_value),
  minimum_global_fdr = min(fdr_global)
), by = .(analysis_set, feature_space, cell_type)]
primary_hits <- results[
  analysis_set == "primary_all_samples" &
    (fdr_cell_type < as.numeric(config$mdd$primary_fdr) |
       fdr_global < as.numeric(config$mdd$primary_fdr))
]

comparison <- merge(
  results[
    analysis_set == "primary_all_samples",
    .(feature_space, cell_type, feature, primary_effect = effect_case_minus_control,
      primary_p = p_value, primary_fdr = fdr_cell_type)
  ],
  results[
    analysis_set == "sensitivity_shared_age",
    .(feature_space, cell_type, feature, sensitivity_effect = effect_case_minus_control,
      sensitivity_p = p_value, sensitivity_fdr = fdr_cell_type)
  ],
  by = c("feature_space", "cell_type", "feature")
)
comparison[, direction_concordant := sign(primary_effect) == sign(sensitivity_effect)]

fwrite(
  metadata[, .(sample_id, age, sex, diagnosis, diagnosis_source = get(diagnosis_column))],
  file.path(output_dir, "analysis_sample_metadata.tsv"), sep = "\t"
)
fwrite(results, file.path(output_dir, "mdd_results.tsv"), sep = "\t")
fwrite(filters, file.path(output_dir, "feature_filters.tsv"), sep = "\t")
fwrite(summary, file.path(output_dir, "mdd_summary.tsv"), sep = "\t")
fwrite(primary_hits, file.path(output_dir, "primary_fdr_hits.tsv"), sep = "\t")
fwrite(comparison, file.path(output_dir, "primary_vs_sensitivity.tsv"), sep = "\t")
capture.output(sessionInfo(), file = file.path(output_dir, "session_info.txt"))
message_time("MDD analysis complete: %s", output_dir)

