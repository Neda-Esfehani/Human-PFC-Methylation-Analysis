#!/usr/bin/env Rscript

script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))))
source(file.path(script_dir, "lib", "gtm_utils.R"))
suppressPackageStartupMessages({
  library(jsonlite)
  library(limma)
})

config_path <- parse_config_argument("Analyze developmental reconstructed feature trajectories")
config <- read_pipeline_config(config_path)
settings <- config$reconstruction
input_dir <- result_path(config, "05_reconstruction")
output_dir <- ensure_dir(result_path(config, "06_reconstructed_trajectories"))

reconstruction <- readRDS(file.path(input_dir, "reconstructed_profiles.rds"))
features <- fread(file.path(input_dir, "features.tsv"))
metadata <- fread(config$bulk$sample_metadata_csv)

sample_id_column <- config$bulk$sample_id_column
if (sample_id_column != "sample_id") setnames(metadata, sample_id_column, "sample_id")
sample_ids <- names(reconstruction)
metadata <- metadata[match(sample_ids, as.character(sample_id))]
if (anyNA(metadata$sample_id) || nrow(metadata) != length(sample_ids)) {
  stop("Reconstructed samples do not align exactly to bulk metadata")
}
if (length(sample_ids) != as.integer(config$bulk$expected_samples_after_exclusion)) {
  stop("Reconstruction does not contain the expected 27-sample cohort")
}

age_column <- as.character(settings$age_column)
sex_column <- as.character(settings$sex_column)
repository_column <- as.character(settings$repository_column)
stage_column <- as.character(settings$developmental_stage_column)
required <- c(age_column, sex_column, repository_column, stage_column)
if (length(setdiff(required, names(metadata)))) {
  stop("Metadata missing reconstruction covariates: ", paste(setdiff(required, names(metadata)), collapse = ", "))
}

sample_data <- data.table(
  sample_id = sample_ids,
  age = as.numeric(metadata[[age_column]]),
  sex = factor(metadata[[sex_column]], levels = c("M", "F")),
  repository = factor(metadata[[repository_column]]),
  developmental_stage = factor(
    metadata[[stage_column]],
    levels = c("childhood", "mid_adolescence", "late_adolescence_young_adult")
  )
)
if (anyNA(sample_data)) stop("Age, sex, repository, and developmental stage must be complete")
sample_data[, age_centered := age - mean(age)]
fwrite(sample_data, file.path(output_dir, "sample_metadata_used.tsv"), sep = "\t")

cell_types <- CELL_TYPE_DISPLAY_ORDER
available_topics <- colnames(reconstruction[[1]]$profile)
if (!setequal(cell_types, available_topics)) {
  stop("Reconstructed topics do not match the five canonical cell types")
}

collapse_rows <- function(values, groups, operation = c("mean", "any")) {
  operation <- match.arg(operation)
  ordered_groups <- unique(groups)
  group_factor <- factor(groups, levels = ordered_groups)
  if (operation == "any") storage.mode(values) <- "numeric"
  summed <- rowsum(values, group_factor, reorder = FALSE)
  if (operation == "mean") {
    summed / as.numeric(table(group_factor))
  } else {
    summed > 0
  }
}

build_feature_spaces <- function(cell_type) {
  raw <- vapply(
    reconstruction,
    function(one_sample) as.numeric(one_sample$profile[, cell_type]),
    numeric(nrow(features))
  )
  rownames(raw) <- features$feature_id
  colnames(raw) <- sample_ids
  raw[!is.finite(raw)] <- 0

  # Exact features retain the direction-specific scores used by the trained
  # model. Collapsing is computed only as a secondary sensitivity analysis.
  bounded <- pmin(pmax(raw, 0), 1)
  methylation_oriented <- bounded
  hypo <- features$channel == "hypo"
  methylation_oriented[hypo, ] <- 1 - bounded[hypo, , drop = FALSE]

  genomic_bin <- as.character(features$genomic_bin)
  collapsed <- collapse_rows(methylation_oriented, genomic_bin, "mean")
  collapsed_present <- collapse_rows(raw > 1e-12, genomic_bin, "any")

  list(
    exact_channel_features = list(
      values = raw,
      present = raw > 1e-12,
      info = features[, .(
        feature_id, genomic_bin, chrom, start, end, channel
      )]
    ),
    collapsed_genomic_bins = list(
      values = collapsed,
      present = collapsed_present,
      info = unique(features[, .(
        feature_id = genomic_bin,
        genomic_bin,
        chrom,
        start,
        end,
        channel = "collapsed"
      )], by = "feature_id")
    )
  )
}

fit_limma_term <- function(values, design, coefficient, analysis_set, feature_space, cell_type) {
  fit <- eBayes(lmFit(values, design), trend = TRUE)
  table <- as.data.table(
    topTable(fit, coef = coefficient, number = Inf, sort.by = "none"),
    keep.rownames = "feature_id"
  )
  setnames(
    table,
    c("logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B"),
    c("estimate", "mean_score", "t_statistic", "p_value", "fdr_cell_type", "lods")
  )
  table[, `:=`(
    analysis_set = analysis_set,
    term = coefficient,
    feature_space = feature_space,
    cell_type = cell_type
  )]
  table
}

minimum_nonzero <- as.integer(settings$minimum_nonzero_samples)
minimum_sd <- as.numeric(settings$minimum_feature_sd)
all_results <- list()
filter_results <- list()
matrix_cache <- list()

for (cell_type in cell_types) {
  spaces <- build_feature_spaces(cell_type)
  matrix_cache[[cell_type]] <- spaces
  for (feature_space in names(spaces)) {
    feature_set <- spaces[[feature_space]]
    n_nonzero <- rowSums(feature_set$present)
    feature_sd <- apply(feature_set$values, 1, sd)
    keep <- n_nonzero >= minimum_nonzero & is.finite(feature_sd) & feature_sd >= minimum_sd
    filter_table <- data.table(
      feature_id = rownames(feature_set$values),
      cell_type = cell_type,
      feature_space = feature_space,
      n_nonzero_samples = n_nonzero,
      feature_sd = feature_sd,
      retained = keep
    )
    filter_results[[paste(cell_type, feature_space)]] <- filter_table
    values <- feature_set$values[keep, , drop = FALSE]
    if (!nrow(values)) next

    primary_design <- model.matrix(~ age_centered + sex, sample_data)
    interaction_design <- model.matrix(~ age_centered * sex, sample_data)
    repository_design <- model.matrix(~ age_centered + sex + repository, sample_data)
    stage_design <- model.matrix(~ 0 + developmental_stage + sex, sample_data)
    colnames(stage_design) <- sub("^developmental_stage", "", colnames(stage_design))
    stage_contrast <- makeContrasts(
      late_vs_child = late_adolescence_young_adult - childhood,
      levels = stage_design
    )
    stage_fit <- eBayes(contrasts.fit(lmFit(values, stage_design), stage_contrast), trend = TRUE)
    stage_table <- as.data.table(
      topTable(stage_fit, coef = "late_vs_child", number = Inf, sort.by = "none"),
      keep.rownames = "feature_id"
    )
    setnames(
      stage_table,
      c("logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B"),
      c("estimate", "mean_score", "t_statistic", "p_value", "fdr_cell_type", "lods")
    )
    stage_table[, `:=`(
      analysis_set = "developmental_stage",
      term = "late_vs_child",
      feature_space = feature_space,
      cell_type = cell_type
    )]

    all_results[[paste(cell_type, feature_space, "age")]] <- fit_limma_term(
      values, primary_design, "age_centered", "primary_age_sex", feature_space, cell_type
    )
    all_results[[paste(cell_type, feature_space, "sex")]] <- fit_limma_term(
      values, primary_design, "sexF", "primary_age_sex", feature_space, cell_type
    )
    all_results[[paste(cell_type, feature_space, "interaction")]] <- fit_limma_term(
      values, interaction_design, "age_centered:sexF", "age_by_sex", feature_space, cell_type
    )
    all_results[[paste(cell_type, feature_space, "repository")]] <- fit_limma_term(
      values, repository_design, "age_centered", "repository_adjusted_age", feature_space, cell_type
    )
    all_results[[paste(cell_type, feature_space, "stage")]] <- stage_table
  }
  message_time("Analyzed reconstructed profiles for %s", cell_type)
}

results <- rbindlist(all_results, use.names = TRUE, fill = TRUE)
filters <- rbindlist(filter_results, use.names = TRUE)
results[, fdr_global := p.adjust(p_value, method = "BH"),
        by = .(analysis_set, term, feature_space)]

feature_annotations <- rbindlist(list(
  features[, .(feature_id, genomic_bin, chrom, start, end, channel)],
  unique(features[, .(
    feature_id = genomic_bin,
    genomic_bin,
    chrom,
    start,
    end,
    channel = "collapsed"
  )], by = "feature_id")
))
results <- merge(
  results,
  feature_annotations,
  by = "feature_id",
  all.x = TRUE,
  sort = FALSE
)
results[, methylation_direction_estimate := fifelse(
  feature_space == "exact_channel_features" & channel == "hypo",
  -estimate,
  estimate
)]
results[, methylation_direction := fifelse(
  methylation_direction_estimate > 0,
  "methylation_gain",
  fifelse(methylation_direction_estimate < 0, "methylation_loss", "no_change")
)]
setcolorder(results, c(
  "analysis_set", "term", "feature_space", "cell_type", "feature_id",
  "genomic_bin", "chrom", "start", "end", "channel", "estimate",
  "methylation_direction_estimate", "methylation_direction", "mean_score",
  "t_statistic", "p_value", "fdr_cell_type", "fdr_global", "lods"
))

primary_space <- as.character(settings$primary_feature_space)
top_n <- as.integer(settings$top_features_per_cell_type)
top_features <- results[
  analysis_set == "primary_age_sex" & term == "age_centered" &
    feature_space == primary_space
][order(p_value), head(.SD, top_n), by = cell_type]
top_features[, rank_within_cell_type := seq_len(.N), by = cell_type]

top_feature_membership <- top_features[, .(
  cell_types = paste(sort(unique(cell_type)), collapse = ","),
  n_cell_types = uniqueN(cell_type)
), by = feature_id][order(-n_cell_types, feature_id)]

top_feature_overlap <- rbindlist(lapply(cell_types, function(cell_type_x) {
  features_x <- top_features[cell_type == cell_type_x, unique(feature_id)]
  rbindlist(lapply(cell_types, function(cell_type_y) {
    features_y <- top_features[cell_type == cell_type_y, unique(feature_id)]
    shared <- intersect(features_x, features_y)
    data.table(
      cell_type_x = cell_type_x,
      cell_type_y = cell_type_y,
      n_features_x = length(features_x),
      n_features_y = length(features_y),
      n_shared_features = length(shared),
      jaccard_index = length(shared) / length(union(features_x, features_y))
    )
  }))
}))

top_values <- rbindlist(lapply(cell_types, function(cell_type) {
  selected_cell_type <- cell_type
  selected <- top_features[cell_type == selected_cell_type]
  if (!nrow(selected)) return(NULL)
  values <- matrix_cache[[cell_type]][[primary_space]]$values[selected$feature_id, , drop = FALSE]
  long <- melt(
    as.data.table(values, keep.rownames = "feature_id"),
    id.vars = "feature_id",
    variable.name = "sample_id",
    value.name = "reconstructed_channel_score"
  )
  long[, cell_type := cell_type]
  merge(
    long,
    selected[, .(
      cell_type, feature_id, genomic_bin, chrom, start, end, channel,
      rank_within_cell_type, estimate, methylation_direction_estimate,
      methylation_direction, p_value, fdr_cell_type, fdr_global
    )],
    by = c("cell_type", "feature_id"),
    all.x = TRUE
  )
}))
top_values <- merge(top_values, sample_data, by = "sample_id", all.x = TRUE, sort = FALSE)

heatmap_n <- as.integer(settings$heatmap_features_per_direction)
heatmap_features <- results[
  analysis_set == "primary_age_sex" & term == "age_centered" &
    feature_space == primary_space & methylation_direction != "no_change"
][order(p_value), head(.SD, heatmap_n), by = .(cell_type, methylation_direction)]
heatmap_features[, rank_within_direction := seq_len(.N),
                 by = .(cell_type, methylation_direction)]

heatmap_feature_membership <- heatmap_features[, .(
  cell_types = paste(sort(unique(cell_type)), collapse = ","),
  n_cell_types = uniqueN(cell_type)
), by = feature_id][order(-n_cell_types, feature_id)]

heatmap_feature_overlap <- rbindlist(lapply(cell_types, function(cell_type_x) {
  features_x <- heatmap_features[cell_type == cell_type_x, unique(feature_id)]
  rbindlist(lapply(cell_types, function(cell_type_y) {
    features_y <- heatmap_features[cell_type == cell_type_y, unique(feature_id)]
    shared <- intersect(features_x, features_y)
    data.table(
      cell_type_x = cell_type_x,
      cell_type_y = cell_type_y,
      n_features_x = length(features_x),
      n_features_y = length(features_y),
      n_shared_features = length(shared),
      jaccard_index = length(shared) / length(union(features_x, features_y))
    )
  }))
}))

heatmap_values <- rbindlist(lapply(cell_types, function(cell_type) {
  selected_cell_type <- cell_type
  selected <- heatmap_features[cell_type == selected_cell_type]
  if (!nrow(selected)) return(NULL)
  selected_values <- matrix_cache[[cell_type]][[primary_space]]$values[
    selected$feature_id, , drop = FALSE
  ]
  long <- melt(
    as.data.table(selected_values, keep.rownames = "feature_id"),
    id.vars = "feature_id",
    variable.name = "sample_id",
    value.name = "reconstructed_channel_score"
  )
  long[, cell_type := cell_type]
  merge(
    long,
    selected[, .(
      cell_type, feature_id, genomic_bin, chrom, start, end, channel,
      methylation_direction, rank_within_direction, estimate,
      methylation_direction_estimate, p_value, fdr_cell_type, fdr_global
    )],
    by = c("cell_type", "feature_id"),
    all.x = TRUE
  )
}))
heatmap_values <- merge(
  heatmap_values, sample_data, by = "sample_id", all.x = TRUE, sort = FALSE
)

fwrite(filters, file.path(output_dir, "feature_filtering.tsv"), sep = "\t")
fwrite(results, file.path(output_dir, "reconstructed_feature_models.tsv"), sep = "\t")
fwrite(top_features, file.path(output_dir, "top_reconstructed_age_features.tsv"), sep = "\t")
fwrite(top_feature_membership, file.path(output_dir, "top_reconstructed_feature_membership.tsv"), sep = "\t")
fwrite(top_feature_overlap, file.path(output_dir, "top_reconstructed_feature_overlap.tsv"), sep = "\t")
fwrite(top_values, file.path(output_dir, "top_reconstructed_feature_values.tsv"), sep = "\t")
fwrite(heatmap_features, file.path(output_dir, "heatmap_reconstructed_features.tsv"), sep = "\t")
fwrite(heatmap_values, file.path(output_dir, "heatmap_reconstructed_feature_values.tsv"), sep = "\t")
fwrite(
  heatmap_feature_membership,
  file.path(output_dir, "heatmap_reconstructed_feature_membership.tsv"),
  sep = "\t"
)
fwrite(
  heatmap_feature_overlap,
  file.path(output_dir, "heatmap_reconstructed_feature_overlap.tsv"),
  sep = "\t"
)
write_json(
  list(
    config = normalizePath(config_path),
    n_samples = nrow(sample_data),
    cell_types = cell_types,
    feature_spaces = names(matrix_cache[[1]]),
    primary_feature_space = primary_space,
    minimum_nonzero_samples = minimum_nonzero,
    minimum_feature_sd = minimum_sd,
    top_features_per_cell_type = top_n,
    n_unique_top_features = nrow(top_feature_membership),
    n_top_features_shared_by_multiple_cell_types = sum(top_feature_membership$n_cell_types > 1L),
    heatmap_features_per_direction = heatmap_n,
    n_unique_displayed_heatmap_features = nrow(heatmap_feature_membership),
    primary_model = "direction-specific reconstructed channel score ~ centered age + sex",
    interaction_model = "direction-specific reconstructed channel score ~ centered age * sex",
    sensitivity_model = "direction-specific reconstructed channel score ~ centered age + sex + repository",
    coefficient_orientation = "estimate is on the original channel scale; methylation_direction_estimate equals estimate for meth and -estimate for hypo",
    collapsed_feature_space = "secondary sensitivity analysis only",
    stage_contrast = "late adolescence/young adult versus childhood, adjusted for sex"
  ),
  file.path(output_dir, "summary.json"),
  pretty = TRUE,
  auto_unbox = TRUE
)
capture.output(sessionInfo(), file = file.path(output_dir, "session_info.txt"))
message_time("Reconstructed trajectory analysis complete: %s", output_dir)
