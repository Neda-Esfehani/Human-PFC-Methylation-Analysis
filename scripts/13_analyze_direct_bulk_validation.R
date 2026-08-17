#!/usr/bin/env Rscript

script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))))
source(file.path(script_dir, "lib", "gtm_utils.R"))
suppressPackageStartupMessages({
  library(jsonlite)
  library(limma)
})

config_path <- parse_config_argument("Analyze direct-bulk validation of reconstructed regions")
config <- read_pipeline_config(config_path)
settings <- config$direct_bulk_validation
input_dir <- result_path(config, "07_direct_bulk_validation")
output_dir <- ensure_dir(file.path(input_dir, "results"))

values <- fread(file.path(input_dir, "direct_bulk_methylation_by_sample.tsv"))
annotations <- fread(file.path(input_dir, "candidate_region_annotations.tsv"))
source_hits <- fread(file.path(input_dir, "source_reconstructed_hits.tsv"))
eligible <- annotations[coverage_pass == TRUE, genomic_bin]
values <- values[genomic_bin %in% eligible]

expected_samples <- as.integer(config$bulk$expected_samples_after_exclusion)
if (uniqueN(values$sample_id) != expected_samples) {
  stop("Direct-bulk validation does not contain the expected 27 samples")
}

stage_levels <- c(
  "childhood", "mid_adolescence", "late_adolescence_young_adult"
)
sample_data <- unique(values[, .(
  sample_id, age, sex, repository, developmental_stage
)])
setorder(sample_data, sample_id)
sample_data[, `:=`(
  age_centered = age - mean(age),
  sex = factor(sex, levels = c("M", "F")),
  repository = factor(repository),
  developmental_stage = factor(developmental_stage, levels = stage_levels)
)]
if (anyNA(sample_data)) stop("Direct-bulk developmental metadata is incomplete")

region_order <- sort(unique(values$genomic_bin))
matrix_table <- dcast(values, genomic_bin ~ sample_id, value.var = "bulk_methylation")
matrix_table <- matrix_table[match(region_order, genomic_bin)]
bulk_matrix <- as.matrix(matrix_table[, setdiff(names(matrix_table), "genomic_bin"), with = FALSE])
rownames(bulk_matrix) <- matrix_table$genomic_bin
bulk_matrix <- bulk_matrix[, sample_data$sample_id, drop = FALSE]
if (anyNA(bulk_matrix)) stop("Coverage-qualified direct-bulk matrix contains missing values")

fit_term <- function(matrix, design, coefficient, analysis_set) {
  fit <- eBayes(lmFit(matrix, design), trend = TRUE)
  table <- as.data.table(
    topTable(fit, coef = coefficient, number = Inf, sort.by = "none"),
    keep.rownames = "genomic_bin"
  )
  setnames(
    table,
    c("logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B"),
    c("estimate", "mean_methylation", "t_statistic", "p_value", "fdr", "lods")
  )
  table[, `:=`(analysis_set = analysis_set, term = coefficient)]
  table
}

age_design <- model.matrix(~ age_centered + sex, sample_data)
repository_design <- model.matrix(~ age_centered + sex + repository, sample_data)
stage_design <- model.matrix(~ 0 + developmental_stage + sex, sample_data)
colnames(stage_design) <- sub("^developmental_stage", "", colnames(stage_design))
stage_contrast <- makeContrasts(
  late_vs_child = late_adolescence_young_adult - childhood,
  levels = stage_design
)
stage_fit <- eBayes(
  contrasts.fit(lmFit(bulk_matrix, stage_design), stage_contrast), trend = TRUE
)
stage_table <- as.data.table(
  topTable(stage_fit, coef = "late_vs_child", number = Inf, sort.by = "none"),
  keep.rownames = "genomic_bin"
)
setnames(
  stage_table,
  c("logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B"),
  c("estimate", "mean_methylation", "t_statistic", "p_value", "fdr", "lods")
)
stage_table[, `:=`(analysis_set = "developmental_stage", term = "late_vs_child")]

models <- rbindlist(list(
  fit_term(bulk_matrix, age_design, "age_centered", "primary_age_sex"),
  fit_term(bulk_matrix, repository_design, "age_centered", "repository_adjusted_age"),
  stage_table
), use.names = TRUE)
models <- merge(models, annotations, by = "genomic_bin", all.x = TRUE, sort = FALSE)
setcolorder(models, c(
  "analysis_set", "term", "genomic_bin", "chrom", "start", "end",
  "estimate", "mean_methylation", "t_statistic", "p_value", "fdr", "lods",
  "source_cell_types", "source_channels", "n_source_hits",
  "best_reconstructed_p", "best_reconstructed_fdr"
))

primary <- models[analysis_set == "primary_age_sex"]
stage <- models[analysis_set == "developmental_stage"]
concordance <- merge(
  source_hits,
  primary[, .(
    genomic_bin, direct_bulk_age_estimate = estimate,
    direct_bulk_age_p = p_value, direct_bulk_age_fdr = fdr
  )],
  by = "genomic_bin", all.x = TRUE, sort = FALSE
)
concordance <- merge(
  concordance,
  stage[, .(
    genomic_bin, direct_bulk_stage_estimate = estimate,
    direct_bulk_stage_p = p_value, direct_bulk_stage_fdr = fdr
  )],
  by = "genomic_bin", all.x = TRUE, sort = FALSE
)
concordance[, direction_concordant :=
  sign(methylation_direction_estimate) == sign(direct_bulk_age_estimate)]
concordance[, direct_bulk_significant :=
  direct_bulk_age_fdr < as.numeric(settings$primary_fdr)]
concordance[, direct_bulk_stage_significant :=
  direct_bulk_stage_fdr < as.numeric(settings$primary_fdr)]

cell_type_recovery <- concordance[, .(
  n_source_hits = .N,
  n_unique_source_bins = uniqueN(genomic_bin),
  n_direct_bulk_fdr_bins = uniqueN(genomic_bin[direct_bulk_significant %in% TRUE]),
  n_direct_bulk_nominal_bins = uniqueN(
    genomic_bin[!is.na(direct_bulk_age_p) & direct_bulk_age_p < 0.05]
  ),
  n_direct_bulk_stage_fdr_bins = uniqueN(
    genomic_bin[direct_bulk_stage_significant %in% TRUE]
  ),
  n_direct_bulk_stage_nominal_bins = uniqueN(
    genomic_bin[!is.na(direct_bulk_stage_p) & direct_bulk_stage_p < 0.05]
  ),
  n_concordant_source_hits = sum(direction_concordant, na.rm = TRUE),
  n_concordant_fdr_source_hits = sum(direction_concordant & direct_bulk_significant, na.rm = TRUE)
), by = cell_type]
cell_type_recovery[, source_hit_concordance_rate :=
  n_concordant_source_hits / n_source_hits]

fwrite(models, file.path(output_dir, "direct_bulk_region_models.tsv"), sep = "\t")
fwrite(concordance, file.path(output_dir, "source_hit_direction_concordance.tsv"), sep = "\t")
fwrite(cell_type_recovery, file.path(output_dir, "cell_type_recovery_summary.tsv"), sep = "\t")
write_json(
  list(
    config = normalizePath(config_path),
    n_samples = nrow(sample_data),
    n_source_exact_features = nrow(source_hits),
    n_unique_candidate_bins = nrow(annotations),
    n_coverage_qualified_bins = length(eligible),
    n_primary_nominal_bins = sum(primary$p_value < 0.05),
    n_primary_fdr_bins = sum(primary$fdr < as.numeric(settings$primary_fdr)),
    n_stage_nominal_bins = sum(stage$p_value < 0.05),
    n_stage_fdr_bins = sum(stage$fdr < as.numeric(settings$primary_fdr)),
    primary_model = "direct bulk CpG methylation fraction ~ centered age + sex",
    stage_model = "direct bulk CpG methylation fraction ~ developmental stage + sex; late versus childhood contrast",
    sensitivity_model = "direct bulk CpG methylation fraction ~ centered age + sex + repository",
    multiple_testing = "Benjamini-Hochberg correction across coverage-qualified candidate genomic bins within each model",
    interpretation = paste(
      "same-cohort targeted validation/sensitivity analysis; direct bulk methylation",
      "cannot establish that a signal is cell-type specific"
    )
  ),
  file.path(output_dir, "summary.json"),
  pretty = TRUE,
  auto_unbox = TRUE
)
capture.output(sessionInfo(), file = file.path(output_dir, "session_info.txt"))
message_time("Direct-bulk validation analysis complete: %s", output_dir)
