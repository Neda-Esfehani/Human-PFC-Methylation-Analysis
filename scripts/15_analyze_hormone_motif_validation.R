#!/usr/bin/env Rscript

script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))))
source(file.path(script_dir, "lib", "gtm_utils.R"))
suppressPackageStartupMessages(library(jsonlite))

config_path <- parse_config_argument("Analyze direct bulk methylation at hormone-motif candidates")
config <- read_pipeline_config(config_path)
input_dir <- result_path(config, "08_hormone_validation")
output_dir <- ensure_dir(result_path(config, "08_hormone_validation", "results"))

values <- fread(file.path(input_dir, "direct_motif_group_methylation_by_sample.tsv"))
window_values <- fread(file.path(input_dir, "direct_motif_window_methylation_by_sample.tsv"))
reconstructed_values <- fread(file.path(input_dir, "reconstructed_hormone_candidate_values_by_sample.tsv"))
reconstructed_groups <- fread(file.path(input_dir, "reconstructed_hormone_group_values_by_sample.tsv"))
windows <- fread(file.path(input_dir, "motif_and_matched_control_windows.tsv"))
top_regions <- unique(
  fread(file.path(input_dir, "reconstructed_regions_tested.tsv"))[
    , .(genomic_bin, chrom, start, end)
  ],
  by = "genomic_bin"
)
all_motif_hits <- fread(file.path(input_dir, "receptor_motif_hits.tsv"))
external_hormone_dmrs <- fread(file.path(
  input_dir, "external_significant_hormone_cpgs_long.tsv"
))
matched_motif_dmrs <- fread(file.path(input_dir, "motif_hormone_dmr_overlaps.tsv"))
required <- c(
  "cell_type", "receptor", "hormone", "region_class", "sample_id",
  "sex", "age", "repository", "methylation"
)
if (length(setdiff(required, names(values)))) {
  stop("Direct methylation table is incomplete")
}
if (uniqueN(values$sample_id) != as.integer(config$bulk$expected_samples_after_exclusion)) {
  stop("Hormone validation does not contain the expected 27 bulk samples")
}

values[, `:=`(
  sex = factor(sex, levels = c("M", "F")),
  repository = factor(repository),
  age_centered = age - mean(age)
)]
window_values[, `:=`(
  sex = factor(sex, levels = c("M", "F")),
  repository = factor(repository),
  age_centered = age - mean(age)
)]
reconstructed_values[, `:=`(
  sex = factor(sex, levels = c("M", "F")),
  repository = factor(repository),
  age_centered = age - mean(age)
)]
reconstructed_groups[, `:=`(
  sex = factor(sex, levels = c("M", "F")),
  repository = factor(repository),
  age_centered = age - mean(age)
)]

hc3_fit <- function(formula, data) {
  fit <- lm(formula, data = data, na.action = na.omit)
  design <- model.matrix(fit)
  if (nobs(fit) < ncol(design) + 3L || qr(design)$rank < ncol(design)) return(NULL)
  residual <- residuals(fit)
  leverage <- hatvalues(fit)
  bread <- solve(crossprod(design))
  weighted <- design * as.numeric(residual / pmax(1 - leverage, 1e-8))
  covariance <- bread %*% crossprod(weighted) %*% bread
  estimate <- coef(fit)
  standard_error <- sqrt(pmax(diag(covariance), 0))
  statistic <- estimate / standard_error
  degrees_freedom <- df.residual(fit)
  data.table(
    term = names(estimate),
    estimate = as.numeric(estimate),
    robust_se = standard_error,
    t_statistic = statistic,
    p_value = 2 * pt(abs(statistic), df = degrees_freedom, lower.tail = FALSE),
    degrees_freedom = degrees_freedom,
    n_samples = nobs(fit)
  )
}

group_columns <- c("cell_type", "receptor", "hormone")
motif_models <- values[region_class == "motif", {
  model_data <- .SD
  primary <- hc3_fit(methylation ~ age_centered * sex, model_data)
  sensitivity <- hc3_fit(methylation ~ age_centered + sex + repository, model_data)
  if (!is.null(primary)) primary[, analysis_set := "motif_age_by_sex"]
  if (!is.null(sensitivity)) sensitivity[, analysis_set := "motif_repository_adjusted"]
  rbindlist(list(primary, sensitivity), use.names = TRUE, fill = TRUE)
}, by = group_columns]

wide <- dcast(
  values,
  cell_type + receptor + hormone + sample_id + sex + age + repository ~ region_class,
  value.var = "methylation"
)
wide[, `:=`(
  age_centered = age - mean(age),
  motif_minus_control = motif - control,
  sex = factor(sex, levels = c("M", "F")),
  repository = factor(repository)
)]
contrast_models <- wide[, {
  primary <- hc3_fit(motif_minus_control ~ age_centered * sex, .SD)
  sensitivity <- hc3_fit(motif_minus_control ~ age_centered + sex + repository, .SD)
  if (!is.null(primary)) primary[, analysis_set := "motif_minus_control_age_by_sex"]
  if (!is.null(sensitivity)) sensitivity[, analysis_set := "motif_minus_control_repository_adjusted"]
  rbindlist(list(primary, sensitivity), use.names = TRUE, fill = TRUE)
}, by = group_columns]

candidate_models <- window_values[region_class == "motif", {
  primary <- hc3_fit(methylation ~ age_centered * sex, .SD)
  sensitivity <- hc3_fit(methylation ~ age_centered + sex + repository, .SD)
  if (!is.null(primary)) primary[, analysis_set := "candidate_direct_age_by_sex"]
  if (!is.null(sensitivity)) sensitivity[, analysis_set := "candidate_direct_repository_adjusted"]
  rbindlist(list(primary, sensitivity), use.names = TRUE, fill = TRUE)
}, by = .(
  pair_id, cell_type, feature_id, genomic_bin, channel, receptor, hormone,
  chrom, start, end, motif_start, motif_end, external_dmr_ids, source_sexes
)]

models <- rbindlist(
  list(motif_models, contrast_models, candidate_models),
  use.names = TRUE, fill = TRUE
)
models <- models[term != "(Intercept)"]
models[, fdr := p.adjust(p_value, method = "BH"), by = .(analysis_set, term)]
setcolorder(models, c(
  "analysis_set", "cell_type", "receptor", "hormone", "term", "estimate",
  "robust_se", "t_statistic", "p_value", "fdr", "degrees_freedom", "n_samples"
))

unique_reconstructed <- unique(reconstructed_values, by = c(
  "cell_type", "feature_id", "receptor", "hormone", "sample_id"
))
reconstructed_feature_models <- unique_reconstructed[, {
  primary <- hc3_fit(reconstructed_feature_z ~ age_centered * sex, .SD)
  sensitivity <- hc3_fit(reconstructed_feature_z ~ age_centered + sex + repository, .SD)
  if (!is.null(primary)) primary[, analysis_set := "reconstructed_candidate_age_by_sex"]
  if (!is.null(sensitivity)) sensitivity[, analysis_set := "reconstructed_candidate_repository_adjusted"]
  rbindlist(list(primary, sensitivity), use.names = TRUE, fill = TRUE)
}, by = .(cell_type, feature_id, genomic_bin, channel, receptor, hormone)]

reconstructed_group_models <- reconstructed_groups[, {
  primary <- hc3_fit(mean_reconstructed_feature_z ~ age_centered * sex, .SD)
  sensitivity <- hc3_fit(mean_reconstructed_feature_z ~ age_centered + sex + repository, .SD)
  if (!is.null(primary)) primary[, analysis_set := "reconstructed_group_age_by_sex"]
  if (!is.null(sensitivity)) sensitivity[, analysis_set := "reconstructed_group_repository_adjusted"]
  rbindlist(list(primary, sensitivity), use.names = TRUE, fill = TRUE)
}, by = group_columns]
reconstructed_models <- rbindlist(
  list(reconstructed_feature_models, reconstructed_group_models),
  use.names = TRUE, fill = TRUE
)
reconstructed_models <- reconstructed_models[term != "(Intercept)"]
reconstructed_models[, fdr := p.adjust(p_value, method = "BH"),
                     by = .(analysis_set, term)]

support <- unique(windows[, .(
  pair_id, cell_type, genomic_bin, receptor, hormone, region_class,
  rank_within_cell_type, p_value, fdr_cell_type
)])
support_summary <- support[region_class == "motif", .(
  n_candidate_pairs = uniqueN(pair_id),
  n_reconstructed_bins = uniqueN(genomic_bin),
  best_reconstructed_p = min(p_value, na.rm = TRUE),
  best_reconstructed_fdr = min(fdr_cell_type, na.rm = TRUE)
), by = group_columns]

# Count nested evidence using unique genomic bins. Cell-type annotations are
# deliberately collapsed so a shared reconstructed bin contributes once.
single_hormone_groups <- unique(
  external_hormone_dmrs[, .(source_sex, hormone)]
)
single_hormone_support <- rbindlist(lapply(
  seq_len(nrow(single_hormone_groups)),
  function(index) {
    source_sex_value <- single_hormone_groups$source_sex[index]
    hormone_value <- single_hormone_groups$hormone[index]
    dmrs <- unique(
      external_hormone_dmrs[
        source_sex == source_sex_value & hormone == hormone_value,
        .(chrom = chr, dmr_start, dmr_end, dmr_id)
      ],
      by = "dmr_id"
    )
    setkeyv(dmrs, c("chrom", "dmr_start", "dmr_end"))
    region_overlaps <- foverlaps(
      top_regions, dmrs,
      by.x = c("chrom", "start", "end"),
      by.y = c("chrom", "dmr_start", "dmr_end"),
      nomatch = 0L
    )
    motif_overlaps <- foverlaps(
      all_motif_hits, dmrs,
      by.x = c("chrom", "motif_start", "motif_end"),
      by.y = c("chrom", "dmr_start", "dmr_end"),
      nomatch = 0L
    )
    matched <- matched_motif_dmrs[
      source_sex == source_sex_value & hormone == hormone_value
    ]
    data.table(
      source_sex = source_sex_value,
      hormone = hormone_value,
      n_external_dmrs = uniqueN(dmrs$dmr_id),
      n_dmrs_overlapping_reconstructed_bins = uniqueN(region_overlaps$dmr_id),
      n_any_motif_dmrs = uniqueN(motif_overlaps$dmr_id),
      n_hormone_matched_motif_dmrs = uniqueN(matched$external_dmr_id),
      n_dmr_overlapping_reconstructed_bins = uniqueN(region_overlaps$genomic_bin),
      n_any_motif_reconstructed_bins = uniqueN(motif_overlaps$genomic_bin),
      n_hormone_matched_motif_reconstructed_bins = uniqueN(matched$genomic_bin),
      matched_receptors = paste(sort(unique(matched$receptor)), collapse = ", ")
    )
  }
), use.names = TRUE)
if (single_hormone_support[
  n_hormone_matched_motif_dmrs > n_any_motif_dmrs |
    n_any_motif_dmrs > n_dmrs_overlapping_reconstructed_bins |
    n_hormone_matched_motif_reconstructed_bins > n_any_motif_reconstructed_bins |
    n_any_motif_reconstructed_bins > n_dmr_overlapping_reconstructed_bins,
  .N
] > 0L) {
  stop("Single-hormone DMR/motif support counts are not properly nested")
}

# Give each 2-kb candidate or control window equal weight in the hormone-specific
# trajectory summaries by standardizing methylation within window across samples.
hormone_trajectory_windows <- copy(window_values)
hormone_trajectory_windows[, methylation_z := {
  observed <- is.finite(methylation)
  output <- rep(NA_real_, .N)
  if (sum(observed) >= 2L) {
    window_sd <- sd(methylation[observed])
    if (is.finite(window_sd) && window_sd > 0) {
      output[observed] <- (
        methylation[observed] - mean(methylation[observed])
      ) / window_sd
    }
  }
  output
}, by = .(pair_id, region_class)]

hormone_candidate_counts <- unique(
  hormone_trajectory_windows[region_class == "motif", .(
    cell_type, hormone, receptor, pair_id
  )]
)[, .(
  n_candidate_windows = uniqueN(pair_id),
  receptors = paste(sort(unique(receptor)), collapse = ", ")
), by = .(cell_type, hormone)]

hormone_trajectory_values <- hormone_trajectory_windows[, .(
  mean_methylation_z = if (all(is.na(methylation_z))) {
    NA_real_
  } else {
    mean(methylation_z, na.rm = TRUE)
  },
  n_windows_observed = sum(is.finite(methylation_z))
), by = .(
  cell_type, hormone, region_class, sample_id, sex, age, repository,
  developmental_stage
)]
hormone_trajectory_values <- merge(
  hormone_trajectory_values, hormone_candidate_counts,
  by = c("cell_type", "hormone"), all.x = TRUE, sort = FALSE
)

# Overall hormone trajectories use unique genomic windows so a window linked
# to more than one cell-type annotation is counted only once.
hormone_general_windows <- unique(
  hormone_trajectory_windows,
  by = c(
    "hormone", "region_class", "chrom", "start", "end", "sample_id"
  )
)
hormone_general_counts <- unique(
  hormone_trajectory_windows[region_class == "motif", .(
    hormone, receptor, chrom, start, end
  )]
)[, .(
  n_candidate_windows = uniqueN(paste(chrom, start, end, sep = ":")),
  receptors = paste(sort(unique(receptor)), collapse = ", ")
), by = hormone]
hormone_general_trajectory_values <- hormone_general_windows[, .(
  mean_methylation_z = if (all(is.na(methylation_z))) {
    NA_real_
  } else {
    mean(methylation_z, na.rm = TRUE)
  },
  n_windows_observed = sum(is.finite(methylation_z))
), by = .(
  hormone, region_class, sample_id, sex, age, repository,
  developmental_stage
)]
hormone_general_trajectory_values <- merge(
  hormone_general_trajectory_values, hormone_general_counts,
  by = "hormone", all.x = TRUE, sort = FALSE
)

primary_fdr <- as.numeric(config$hormone$primary_fdr)
candidate_age <- models[
  analysis_set == "candidate_direct_age_by_sex" & term == "age_centered"
]
candidate_interaction <- models[
  analysis_set == "candidate_direct_age_by_sex" & term == "age_centered:sexF"
]
control_age <- models[
  analysis_set == "motif_minus_control_age_by_sex" & term == "age_centered"
]
reconstructed_age <- reconstructed_models[
  analysis_set == "reconstructed_candidate_age_by_sex" & term == "age_centered"
]
reconstructed_age_fdr <- reconstructed_age[fdr < primary_fdr]

fwrite(models, file.path(output_dir, "hormone_motif_trajectory_models.tsv"), sep = "\t")
fwrite(
  reconstructed_models,
  file.path(output_dir, "reconstructed_hormone_candidate_models.tsv"),
  sep = "\t"
)
fwrite(wide, file.path(output_dir, "motif_control_methylation_contrasts.tsv"), sep = "\t")
fwrite(support_summary, file.path(output_dir, "candidate_support_summary.tsv"), sep = "\t")
fwrite(
  single_hormone_support,
  file.path(output_dir, "single_hormone_dmr_motif_support.tsv"),
  sep = "\t"
)
fwrite(
  hormone_trajectory_values,
  file.path(output_dir, "hormone_specific_real_bulk_trajectory_values.tsv"),
  sep = "\t"
)
fwrite(
  hormone_general_trajectory_values,
  file.path(output_dir, "hormone_general_real_bulk_trajectory_values.tsv"),
  sep = "\t"
)
write_json(
  list(
    config = normalizePath(config_path),
    n_samples = uniqueN(values$sample_id),
    n_cell_type_receptor_hormone_groups = nrow(support_summary),
    n_candidate_pairs = uniqueN(windows$pair_id),
    n_reconstructed_candidate_features = uniqueN(reconstructed_values$feature_id),
    primary_fdr = primary_fdr,
    n_candidate_direct_age_fdr = sum(candidate_age$fdr < primary_fdr, na.rm = TRUE),
    n_candidate_direct_age_by_sex_fdr = sum(
      candidate_interaction$fdr < primary_fdr, na.rm = TRUE
    ),
    n_motif_control_age_fdr = sum(control_age$fdr < primary_fdr, na.rm = TRUE),
    n_reconstructed_candidate_associations_age_fdr = nrow(reconstructed_age_fdr),
    n_unique_reconstructed_features_age_fdr = uniqueN(
      reconstructed_age_fdr[, .(cell_type, feature_id)]
    ),
    primary_model = "direct motif-window CpG methylation ~ centered age * sex",
    control_model = "motif-minus-matched-control CpG methylation ~ centered age * sex",
    control_definition = paste(
      "same-chromosome, same-length genomic background outside all selected",
      "developmental intervals, supplied hormone DMRs, and configured receptor motifs"
    ),
    reconstructed_model = "within-feature standardized reconstructed channel score ~ centered age * sex",
    sensitivity = "centered age + sex + repository",
    interpretation = "targeted characterization of externally annotated candidates; not an independent hormone-exposure test"
  ),
  file.path(output_dir, "summary.json"),
  pretty = TRUE,
  auto_unbox = TRUE
)
report_lines <- c(
  "# Hormone-receptor motif validation",
  "",
  sprintf("- Receptor-matched motif/DMR candidate-control pairs: %d.", uniqueN(windows$pair_id)),
  paste(
    "- Controls: same-chromosome, same-length genomic background windows outside all",
    "selected developmental intervals, supplied hormone DMRs, and configured receptor motifs."
  ),
  sprintf("- Cell-type/receptor/hormone candidate groups: %d.", nrow(support_summary)),
  sprintf(
    "- Candidate windows with a direct-bulk age association at BH FDR < %.2g: %d.",
    primary_fdr, sum(candidate_age$fdr < primary_fdr, na.rm = TRUE)
  ),
  sprintf(
    "- Candidate windows with a direct-bulk age-by-sex interaction at BH FDR < %.2g: %d.",
    primary_fdr, sum(candidate_interaction$fdr < primary_fdr, na.rm = TRUE)
  ),
  sprintf(
    "- Motif-minus-control groups with an age association at BH FDR < %.2g: %d.",
    primary_fdr, sum(control_age$fdr < primary_fdr, na.rm = TRUE)
  ),
  sprintf(
    "- Reconstructed candidate association records with an age association at BH FDR < %.2g: %d (%d unique cell-type features).",
    primary_fdr, nrow(reconstructed_age_fdr),
    uniqueN(reconstructed_age_fdr[, .(cell_type, feature_id)])
  ),
  "",
  paste(
    "This is targeted candidate characterization. The external DMRs were selected",
    "for hormone association, motif occurrence does not establish receptor occupancy,",
    "and hormone concentrations were not measured in the 27 target specimens."
  )
)
writeLines(report_lines, file.path(output_dir, "REPORT.md"))
capture.output(sessionInfo(), file = file.path(output_dir, "session_info.txt"))
message_time("Hormone motif trajectory analysis complete: %s", output_dir)
