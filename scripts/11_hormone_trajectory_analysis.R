#!/usr/bin/env Rscript

script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))))
source(file.path(script_dir, "lib", "gtm_utils.R"))

config_path <- parse_config_argument(
  "Summarize reconstructed trajectories for externally hormone-annotated features"
)
config <- read_pipeline_config(config_path)
hormone_dir <- result_path(config, "06_hormone")
reconstruction_dir <- result_path(config, "04_bulk", "reconstruction")
feature_map <- fread(file.path(hormone_dir, "feature_hormone_map.tsv"))
reconstruction <- readRDS(file.path(reconstruction_dir, "reconstructed_profiles.rds"))

excluded <- as.character(unlist(config$bulk$exclude_sample_ids))
reconstruction <- reconstruction[setdiff(names(reconstruction), excluded)]
sample_ids <- names(reconstruction)
metadata <- fread(config$bulk$sample_metadata_csv)
setnames(metadata, config$bulk$sample_id_column, "sample_id")
metadata[, sample_id := as.character(sample_id)]
metadata <- metadata[match(sample_ids, sample_id)]
if (anyNA(metadata$sample_id)) stop("Hormone trajectories could not match all samples")
diagnosis_column <- config$mdd$diagnosis_source_column
case_values <- as.character(unlist(config$mdd$case_values))
metadata[, diagnosis := ifelse(
  get(diagnosis_column) %in% case_values,
  config$mdd$case_label,
  config$mdd$control_label
)]

feature_names <- rownames(reconstruction[[1]]$profile)
cell_types <- colnames(reconstruction[[1]]$profile)
feature_map <- feature_map[feature %in% feature_names]
groups <- unique(feature_map[, .(source_sex, hormone)])
trajectory_rows <- list()

for (group_index in seq_len(nrow(groups))) {
  group <- groups[group_index]
  group_map <- feature_map[
    source_sex == group$source_sex & hormone == group$hormone
  ]
  for (cell_type in cell_types) {
    selected_features <- unique(group_map$feature)
    if (!length(selected_features)) next
    external_cpg_count <- unique(
      group_map[, .(genomic_bin, hormone, n_cpgs)]
    )[, sum(n_cpgs)]
    values <- sapply(selected_features, function(feature) {
      vapply(
        reconstruction,
        function(sample) sample$profile[feature, cell_type],
        numeric(1)
      )
    })
    if (is.null(dim(values))) values <- matrix(values, ncol = 1)
    channels <- ifelse(grepl("__hypo$", selected_features), -1, 1)
    standardized <- scale(values)
    standardized[!is.finite(standardized)] <- NA_real_
    standardized <- sweep(standardized, 2, channels, "*")
    mean_z <- rowMeans(standardized, na.rm = TRUE)
    mean_z[!is.finite(mean_z)] <- NA_real_
    trajectory_rows[[length(trajectory_rows) + 1L]] <- data.table(
      source_sex = group$source_sex,
      hormone = group$hormone,
      cell_type = cell_type,
      sample_id = sample_ids,
      sex = as.character(metadata$sex),
      age = metadata$age,
      diagnosis = metadata$diagnosis,
      mean_methylation_oriented_z = mean_z,
      n_features = length(selected_features),
      n_external_cpgs = external_cpg_count
    )
  }
}
trajectories <- rbindlist(trajectory_rows, use.names = TRUE, fill = TRUE)

fit_coefficient <- function(data, formula, coefficient) {
  data <- data[is.finite(mean_methylation_oriented_z)]
  if (nrow(data) < 6L) return(NULL)
  fit <- lm(formula, data = data)
  table <- summary(fit)$coefficients
  if (!coefficient %in% rownames(table)) return(NULL)
  data.table(
    coefficient = table[coefficient, "Estimate"],
    standard_error = table[coefficient, "Std. Error"],
    t_statistic = table[coefficient, "t value"],
    p_value = table[coefficient, "Pr(>|t|)"],
    n = nrow(data)
  )
}

age_results <- trajectories[sex == source_sex, {
  fit_coefficient(
    .SD,
    mean_methylation_oriented_z ~ age,
    "age"
  )
}, by = .(source_sex, hormone, cell_type, n_features)]
age_results[, fdr := p.adjust(p_value, method = "BH")]

mdd_results <- trajectories[sex == source_sex, {
  data <- copy(.SD)
  data[, diagnosis := factor(
    diagnosis, levels = c(config$mdd$control_label, config$mdd$case_label)
  )]
  if (uniqueN(data$diagnosis) < 2L) {
    NULL
  } else {
    fit_coefficient(
      data,
      mean_methylation_oriented_z ~ diagnosis + age,
      paste0("diagnosis", config$mdd$case_label)
    )
  }
}, by = .(source_sex, hormone, cell_type, n_features)]
mdd_results[, fdr := p.adjust(p_value, method = "BH")]

fwrite(trajectories, file.path(hormone_dir, "hormone_trajectory_by_sample.tsv"), sep = "\t")
fwrite(age_results, file.path(hormone_dir, "hormone_age_association.tsv"), sep = "\t")
fwrite(mdd_results, file.path(hormone_dir, "hormone_linked_mdd_association.tsv"), sep = "\t")
capture.output(sessionInfo(), file = file.path(hormone_dir, "session_info.txt"))
message_time("Hormone trajectory analysis complete: %s", hormone_dir)
