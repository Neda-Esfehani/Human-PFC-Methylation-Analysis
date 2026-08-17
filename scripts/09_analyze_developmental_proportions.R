#!/usr/bin/env Rscript

script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))))
source(file.path(script_dir, "lib", "gtm_utils.R"))
suppressPackageStartupMessages(library(jsonlite))

config_path <- parse_config_argument("Analyze developmental variation in bulk cell-type proportions")
config <- read_pipeline_config(config_path)
settings <- config$developmental_proportions
proportion_dir <- result_path(config, "04_bulk", "proportions")
encoded_dir <- result_path(config, "04_bulk", "encoded")
raw_cache_dir <- result_path(config, "04_bulk", "raw_cache")
output_dir <- ensure_dir(result_path(config, "05_developmental_proportions"))

proportions <- fread(file.path(proportion_dir, "cell_type_proportions.tsv"))
metadata <- fread(config$bulk$sample_metadata_csv)
thresholds <- fread(file.path(encoded_dir, "sample_encoding_thresholds.tsv"))
activation <- fread(file.path(proportion_dir, "feature_activation_by_sample.tsv"))
raw_samples <- fread(file.path(raw_cache_dir, "bulk_samples.tsv"))

sample_id_column <- config$bulk$sample_id_column
if (sample_id_column != "sample_id") setnames(metadata, sample_id_column, "sample_id")
for (table in list(proportions, metadata, thresholds, activation, raw_samples)) {
  table[, sample_id := as.character(sample_id)]
}
if (anyDuplicated(metadata$sample_id) || anyDuplicated(proportions$sample_id)) {
  stop("Sample IDs must be unique in metadata and proportion tables")
}
metadata <- metadata[match(proportions$sample_id, metadata$sample_id)]
if (anyNA(metadata$sample_id)) stop("Not every deconvolved sample matched metadata")

age_column <- as.character(settings$age_column)
sex_column <- as.character(settings$sex_column)
repository_column <- as.character(settings$repository_column)
required_metadata <- c(age_column, sex_column, repository_column, "PMI", "RIN")
missing_metadata <- setdiff(required_metadata, names(metadata))
if (length(missing_metadata)) {
  stop("Metadata columns are missing: ", paste(missing_metadata, collapse = ", "))
}

cell_types <- CELL_TYPE_DISPLAY_ORDER
missing_cell_types <- setdiff(cell_types, names(proportions))
if (length(missing_cell_types)) {
  stop("Proportion table is missing cell types: ", paste(missing_cell_types, collapse = ", "))
}
composition <- as.matrix(proportions[, ..cell_types])
storage.mode(composition) <- "double"
if (any(!is.finite(composition)) || any(composition < 0)) {
  stop("Cell-type proportions must be finite and nonnegative")
}
if (any(abs(rowSums(composition) - 1) > 1e-8)) {
  stop("Cell-type proportions do not sum to one")
}

zero_replacement <- as.numeric(settings$zero_replacement)
composition[composition <= 0] <- zero_replacement
composition <- composition / rowSums(composition)
log_composition <- log(composition)
clr <- log_composition - rowMeans(log_composition)
colnames(clr) <- paste0("clr_", cell_types)

ilr_transform <- function(values) {
  log_values <- log(values)
  output <- matrix(NA_real_, nrow(values), ncol(values) - 1L)
  for (index in seq_len(ncol(values) - 1L)) {
    output[, index] <- sqrt(index / (index + 1)) * (
      rowMeans(log_values[, seq_len(index), drop = FALSE]) -
        log_values[, index + 1L]
    )
  }
  colnames(output) <- paste0("ilr_", seq_len(ncol(output)))
  output
}
ilr <- ilr_transform(composition)

analysis_data <- data.table(
  sample_id = proportions$sample_id,
  age = as.numeric(metadata[[age_column]]),
  sex = factor(metadata[[sex_column]], levels = c("M", "F")),
  repository = factor(metadata[[repository_column]])
)
if (anyNA(analysis_data[, .(age, sex, repository)])) {
  stop("Age, sex, and repository must be complete for all retained samples")
}
analysis_data[, age_centered := age - mean(age)]
analysis_data <- cbind(
  analysis_data,
  as.data.table(composition),
  as.data.table(clr),
  as.data.table(ilr)
)

diagnostics <- Reduce(
  function(left, right) merge(left, right, by = "sample_id", all.x = TRUE),
  list(
    thresholds[, .(sample_id, n_valid_bins, n_hypo_features, n_meth_features)],
    activation[, .(sample_id, active_features, active_fraction)],
    raw_samples[, .(
      sample_id,
      total_methylated_counts,
      total_coverage_counts,
      n_raw_bins_observed = n_bins_observed
    )]
  )
)
if (nrow(diagnostics) != nrow(analysis_data) || anyNA(diagnostics$sample_id)) {
  stop("Technical diagnostic tables do not align to the 27-sample cohort")
}
diagnostics <- diagnostics[match(analysis_data$sample_id, diagnostics$sample_id)]
if (!identical(analysis_data$sample_id, diagnostics$sample_id)) {
  stop("Technical diagnostic sample order differs from proportion sample order")
}
analysis_data <- cbind(
  analysis_data,
  diagnostics[, setdiff(names(diagnostics), "sample_id"), with = FALSE]
)
analysis_data[, `:=`(
  PMI = as.numeric(metadata$PMI[match(sample_id, metadata$sample_id)]),
  RIN = as.numeric(metadata$RIN[match(sample_id, metadata$sample_id)])
)]

robust_z <- vapply(seq_along(cell_types), function(index) {
  values <- clr[, index]
  scale <- mad(values, center = median(values), constant = 1.4826)
  if (!is.finite(scale) || scale <= 1e-12) return(rep(0, length(values)))
  (values - median(values)) / scale
}, numeric(nrow(clr)))
robust_z <- as.matrix(robust_z)
analysis_data[, max_absolute_clr_robust_z := apply(abs(robust_z), 1, max)]
analysis_data[, composition_outlier :=
  max_absolute_clr_robust_z > as.numeric(settings$robust_outlier_z)]

hc3_fit <- function(formula, data) {
  fit <- lm(formula, data = data)
  design <- model.matrix(fit)
  if (qr(design)$rank < ncol(design)) stop("Rank-deficient model: ", deparse(formula))
  residual <- residuals(fit)
  leverage <- hatvalues(fit)
  bread <- solve(crossprod(design))
  weighted_design <- design * as.numeric(residual / pmax(1 - leverage, 1e-8))
  covariance <- bread %*% crossprod(weighted_design) %*% bread
  estimate <- coef(fit)
  standard_error <- sqrt(pmax(diag(covariance), 0))
  statistic <- estimate / standard_error
  degrees_freedom <- df.residual(fit)
  p_value <- 2 * pt(abs(statistic), df = degrees_freedom, lower.tail = FALSE)
  data.table(
    term = names(estimate),
    estimate = as.numeric(estimate),
    robust_se = standard_error,
    t_statistic = statistic,
    p_value = p_value,
    degrees_freedom = degrees_freedom,
    n_samples = nobs(fit)
  )
}

model_specs <- list(
  primary_age_sex = "response ~ age_centered + sex",
  age_sex_interaction = "response ~ age_centered * sex",
  repository_adjusted = "response ~ age_centered + sex + repository"
)
univariate_results <- rbindlist(lapply(names(model_specs), function(analysis_set) {
  rbindlist(lapply(cell_types, function(cell_type) {
    model_data <- copy(analysis_data)
    model_data[, response := get(paste0("clr_", cell_type))]
    result <- hc3_fit(as.formula(model_specs[[analysis_set]]), model_data)
    result[, `:=`(analysis_set = analysis_set, cell_type = cell_type)]
    result
  }))
}))
univariate_results <- univariate_results[term != "(Intercept)"]
univariate_results[, fdr := p.adjust(p_value, method = "BH"),
  by = .(analysis_set, term)]
setcolorder(
  univariate_results,
  c("analysis_set", "cell_type", "term", "estimate", "robust_se",
    "t_statistic", "p_value", "fdr", "degrees_freedom", "n_samples")
)

sex_stratified <- rbindlist(lapply(levels(analysis_data$sex), function(sex_value) {
  rbindlist(lapply(cell_types, function(cell_type) {
    subset <- analysis_data[sex == sex_value]
    subset[, response := get(paste0("clr_", cell_type))]
    result <- hc3_fit(response ~ age_centered, subset)[term == "age_centered"]
    result[, `:=`(sex = sex_value, cell_type = cell_type)]
    result
  }))
}))
sex_stratified[, fdr := p.adjust(p_value, method = "BH"), by = sex]

matrix_fit <- function(response, design) {
  coefficients <- qr.solve(design, response)
  fitted <- design %*% coefficients
  response - fitted
}

permutation_term_test <- function(
    response, data, full_formula, reduced_formula, permutations, seed
) {
  full_design <- model.matrix(full_formula, data)
  reduced_design <- model.matrix(reduced_formula, data)
  if (qr(full_design)$rank < ncol(full_design) ||
      qr(reduced_design)$rank < ncol(reduced_design)) {
    stop("Rank-deficient multivariate permutation design")
  }
  reduced_residual <- matrix_fit(response, reduced_design)
  reduced_fitted <- response - reduced_residual
  full_residual <- matrix_fit(response, full_design)
  df_effect <- ncol(full_design) - ncol(reduced_design)
  df_error <- nrow(response) - ncol(full_design)
  statistic <- (
    (sum(reduced_residual^2) - sum(full_residual^2)) / df_effect
  ) / (sum(full_residual^2) / df_error)

  set.seed(seed)
  exceed <- 0L
  for (iteration in seq_len(permutations)) {
    permuted <- reduced_fitted + reduced_residual[sample.int(nrow(response)), , drop = FALSE]
    perm_reduced <- matrix_fit(permuted, reduced_design)
    perm_full <- matrix_fit(permuted, full_design)
    perm_statistic <- (
      (sum(perm_reduced^2) - sum(perm_full^2)) / df_effect
    ) / (sum(perm_full^2) / df_error)
    if (is.finite(perm_statistic) && perm_statistic >= statistic) exceed <- exceed + 1L
  }
  data.table(
    pseudo_f = statistic,
    permutation_p = (exceed + 1) / (permutations + 1),
    df_effect = df_effect,
    df_error = df_error,
    permutations = permutations
  )
}

permutations <- as.integer(settings$permutations)
global_specs <- list(
  list("primary_age", ~ age_centered + sex, ~ sex),
  list("primary_sex", ~ age_centered + sex, ~ age_centered),
  list("age_by_sex_interaction", ~ age_centered * sex, ~ age_centered + sex),
  list(
    "repository_adjusted_age",
    ~ age_centered + sex + repository,
    ~ sex + repository
  ),
  list("repository", ~ age_centered + sex + repository, ~ age_centered + sex)
)
global_results <- rbindlist(lapply(seq_along(global_specs), function(index) {
  specification <- global_specs[[index]]
  result <- permutation_term_test(
    ilr,
    analysis_data,
    specification[[2]],
    specification[[3]],
    permutations,
    as.integer(settings$seed) + index
  )
  result[, test := specification[[1]]]
  result
}))
setcolorder(global_results, c("test", setdiff(names(global_results), "test")))

technical_metrics <- c(
  "total_coverage_counts", "n_valid_bins", "active_features",
  "active_fraction", "PMI", "RIN"
)
qc_correlations <- rbindlist(lapply(technical_metrics, function(metric) {
  rbindlist(lapply(cell_types, function(cell_type) {
    x <- analysis_data[[metric]]
    y <- analysis_data[[cell_type]]
    valid <- is.finite(x) & is.finite(y)
    if (sum(valid) < 5L || length(unique(x[valid])) < 3L) {
      return(data.table(
        metric = metric, cell_type = cell_type, n = sum(valid),
        spearman_rho = NA_real_, p_value = NA_real_
      ))
    }
    test <- suppressWarnings(cor.test(x[valid], y[valid], method = "spearman", exact = FALSE))
    data.table(
      metric = metric,
      cell_type = cell_type,
      n = sum(valid),
      spearman_rho = unname(test$estimate),
      p_value = test$p.value
    )
  }))
}))
qc_correlations[, fdr := p.adjust(p_value, method = "BH"), by = metric]

sample_output_columns <- c(
  "sample_id", "age", "sex", "repository", cell_types,
  paste0("clr_", cell_types), "PMI", "RIN", "total_coverage_counts",
  "n_valid_bins", "active_features", "active_fraction",
  "max_absolute_clr_robust_z", "composition_outlier"
)
fwrite(
  analysis_data[, ..sample_output_columns],
  file.path(output_dir, "analysis_sample_data.tsv"), sep = "\t"
)
fwrite(
  univariate_results,
  file.path(output_dir, "cell_type_clr_models.tsv"), sep = "\t"
)
fwrite(
  sex_stratified,
  file.path(output_dir, "sex_stratified_age_models.tsv"), sep = "\t"
)
fwrite(
  global_results,
  file.path(output_dir, "global_composition_permutation_tests.tsv"), sep = "\t"
)
fwrite(
  qc_correlations,
  file.path(output_dir, "technical_qc_correlations.tsv"), sep = "\t"
)
write_json(
  list(
    config = normalizePath(config_path),
    n_samples = nrow(analysis_data),
    age_range = range(analysis_data$age),
    samples_by_sex = as.list(table(analysis_data$sex)),
    samples_by_repository = as.list(table(analysis_data$repository)),
    cell_types = cell_types,
    composition_transform = "centered log-ratio",
    global_transform = "isometric log-ratio",
    zero_replacement = zero_replacement,
    permutations = permutations,
    n_composition_outliers = sum(analysis_data$composition_outlier),
    primary_model = "CLR(cell-type proportion) ~ centered age + sex",
    interaction_model = "CLR(cell-type proportion) ~ centered age * sex",
    sensitivity_model = "CLR(cell-type proportion) ~ centered age + sex + repository"
  ),
  file.path(output_dir, "summary.json"),
  pretty = TRUE,
  auto_unbox = TRUE
)
capture.output(sessionInfo(), file = file.path(output_dir, "session_info.txt"))
message_time("Developmental proportion analysis complete: %s", output_dir)
