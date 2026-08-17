#!/usr/bin/env Rscript

script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))))
source(file.path(script_dir, "lib", "gtm_utils.R"))
suppressPackageStartupMessages({
  library(ggplot2)
  library(scales)
})

config_path <- parse_config_argument("Plot hormone motif validation")
config <- read_pipeline_config(config_path)
input_dir <- result_path(config, "08_hormone_validation")
result_dir <- file.path(input_dir, "results")
output_dir <- ensure_dir(result_path(config, "figures", "08_hormone_validation"))

values <- fread(file.path(input_dir, "direct_motif_group_methylation_by_sample.tsv"))
window_values <- fread(file.path(input_dir, "direct_motif_window_methylation_by_sample.tsv"))
reconstructed_values <- fread(file.path(input_dir, "reconstructed_hormone_candidate_values_by_sample.tsv"))
models <- fread(file.path(result_dir, "hormone_motif_trajectory_models.tsv"))
reconstructed_models <- fread(file.path(result_dir, "reconstructed_hormone_candidate_models.tsv"))
support <- fread(file.path(result_dir, "candidate_support_summary.tsv"))
single_hormone_support <- fread(file.path(
  result_dir, "single_hormone_dmr_motif_support.tsv"
))
hormone_trajectory_values <- fread(file.path(
  result_dir, "hormone_specific_real_bulk_trajectory_values.tsv"
))
hormone_general_trajectory_values <- fread(file.path(
  result_dir, "hormone_general_real_bulk_trajectory_values.tsv"
))
cell_types <- CELL_TYPE_DISPLAY_ORDER
primary_fdr <- as.numeric(config$hormone$primary_fdr)
fdr_label <- sprintf("BH FDR < %.2g", primary_fdr)

hormone_names <- as.character(unlist(config$hormone$hormones))
support_row_order <- c(
  paste("Female-derived", hormone_names, sep = ": "),
  paste("Male-derived", hormone_names, sep = ": ")
)
single_hormone_support[, row_label := paste(
  fifelse(source_sex == "F", "Female-derived", "Male-derived"),
  hormone,
  sep = ": "
)]
single_hormone_support[, row_label := factor(
  row_label, levels = rev(support_row_order)
)]
single_hormone_support[, matched_label := sprintf(
  "%d/%d matched",
  n_hormone_matched_motif_dmrs,
  n_dmrs_overlapping_reconstructed_bins
)]
single_hormone_support_plot <- ggplot(single_hormone_support, aes(y = row_label)) +
  geom_col(
    aes(
      x = n_dmrs_overlapping_reconstructed_bins,
      fill = "DMRs overlapping top hits"
    ),
    width = 0.68, color = "#AEB4B8", linewidth = 0.35
  ) +
  geom_col(
    aes(
      x = n_any_motif_dmrs,
      fill = "With any receptor motif"
    ),
    width = 0.68
  ) +
  geom_col(
    aes(
      x = n_hormone_matched_motif_dmrs,
      fill = "With hormone-matched motif"
    ),
    width = 0.68
  ) +
  geom_text(
    aes(
      x = n_dmrs_overlapping_reconstructed_bins,
      label = matched_label
    ),
    hjust = -0.12, size = 3.1, color = "grey25"
  ) +
  scale_fill_manual(
    values = c(
      "DMRs overlapping top hits" = "white",
      "With any receptor motif" = "#A9B0B5",
      "With hormone-matched motif" = "#168AAD"
    ),
    breaks = c(
      "DMRs overlapping top hits",
      "With any receptor motif",
      "With hormone-matched motif"
    ),
    name = NULL
  ) +
  scale_x_continuous(
    breaks = pretty_breaks(),
    expand = expansion(mult = c(0, 0.18))
  ) +
  labs(
    x = "Number of unique hormone-associated DMRs",
    y = NULL,
    title = "Single-hormone DMR and receptor-motif support",
    subtitle = paste(
      "Nested DMR counts within top reconstructed developmental bins;",
      "each DMR is counted once per sex and hormone"
    )
  ) +
  theme_classic(base_size = 10.5) +
  theme(
    legend.position = "top",
    legend.justification = "left",
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    plot.title = element_text(face = "bold"),
    panel.grid.major.x = element_line(color = "grey90", linewidth = 0.3)
  )

support[, cell_type := factor(cell_type, levels = cell_types)]
support_plot <- ggplot(
  support,
  aes(hormone, n_candidate_pairs, fill = cell_type)
) +
  geom_col(position = position_dodge(width = 0.78), width = 0.7) +
  facet_wrap(~receptor, scales = "free_x") +
  scale_fill_manual(values = CELL_TYPE_PALETTE, drop = FALSE) +
  labs(
    x = NULL,
    y = "Receptor-matched candidate pairs",
    fill = "Cell type",
    title = "External hormone-DMR and receptor-motif support"
  ) +
  theme_classic(base_size = 10) +
  theme(
    axis.text.x = element_text(angle = 40, hjust = 1),
    strip.background = element_rect(fill = "grey94", color = NA),
    strip.text = element_text(face = "bold"),
    legend.position = "top",
    plot.title = element_text(face = "bold")
  )

values[, `:=`(
  cell_type = factor(cell_type, levels = cell_types),
  sex = factor(sex, levels = c("F", "M")),
  region_class = factor(region_class, levels = c("motif", "control"))
)]
trajectory_plot <- ggplot(
  values,
  aes(age, methylation, color = cell_type)
) +
  geom_point(aes(shape = sex), size = 1.4, alpha = 0.55) +
  geom_smooth(
    aes(linetype = interaction(sex, region_class)),
    method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.75
  ) +
  facet_grid(cell_type ~ receptor + hormone, scales = "free_y") +
  scale_color_manual(values = CELL_TYPE_PALETTE, guide = "none", drop = FALSE) +
  scale_shape_manual(
    values = c(F = 16, M = 17), breaks = c("F", "M"),
    labels = c(F = "Female", M = "Male")
  ) +
  scale_linetype_manual(
    values = c("F.motif" = "solid", "M.motif" = "dashed", "F.control" = "dotdash", "M.control" = "dotted"),
    labels = c("Female motif", "Male motif", "Female control", "Male control")
  ) +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  labs(
    x = "Age (years)",
    y = "Direct real-bulk CpG methylation",
    shape = "Sex",
    linetype = NULL,
    title = "Motif-centered methylation trajectories"
  ) +
  theme_classic(base_size = 8) +
  theme(
    strip.background = element_rect(fill = "grey94", color = NA),
    strip.text = element_text(size = 6.5),
    legend.position = "top",
    plot.title = element_text(face = "bold")
  )

stage_levels <- c(
  "childhood", "mid_adolescence", "late_adolescence_young_adult"
)
stage_colors <- c(
  "childhood" = "#4DAF4A",
  "mid_adolescence" = "#FF8C00",
  "late_adolescence_young_adult" = "#984EA3"
)
stage_labels <- c(
  "childhood" = "Childhood",
  "mid_adolescence" = "Mid-adolescence",
  "late_adolescence_young_adult" = "Late adolescence / young adulthood"
)
candidate_limit <- as.integer(config$hormone$maximum_trajectory_candidates_per_group)
selected_pairs <- models[
  analysis_set == "candidate_direct_age_by_sex" & term == "age_centered"
][order(p_value), head(.SD, candidate_limit), by = .(cell_type, receptor, hormone)]

bulk_candidates <- merge(
  window_values[region_class == "motif" & pair_id %in% selected_pairs$pair_id],
  selected_pairs[, .(pair_id, direct_age_p = p_value, direct_age_fdr = fdr)],
  by = "pair_id", all.x = TRUE
)
bulk_candidates[, `:=`(
  developmental_stage = factor(developmental_stage, levels = stage_levels),
  sex = factor(sex, levels = c("F", "M")),
  panel_label = sprintf(
    "%s | %s / %s\n%s:%d-%d | P=%.2g",
    cell_type, receptor, hormone, chrom, start, end, direct_age_p
  )
)]
bulk_panel_order <- unique(bulk_candidates[order(direct_age_p), panel_label])
bulk_candidates[, panel_label := factor(panel_label, levels = bulk_panel_order)]
bulk_candidate_plot <- ggplot(
  bulk_candidates,
  aes(developmental_stage, methylation, fill = developmental_stage)
) +
  geom_boxplot(width = 0.62, outlier.shape = NA, color = "grey25", linewidth = 0.35) +
  geom_point(
    aes(shape = sex),
    position = position_jitterdodge(jitter.width = 0.13, dodge.width = 0.62),
    size = 1.5, alpha = 0.82, color = "grey20"
  ) +
  facet_wrap(~panel_label, scales = "free_y", ncol = 5) +
  scale_fill_manual(values = stage_colors, guide = "none", drop = FALSE) +
  scale_shape_manual(
    values = c(F = 16, M = 17), breaks = c("F", "M"),
    labels = c(F = "Female", M = "Male")
  ) +
  scale_x_discrete(labels = stage_labels) +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  labs(
    x = NULL, y = "Direct real-bulk CpG methylation", shape = "Sex",
    title = "Real-bulk trajectories at prioritized hormone-motif regions",
    subtitle = sprintf("Up to %d top direct-age candidates per cell type, receptor, and hormone", candidate_limit)
  ) +
  theme_classic(base_size = 8.5) +
  theme(
    axis.text.x = element_text(angle = 42, hjust = 1, size = 6.2),
    strip.background = element_rect(fill = "grey94", color = NA),
    strip.text = element_text(size = 6.3),
    legend.position = "top",
    plot.title = element_text(face = "bold")
  )

cell_candidates <- reconstructed_values[pair_id %in% selected_pairs$pair_id]
cell_candidates <- merge(
  cell_candidates,
  selected_pairs[, .(pair_id, direct_age_p = p_value)],
  by = "pair_id", all.x = TRUE
)
cell_candidates[, `:=`(
  developmental_stage = factor(developmental_stage, levels = stage_levels),
  sex = factor(sex, levels = c("F", "M")),
  panel_label = sprintf(
    "%s | %s / %s\n%s | %s",
    cell_type, receptor, hormone, feature_id, tools::toTitleCase(channel)
  )
)]
cell_panel_order <- unique(cell_candidates[order(direct_age_p), panel_label])
cell_candidates[, panel_label := factor(panel_label, levels = cell_panel_order)]
cell_candidates <- unique(cell_candidates, by = c("panel_label", "sample_id"))
cell_candidate_plot <- ggplot(
  cell_candidates,
  aes(developmental_stage, reconstructed_channel_score, fill = developmental_stage)
) +
  geom_boxplot(width = 0.62, outlier.shape = NA, color = "grey25", linewidth = 0.35) +
  geom_point(
    aes(shape = sex),
    position = position_jitterdodge(jitter.width = 0.13, dodge.width = 0.62),
    size = 1.5, alpha = 0.82, color = "grey20"
  ) +
  facet_wrap(~panel_label, scales = "free_y", ncol = 5) +
  scale_fill_manual(values = stage_colors, guide = "none", drop = FALSE) +
  scale_shape_manual(
    values = c(F = 16, M = 17), breaks = c("F", "M"),
    labels = c(F = "Female", M = "Male")
  ) +
  scale_x_discrete(labels = stage_labels) +
  labs(
    x = NULL, y = "inferGEx reconstructed feature score (a.u.)", shape = "Sex",
    title = "Cell-type-associated reconstructed trajectories for the same candidates",
    subtitle = "Panels show the parent 100-kb exact-channel feature; motif windows are not reconstructed at 2-kb resolution"
  ) +
  theme_classic(base_size = 8.5) +
  theme(
    axis.text.x = element_text(angle = 42, hjust = 1, size = 6.2),
    strip.background = element_rect(fill = "grey94", color = NA),
    strip.text = element_text(size = 6.3),
    legend.position = "top",
    plot.title = element_text(face = "bold")
  )

effects <- models[
  analysis_set == "motif_minus_control_age_by_sex" &
    term %in% c("age_centered", "sexF", "age_centered:sexF")
]
effects[, `:=`(
  cell_type = factor(cell_type, levels = cell_types),
  confidence_low = estimate - qt(0.975, degrees_freedom) * robust_se,
  confidence_high = estimate + qt(0.975, degrees_freedom) * robust_se,
  effect = factor(
    term,
    levels = c("age_centered", "sexF", "age_centered:sexF"),
    labels = c("Age", "Female - male", "Age by sex")
  ),
  group_label = paste(receptor, hormone, sep = " / "),
  significance = factor(
    fifelse(fdr < primary_fdr, fdr_label, "Not FDR significant"),
    levels = c("Not FDR significant", fdr_label)
  )
)]
effect_plot <- ggplot(effects, aes(group_label, estimate, color = cell_type)) +
  geom_hline(yintercept = 0, color = "grey55", linewidth = 0.35) +
  geom_errorbar(aes(ymin = confidence_low, ymax = confidence_high), width = 0, linewidth = 0.6) +
  geom_point(aes(shape = significance), size = 2.3) +
  facet_grid(effect ~ cell_type, scales = "free") +
  scale_color_manual(values = CELL_TYPE_PALETTE, guide = "none", drop = FALSE) +
  scale_shape_manual(
    values = setNames(c(16, 18), c("Not FDR significant", fdr_label)),
    name = NULL, drop = FALSE
  ) +
  labs(
    x = NULL,
    y = "Motif-minus-control methylation effect",
    title = "Direct methylation effects at prioritized hormone-motif regions"
  ) +
  theme_classic(base_size = 9) +
  theme(
    axis.text.x = element_text(angle = 50, hjust = 1, size = 6),
    strip.background = element_rect(fill = "grey94", color = NA),
    strip.text = element_text(face = "bold"),
    legend.position = "top",
    plot.title = element_text(face = "bold")
  )

plots <- list(
  list("single_hormone_dmr_motif_support", single_hormone_support_plot, 11, 6.5),
  list("hormone_motif_candidate_support", support_plot, 9, 5),
  list("hormone_motif_direct_trajectories", trajectory_plot, 15, 10),
  list("hormone_motif_control_effects", effect_plot, 13, 8),
  list(
    "hormone_motif_real_bulk_candidate_boxplots", bulk_candidate_plot, 15,
    max(5.5, 2.8 * ceiling(uniqueN(bulk_candidates$panel_label) / 5))
  ),
  list(
    "hormone_motif_reconstructed_candidate_boxplots", cell_candidate_plot, 15,
    max(5.5, 2.8 * ceiling(uniqueN(cell_candidates$panel_label) / 5))
  )
)
for (specification in plots) {
  ggsave(
    file.path(output_dir, paste0(specification[[1]], ".pdf")),
    specification[[2]], width = specification[[3]], height = specification[[4]]
  )
  ggsave(
    file.path(output_dir, paste0(specification[[1]], ".png")),
    specification[[2]], width = specification[[3]], height = specification[[4]],
    dpi = 320, bg = "white"
  )
}

hormone_trajectory_values[, `:=`(
  cell_type = factor(cell_type, levels = cell_types),
  sex = factor(sex, levels = c("F", "M"))
)]
hormone_general_trajectory_values[, sex := factor(sex, levels = c("F", "M"))]
hormone_colors <- c(
  "Testosterone" = "#0072B2", "DHEA" = "#6A3D9A",
  "Cortisol" = "#4D4D4D", "Estradiol" = "#CC79A7",
  "Estrone" = "#D55E00", "Progesterone" = "#009E73"
)

gaussian_kernel_curve <- function(age, value) {
  observed <- is.finite(age) & is.finite(value)
  age <- age[observed]
  value <- value[observed]
  if (length(age) < 2L) return(data.table(age = numeric(), fitted = numeric()))
  age_grid <- seq(min(age), max(age), length.out = 180L)
  bandwidth <- max(diff(range(age)) / 6, 1.25)
  fitted <- vapply(age_grid, function(grid_age) {
    weight <- exp(-0.5 * ((age - grid_age) / bandwidth)^2)
    sum(weight * value) / sum(weight)
  }, numeric(1))
  data.table(age = age_grid, fitted = fitted)
}

for (hormone_name in hormone_names) {
  hormone_data <- hormone_trajectory_values[hormone == hormone_name]
  if (!nrow(hormone_data)) next

  candidate_data <- hormone_data[region_class == "motif"]
  control_data <- hormone_data[region_class == "control"]
  candidate_data[, trajectory := factor(
    fifelse(sex == "F", "Female", "Male"),
    levels = c("Female", "Male", "Matched control")
  )]
  control_data[, trajectory := factor(
    "Matched control", levels = c("Female", "Male", "Matched control")
  )]
  candidate_smooth <- candidate_data[, gaussian_kernel_curve(
    age, mean_methylation_z
  ), by = .(cell_type, trajectory)]
  control_smooth <- control_data[, gaussian_kernel_curve(
    age, mean_methylation_z
  ), by = cell_type]
  control_smooth[, trajectory := factor(
    "Matched control", levels = c("Female", "Male", "Matched control")
  )]

  panel_data <- unique(candidate_data[, .(
    cell_type, n_candidate_windows, receptors
  )])
  panel_data <- panel_data[order(cell_type)]
  panel_labels <- setNames(
    sprintf(
      "%s\n%s; n=%d candidate windows",
      as.character(panel_data$cell_type), panel_data$receptors,
      panel_data$n_candidate_windows
    ),
    as.character(panel_data$cell_type)
  )

  hormone_plot <- ggplot(
    candidate_data,
    aes(age, mean_methylation_z, color = cell_type)
  ) +
    geom_hline(yintercept = 0, color = "grey75", linewidth = 0.35) +
    geom_point(aes(shape = sex), size = 1.35, alpha = 0.42) +
    geom_line(
      data = candidate_smooth,
      aes(
        age, fitted, color = cell_type, linetype = trajectory,
        group = interaction(cell_type, trajectory)
      ),
      inherit.aes = FALSE, linewidth = 1
    ) +
    geom_line(
      data = control_smooth,
      aes(age, fitted, linetype = trajectory, group = cell_type),
      inherit.aes = FALSE,
      color = "grey45", linewidth = 0.85
    ) +
    facet_wrap(
      ~cell_type, nrow = 1, scales = "fixed",
      labeller = as_labeller(panel_labels)
    ) +
    scale_color_manual(values = CELL_TYPE_PALETTE, guide = "none", drop = TRUE) +
    scale_shape_manual(
      values = c(F = 16, M = 17), breaks = c("F", "M"),
      labels = c(F = "Female", M = "Male"), name = "Sex"
    ) +
    scale_linetype_manual(
      values = c(
        "Female" = "solid", "Male" = "dashed",
        "Matched control" = "dotdash"
      ),
      name = NULL, drop = FALSE
    ) +
    guides(
      linetype = guide_legend(override.aes = list(color = "grey20"))
    ) +
    labs(
      x = "Age (years)",
      y = "Mean real-bulk methylation z-score",
      title = sprintf(
        "%s receptor-motif/DMR candidate trajectories", hormone_name
      ),
      subtitle = paste(
        "Observed bulk CpG methylation; candidate windows are modeled by sex",
        "and controls are pooled across sex"
      )
    ) +
    theme_classic(base_size = 10) +
    theme(
      strip.background = element_rect(fill = "grey94", color = NA),
      strip.text = element_text(face = "bold", size = 8),
      legend.position = "top",
      plot.title = element_text(face = "bold")
    )

  hormone_slug <- tolower(gsub("[^A-Za-z0-9]+", "_", hormone_name))
  output_stem <- file.path(
    output_dir, paste0("real_bulk_trajectory_", hormone_slug)
  )
  ggsave(paste0(output_stem, ".pdf"), hormone_plot, width = 15, height = 4.8)
  ggsave(
    paste0(output_stem, ".png"), hormone_plot,
    width = 15, height = 4.8, dpi = 320, bg = "white"
  )

  general_data <- hormone_general_trajectory_values[hormone == hormone_name]
  general_candidate <- general_data[region_class == "motif"]
  general_control <- general_data[region_class == "control"]
  general_candidate[, trajectory := factor(
    fifelse(sex == "F", "Female", "Male"),
    levels = c("Female", "Male", "Matched control")
  )]
  general_candidate_smooth <- general_candidate[, gaussian_kernel_curve(
    age, mean_methylation_z
  ), by = trajectory]
  general_control_smooth <- gaussian_kernel_curve(
    general_control$age, general_control$mean_methylation_z
  )
  general_control_smooth[, trajectory := factor(
    "Matched control", levels = c("Female", "Male", "Matched control")
  )]
  general_annotation <- unique(general_candidate[, .(
    n_candidate_windows, receptors
  )])[1]

  general_plot <- ggplot(general_candidate, aes(age, mean_methylation_z)) +
    geom_hline(yintercept = 0, color = "grey75", linewidth = 0.35) +
    geom_point(
      aes(shape = sex), color = hormone_colors[[hormone_name]],
      size = 1.7, alpha = 0.5
    ) +
    geom_line(
      data = general_candidate_smooth,
      aes(age, fitted, linetype = trajectory, group = trajectory),
      color = hormone_colors[[hormone_name]], linewidth = 1.15,
      inherit.aes = FALSE
    ) +
    geom_line(
      data = general_control_smooth,
      aes(age, fitted, linetype = trajectory),
      color = "grey45", linewidth = 0.9, inherit.aes = FALSE
    ) +
    scale_shape_manual(
      values = c(F = 16, M = 17), breaks = c("F", "M"),
      labels = c(F = "Female", M = "Male"), name = "Sex"
    ) +
    scale_linetype_manual(
      values = c(
        "Female" = "solid", "Male" = "dashed",
        "Matched control" = "dotdash"
      ),
      name = NULL, drop = FALSE
    ) +
    guides(
      linetype = guide_legend(override.aes = list(color = "grey20"))
    ) +
    labs(
      x = "Age (years)",
      y = "Mean real-bulk methylation z-score",
      title = sprintf("Overall %s motif/DMR candidate trajectory", hormone_name),
      subtitle = sprintf(
        "%s; %d unique selected candidate windows pooled across cell-type annotations",
        general_annotation$receptors, general_annotation$n_candidate_windows
      )
    ) +
    theme_classic(base_size = 11) +
    theme(
      legend.position = "top",
      plot.title = element_text(face = "bold")
    )

  general_output_stem <- file.path(
    output_dir, paste0("real_bulk_general_trajectory_", hormone_slug)
  )
  ggsave(
    paste0(general_output_stem, ".pdf"), general_plot,
    width = 8.2, height = 5.4
  )
  ggsave(
    paste0(general_output_stem, ".png"), general_plot,
    width = 8.2, height = 5.4, dpi = 320, bg = "white"
  )
}
message_time("Hormone motif validation figures written to %s", output_dir)
