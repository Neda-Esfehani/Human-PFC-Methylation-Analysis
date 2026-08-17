#!/usr/bin/env Rscript

script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))))
source(file.path(script_dir, "lib", "gtm_utils.R"))
suppressPackageStartupMessages({
  library(ggplot2)
  library(ggrepel)
  library(scales)
})

config_path <- parse_config_argument("Plot direct-bulk validation of reconstructed regions")
config <- read_pipeline_config(config_path)
settings <- config$direct_bulk_validation
input_dir <- result_path(config, "07_direct_bulk_validation")
result_dir <- file.path(input_dir, "results")
output_dir <- ensure_dir(result_path(config, "figures", "07_direct_bulk_validation"))

models <- fread(file.path(result_dir, "direct_bulk_region_models.tsv"))
values <- fread(file.path(input_dir, "direct_bulk_methylation_by_sample.tsv"))
recovery <- fread(file.path(result_dir, "cell_type_recovery_summary.tsv"))
primary_fdr <- as.numeric(settings$primary_fdr)
fdr_label <- sprintf("BH FDR < %.2g", primary_fdr)
primary <- models[analysis_set == "primary_age_sex"]
primary[, `:=`(
  annual_change_percentage_points = 100 * estimate,
  neg_log10_p = -log10(pmax(p_value, .Machine$double.xmin)),
  significance = factor(
    fifelse(fdr < primary_fdr, fdr_label,
      fifelse(p_value < 0.05, "Nominal P < 0.05", "Not significant")),
    levels = c("Not significant", "Nominal P < 0.05", fdr_label)
  )
)]
label_data <- primary[fdr < primary_fdr][order(p_value)]
if (nrow(label_data) > 30L) label_data <- label_data[seq_len(30L)]

significance_colors <- c(
  "Not significant" = "#B8B8B8",
  "Nominal P < 0.05" = "#6BAED6"
)
significance_colors[fdr_label] <- "#B2182B"
volcano_plot <- ggplot(primary, aes(annual_change_percentage_points, neg_log10_p)) +
  geom_hline(
    yintercept = -log10(0.05), color = "grey55",
    linewidth = 0.35, linetype = "dashed"
  ) +
  geom_vline(xintercept = 0, color = "grey55", linewidth = 0.35) +
  geom_point(aes(color = significance), size = 2.1, alpha = 0.9) +
  geom_text_repel(
    data = label_data, aes(label = genomic_bin), size = 2.25,
    box.padding = 0.3, point.padding = 0.18, min.segment.length = 0,
    max.overlaps = Inf, seed = 20260803, segment.color = "grey55",
    segment.size = 0.25
  ) +
  scale_color_manual(values = significance_colors, drop = FALSE) +
  labs(
    x = "Annual direct-bulk methylation change (percentage points)",
    y = expression(-log[10](italic(P))),
    color = NULL,
    title = "Direct-bulk validation of reconstructed developmental candidates",
    subtitle = sprintf(
      "%d coverage-qualified genomic bins; methylation ~ centered age + sex",
      nrow(primary)
    ),
    caption = paste(
      "BH correction is across the targeted candidate bins.",
      "The same bulk cohort informed reconstruction; this is a sensitivity analysis."
    )
  ) +
  theme_classic(base_size = 10) +
  theme(
    legend.position = "bottom",
    plot.title = element_text(face = "bold"),
    plot.caption = element_text(hjust = 0, color = "grey40")
  )

stage <- models[analysis_set == "developmental_stage"]
stage[, `:=`(
  stage_change_percentage_points = 100 * estimate,
  neg_log10_p = -log10(pmax(p_value, .Machine$double.xmin)),
  significance = factor(
    fifelse(fdr < primary_fdr, fdr_label,
      fifelse(p_value < 0.05, "Nominal P < 0.05", "Not significant")),
    levels = c("Not significant", "Nominal P < 0.05", fdr_label)
  )
)]
stage_label_data <- stage[fdr < primary_fdr][order(p_value)]
if (nrow(stage_label_data) > 15L) stage_label_data <- stage_label_data[seq_len(15L)]
stage_volcano_plot <- ggplot(stage, aes(stage_change_percentage_points, neg_log10_p)) +
  geom_hline(
    yintercept = -log10(0.05), color = "grey55",
    linewidth = 0.35, linetype = "dashed"
  ) +
  geom_vline(xintercept = 0, color = "grey55", linewidth = 0.35) +
  geom_point(aes(color = significance), size = 2.1, alpha = 0.9) +
  geom_text_repel(
    data = stage_label_data, aes(label = genomic_bin), size = 2.65,
    box.padding = 0.3, point.padding = 0.18, min.segment.length = 0,
    max.overlaps = Inf, seed = 20260803, segment.color = "grey55",
    segment.size = 0.25
  ) +
  scale_color_manual(values = significance_colors, drop = FALSE) +
  labs(
    x = "Late-stage minus childhood bulk methylation (percentage points)",
    y = expression(-log[10](italic(P))),
    color = NULL,
    title = "Direct-bulk developmental-stage contrast",
    subtitle = sprintf(
      "%d coverage-qualified genomic bins; methylation ~ developmental stage + sex",
      nrow(stage)
    ),
    caption = paste(
      "BH correction is across the targeted candidate bins.",
      "The same bulk cohort informed reconstruction; this is a sensitivity analysis."
    )
  ) +
  theme_classic(base_size = 10) +
  theme(
    legend.position = "bottom",
    plot.title = element_text(face = "bold"),
    plot.caption = element_text(hjust = 0, color = "grey40")
  )

maximum_panels <- as.integer(settings$maximum_boxplot_regions)
selected <- stage[fdr < primary_fdr][order(p_value)]
selection_description <- fdr_label
if (!nrow(selected)) {
  selected <- stage[p_value < 0.05][order(p_value)]
  selection_description <- sprintf(
    "nominal P < 0.05; no candidate passed %s", fdr_label
  )
}
if (!nrow(selected)) {
  selected <- stage[order(p_value)][seq_len(min(10L, .N))]
  selection_description <- "ten top-ranked candidates; none had nominal P < 0.05"
}
if (nrow(selected) > maximum_panels) selected <- selected[seq_len(maximum_panels)]

boxplot_data <- merge(
  values[genomic_bin %in% selected$genomic_bin],
  selected[, .(
    genomic_bin, stage_change_percentage_points, p_value, fdr,
    source_cell_types
  )],
  by = "genomic_bin", all.x = TRUE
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
boxplot_data[, `:=`(
  developmental_stage = factor(developmental_stage, levels = stage_levels),
  sex = factor(sex, levels = c("F", "M")),
  panel_label = sprintf(
    "%s | %s\nLate-child=%.2g pp; P=%.2g; q=%.2g",
    source_cell_types, genomic_bin, stage_change_percentage_points, p_value, fdr
  )
)]
panel_order <- unique(boxplot_data[order(p_value), panel_label])
boxplot_data[, panel_label := factor(panel_label, levels = panel_order)]
boxplot_plot <- ggplot(
  boxplot_data, aes(developmental_stage, 100 * bulk_methylation, fill = developmental_stage)
) +
  geom_boxplot(width = 0.62, outlier.shape = NA, color = "grey25", linewidth = 0.35) +
  geom_point(
    aes(shape = sex),
    position = position_jitterdodge(jitter.width = 0.13, dodge.width = 0.62),
    size = 1.55, alpha = 0.82, color = "grey20"
  ) +
  facet_wrap(~panel_label, scales = "free_y", ncol = 5) +
  scale_fill_manual(values = stage_colors, guide = "none", drop = FALSE) +
  scale_shape_manual(
    values = c(F = 16, M = 17), breaks = c("F", "M"),
    labels = c(F = "Female", M = "Male")
  ) +
  scale_x_discrete(labels = stage_labels) +
  labs(
    x = NULL, y = "Direct bulk CpG methylation (%)", shape = "Sex",
    title = "Direct-bulk developmental-stage trajectories for recovered reconstructed regions",
    subtitle = selection_description
  ) +
  theme_classic(base_size = 8.5) +
  theme(
    axis.text.x = element_text(angle = 42, hjust = 1, size = 6.3),
    strip.background = element_rect(fill = "grey94", color = NA),
    strip.text = element_text(size = 6.5),
    legend.position = "top",
    plot.title = element_text(face = "bold")
  )

recovery_long <- rbindlist(list(
  recovery[, .(
    cell_type, model = "Late stage vs childhood + sex",
    threshold = "Nominal P < 0.05", n_regions = n_direct_bulk_stage_nominal_bins
  )],
  recovery[, .(
    cell_type, model = "Late stage vs childhood + sex",
    threshold = fdr_label, n_regions = n_direct_bulk_stage_fdr_bins
  )]
))
recovery_long[, `:=`(
  cell_type = factor(cell_type, levels = CELL_TYPE_DISPLAY_ORDER),
  model = factor(model, levels = "Late stage vs childhood + sex"),
  threshold = factor(threshold, levels = c(
    "Nominal P < 0.05", fdr_label
  ))
)]
recovery_plot <- ggplot(
  recovery_long,
  aes(cell_type, n_regions, fill = cell_type, alpha = threshold)
) +
  geom_col(
    position = position_dodge(width = 0.72), width = 0.66,
    color = "grey25", linewidth = 0.25
  ) +
  geom_text(
    aes(label = n_regions),
    position = position_dodge(width = 0.72), vjust = -0.3, size = 3.1,
    show.legend = FALSE
  ) +
  facet_wrap(~model, ncol = 1) +
  scale_fill_manual(values = CELL_TYPE_PALETTE, guide = "none", drop = FALSE) +
  scale_alpha_manual(
    values = setNames(c(0.48, 1), c("Nominal P < 0.05", fdr_label)),
    name = NULL, drop = FALSE
  ) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12)), breaks = pretty_breaks()) +
  labs(
    x = NULL, y = "Unique direct-bulk regions",
    title = "Recovery of reconstructed candidates in direct bulk",
    subtitle = "A genomic bin may contribute to more than one cell-type candidate set"
  ) +
  theme_classic(base_size = 10) +
  theme(
    plot.title = element_text(face = "bold"),
    legend.position = "top",
    strip.background = element_rect(fill = "grey94", color = NA),
    strip.text = element_text(face = "bold")
  )

plots <- list(
  list("direct_bulk_age_volcano", volcano_plot, 10.5, 7.5),
  list("direct_bulk_stage_volcano", stage_volcano_plot, 13, 9),
  list("direct_bulk_recovered_region_boxplots", boxplot_plot, 15, max(5.5, 2.8 * ceiling(nrow(selected) / 5))),
  list("direct_bulk_stage_recovered_region_boxplots", boxplot_plot, 15, max(5.5, 2.8 * ceiling(nrow(selected) / 5))),
  list("direct_bulk_cell_type_recovery", recovery_plot, 8, 5.5)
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

summary_lines <- c(
  "# Direct-bulk validation of reconstructed developmental candidates",
  "",
  sprintf("- Exact reconstructed source hits: %d.", sum(recovery$n_source_hits)),
  sprintf("- Unique coverage-qualified genomic bins: %d.", nrow(primary)),
  sprintf("- Nominal age-associated bins (P < 0.05): %d.", sum(primary$p_value < 0.05)),
  sprintf("- Age-associated bins at %s: %d.", fdr_label, sum(primary$fdr < primary_fdr)),
  sprintf("- Nominal late-stage versus childhood bins (P < 0.05): %d.", sum(stage$p_value < 0.05)),
  sprintf("- Late-stage versus childhood bins at %s: %d.", fdr_label, sum(stage$fdr < primary_fdr)),
  "",
  paste(
    "Candidate bins were selected from reconstructed profiles generated from the same",
    "bulk samples. Direct-bulk recovery is therefore a targeted same-cohort sensitivity",
    "analysis, not independent replication. A direct-bulk association supports a genomic",
    "developmental signal but cannot validate the inferred cell type on its own."
  )
)
writeLines(summary_lines, file.path(result_dir, "REPORT.md"))
message_time("Direct-bulk validation figures written to %s", output_dir)
