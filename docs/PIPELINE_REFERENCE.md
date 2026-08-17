# Pipeline reference

All paths below are relative to the configured `project.results_dir`.

## 1. Reference extraction

`scripts/01_extract_reference.py`

Inputs: MCDS file and cell-label CSV from `reference.*`.

Outputs in `01_reference/raw/`:

- `counts.npz`: sparse features-by-cells bidirectional count matrix.
- `cells.tsv`: retained cell IDs, labels, signal, coverage, and active features.
- `features.tsv`: genomic coordinates, channel, and observed-cell count.
- `summary.json`: dimensions, checksums, encoding, and cell counts.

## 2. Feature selection

`scripts/02_select_features.py`

Input: stage-1 reference matrix.

Outputs in `01_reference/selected/`:

- `counts.npz`, `cells.tsv`, and `features.tsv`: aligned selected reference.
- `features_bin_only.tsv`: unique genomic bins without channel suffixes.
- `summary.json`: selected feature and channel counts.

## 3. GTM cross-validation

`scripts/03_cross_validate_gtm.R`

Input: selected reference.

Outputs in `02_training/cross_validation/`:

- `fold_assignments.tsv`: immutable cell-to-fold assignment.
- `phi_foldNN.rds`: fold-specific topic-feature distributions.
- `theta_train_foldNN.rds`: training-cell topic weights.
- `proportion_predictions.tsv`: true and inferred proportions.
- `mixture_metrics.tsv` and `cell_type_metrics.tsv`: recovery metrics.
- `summary.json`.

`scripts/03_plot_cross_validation.R` writes figures to `figures/02_training/`.

## 4. Final model

`scripts/04_train_final_gtm.R`

Outputs in `02_training/final_model/`:

- `phi.rds`: final topic-feature distributions used on bulk data.
- `training_theta.rds` and `training_ndk.rds`: fitted training state.
- `summary.json` and `session_info.txt`.

`scripts/04_extract_training_trace.py` extracts iteration-level ELBO values
from the saved training log into `convergence_trace.tsv` and records the
stopping condition in `convergence_summary.json`.
`scripts/04_plot_training_convergence.R` writes the ELBO convergence figure to
`figures/02_training/`.

## 5a. Independent external pseudobulk validation

`scripts/05_prepare_external_reference.py` reads the unseen-donor
snmC-seq/snmC-seq2 MCDS and its fine-label table. It applies the configured
age-to-donor correction for source-specific NDARK identifier discrepancies,
retains both original and annotation-matched cell IDs, and verifies that neither
cell IDs nor donors overlap the training MCDS. It aligns external CGN data to
the fixed final-model HCGN feature space and maps the fine labels to all five
model classes, including the combined Micro/Endo label as Micro. It writes to
`03_external_validation/prepared/`:

- `encoded_counts.npz`: external cells in the fixed trained feature space.
- `raw_mc.npz` and `raw_cov.npz`: raw counts for aligned 100-kb bins.
- `cells.tsv` and `excluded_cells.tsv`: retained and excluded annotations.
- `features.tsv` and `raw_features.tsv`: aligned feature metadata.
- `training_external_cell_overlap.tsv` and
  `training_external_donor_overlap.tsv`: explicit independence audits.
- `summary.json`: cell, donor, feature, normalization, and context counts.

`scripts/05_validate_external_pseudobulks.R` uses the unchanged final `phi.rds`
to test cell-type proportion estimation in 200 independently generated
pseudobulks. Its primary analysis aggregates raw external counts, applies the
same bulk-style percentile encoding used for the target cohort, and estimates
topic fractions with inferGEx. Direct aggregation of fixed single-cell features
is retained as a platform-sensitivity analysis. It writes to
`03_external_validation/results/`:

- `bulkstyle_proportion_values.tsv`: true and primary estimated fractions.
- `bulkstyle_proportion_metrics_by_mixture.tsv`: Pearson correlation and RMSE
  across cell types within each mixture.
- `bulkstyle_proportion_metrics_by_cell_type.tsv`: Pearson correlation, RMSE,
  and bias across mixtures for each cell type.
- Corresponding `direct_proportion_*` sensitivity-analysis tables.
- `proportion_method_summary.tsv`: median per-mixture comparison of methods.
- `feature_activation_by_dataset.tsv`: platform compatibility diagnostic.
- `infergex_alpha_by_mixture.tsv`, `summary.json`, and `session_info.txt`.

`scripts/05_plot_external_validation.R` reads only those stored results and
writes the external proportion-validation figures to
`figures/03_external_validation/`.

## 7-8. Real bulk proportion estimation

`scripts/07_prepare_bulk_counts.py` reads the site-level cytosine,
methylated-count, and total-count files. It starts from all 29 metadata rows and
excludes only `S-281` and `5387`; no brain-region filter is applied. The script
requires exactly 27 retained sample IDs in every chromosome header, aggregates
CpG counts into the 1,229 selected 100-kb bins, and writes a contract-protected
cache to `04_bulk/raw_cache/`. The cache includes `sample_inclusion.tsv`, which
records the inclusion decision for all 29 metadata samples.

`scripts/07_encode_bulk.py` converts that cache to the same bidirectional
feature representation used by the model. It writes
`04_bulk/encoded/bulk_counts.npz`, aligned feature/sample tables,
sample-specific thresholds, and a summary. Both scripts independently enforce
the expected 27-sample cohort.

`scripts/08_estimate_bulk_proportions.R` applies the fixed final phi and writes
to `04_bulk/proportions/`:

- `infergex_raw_results.rds`: raw SpaTM inferGEx assignments.
- `cell_type_proportions.rds`, plus wide and long TSV tables.
- `infergex_alpha_by_sample.tsv` and `feature_activation_by_sample.tsv`.
- `summary.json` and `session_info.txt`.

All 27 retained samples are analyzed jointly in one inferGEx call for 150
iterations. Alpha candidates 0.1, 1, and 10 are attempted cohort-wide; the
first candidate with finite gamma assignments for every sample is retained.

`scripts/08_plot_bulk_proportions.R` reads these stored outputs and writes the
sample composition and cell-type distribution figures to `figures/04_bulk/`.
This stage does not reconstruct feature profiles; the saved inferGEx results
are passed unchanged to canonical stage 10. The preserved legacy MDD scripts
remain outside the canonical workflow.

## 9. Developmental cell-type composition analysis

`scripts/09_analyze_developmental_proportions.R` reads the stored 27-sample
proportion table and bulk metadata. It performs CLR cell-type models, ILR
global permutation tests, repository-adjusted and sex-stratified sensitivity
analyses, technical-covariate checks, and robust compositional outlier
screening. It writes to `05_developmental_proportions/`:

- `analysis_sample_data.tsv`: aligned metadata, raw proportions, CLR/ILR
  coordinates, technical diagnostics, and non-exclusionary outlier flags.
- `cell_type_clr_models.tsv`: primary, interaction, and repository-adjusted
  cell-type models with HC3 standard errors and FDR values.
- `sex_stratified_age_models.tsv`: descriptive age effects within sex.
- `global_composition_permutation_tests.tsv`: five global ILR tests.
- `technical_qc_correlations.tsv`: Spearman technical-association checks.
- `summary.json` and `session_info.txt`.

`scripts/09_plot_developmental_proportions.R` reads only these stored outputs
and writes developmental trajectories, CLR age-effect estimates, CLR-PCA
ordination, and technical-QC figures to
`figures/05_developmental_proportions/`.

## 10. inferGEx feature reconstruction

`scripts/10_reconstruct_celltype_profiles.R` reuses the saved stage-8
`infergex_raw_results.rds`, encoded bulk matrix, selected cohort-level alpha
value, and final topic matrix. It does not rerun inference. Outputs in
`05_reconstruction/` are:

- `reconstructed_profiles.rds`: per-sample gamma-weighted contribution and
  topic-normalized feature matrices.
- `reconstructed_topic_fractions.rds` and TSV: reconstructed topic fractions.
- `reconstruction_qc.tsv`: contribution-recomposition diagnostics and enforced
  proportion-agreement checks. Recomposition is diagnostic because inferGEx
  gamma rows are unnormalized weights.
- `features.tsv`, `summary.json`, and `session_info.txt`.

## 11. Reconstructed developmental trajectories

`scripts/11_analyze_reconstructed_trajectories.R` uses the original
direction-specific `__meth` and `__hypo` reconstructed scores as the primary
feature space. It also constructs a collapsed methylation-oriented genomic-bin
space for sensitivity analysis only, filters low-information features, and
fits the primary age/sex, age-by-sex, repository sensitivity, and
developmental-stage models. It writes to `06_reconstructed_trajectories/`:

- `reconstructed_feature_models.tsv`: all tested coefficients and FDR values.
  The fitted `estimate` remains on the original channel scale, while
  `methylation_direction_estimate` reverses only `__hypo` coefficient signs for
  optional gain/loss interpretation.
- `feature_filtering.tsv`: feature-level retention diagnostics.
- `top_reconstructed_age_features.tsv`: top 100 primary age candidates per
  cell type.
- `top_reconstructed_feature_values.tsv`: sample-level values for plotting and
  hormone prioritization.
- `heatmap_reconstructed_features.tsv`: the 20 strongest methylation-gain and
  20 strongest methylation-loss features per cell type.
- `heatmap_reconstructed_feature_values.tsv`: sample-level channel scores and
  age, stage, and sex annotations used by the heatmaps.
- `sample_metadata_used.tsv`, `summary.json`, and `session_info.txt`.

`scripts/11_plot_reconstructed_trajectories.R` reads only those outputs and
writes the volcano and trajectory figures plus one age-ordered, annotated
gain/loss heatmap per cell type to `figures/06_reconstructed_trajectories/`.
Heatmap rows are ordered by decreasing `-log10(P)` within direction and carry
separate direction and `meth`/`hypo` channel annotations.

## 12-13. Direct-bulk validation of reconstructed developmental hits

`scripts/12_prepare_direct_bulk_validation.py` maps the top 100 exact-channel
reconstructed features per cell type to unique genomic bins and retrieves their
measured CpG methylation from the validated 27-sample bulk count cache.
`scripts/13_analyze_direct_bulk_validation.R` fits continuous-age and
developmental-stage models adjusted for sex, with repository adjustment as a
sensitivity analysis. `scripts/13_plot_direct_bulk_validation.R` writes the
volcano, stage trajectory, and cell-type recovery figures. Outputs are stored
under `07_direct_bulk_validation/` and `figures/07_direct_bulk_validation/`.

## 14-15. Hormone-motif validation in direct bulk methylation

`scripts/14_prepare_hormone_motif_validation.py` first enforces genome-build
compatibility. It maps the top exact direction-specific reconstructed features
to genomic regions, scans those regions for configured receptor motifs, and
requires the motif interval to overlap a receptor-matched external
hormone-associated DMR. Motif proximity within 500 bp of a significant
hormone-associated CpG is recorded separately as a sensitivity analysis. The
script selects same-chromosome, same-length genomic background controls that
do not overlap any selected developmental interval, supplied hormone DMR, or
configured receptor motif. Among eligible controls, sequence CpG-count
similarity is maximized, and an explicit per-pair QC table records every
exclusion check. The script then streams direct CpG methylated and total counts
for the 27 retained bulk samples and writes candidate, motif, external-CpG,
control-window, QC, and direct methylation tables to `08_hormone_validation/`.

`scripts/15_analyze_hormone_motif_validation.R` fits HC3-robust age, sex,
interaction, motif-control, and repository sensitivity models and writes
statistical tables to `08_hormone_validation/results/`.
`scripts/15_plot_hormone_motif_validation.R` reads those stored outputs and
writes candidate-support, direct-trajectory, and effect figures to
`figures/08_hormone_validation/`. It also writes one real-bulk trajectory
figure per hormone, faceted by supported cell type, and one overall trajectory
per hormone after deduplicating genomic windows shared across cell-type
annotations. Female and male candidate curves and the pooled matched-control
reference use the Gaussian-kernel smoother from the exploratory workflow. No
pairwise hormone contrasts are used in these figures. A nested single-hormone
support figure separately reports, for female- and male-derived sets, the
number of unique hormone DMRs overlapping top reconstructed bins, the subset
with any configured receptor motif, and the subset with the hormone-matched
receptor motif. The accompanying table also reports the corresponding unique
top-bin counts after collapsing duplicate cell-type annotations.
