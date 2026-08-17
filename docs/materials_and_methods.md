# Materials and Methods

## Overview

We developed a modular GTM-decon/inferGEx workflow to infer cell-type-associated
DNA methylation profiles from bulk human brain methylation data. The workflow
used snm3C-seq single-cell methylation profiles as a reference, evaluated
deconvolution performance using held-out pseudobulk mixtures, applied the trained
reference to bulk methylation samples, reconstructed cell-type-associated
feature profiles, and tested these profiles for developmental, sex-associated,
MDD/control, and hormone-DMR overlap signals.

All analysis parameters and input paths were stored in
`config/pipeline.yaml`. Each computational stage wrote intermediate outputs to
disk and all visualization scripts read those saved outputs rather than
rerunning statistical models.

## Single-Cell Reference Construction

Single-cell methylation counts were extracted from an MCDS file containing
chromosome-level 100-kb methylation features. The extraction script
`01_extract_single_cell_methylation.py` read methylated cytosine and coverage
counts for the HCGN context, matched cells to major-class annotations, and
retained cells passing minimum methylated-count and cell-type-count filters.

For each genomic bin, methylation was encoded bidirectionally. A hypomethylated
channel was set when the methylated fraction was below the configured lower
threshold, and a methylated channel was set when the methylated fraction was
above the complementary upper threshold. Features with insufficient coverage in a
cell contributed zero to both channels. The output was a sparse
feature-by-cell count matrix with aligned `cells.tsv`, `features.tsv`, and an
extraction summary JSON file.

## Cell-Type Feature Selection

The script `02_select_celltype_features.py` selected discriminative methylation
features for each major cell type. Features were scored by cell-type specificity
and the top-ranked features were retained per cell type. The default policy used
a hybrid channel rule: excitatory neurons and microglia retained both
hypomethylated and methylated channels; astrocytes and oligodendrocytes retained
hypomethylated channels; inhibitory neurons retained methylated channels. The
selected output matrix was used for all model training and bulk inference.

## GTM Reference Training

Guided topic models were trained using SpaTM in R. During cross-validation,
`03_train_reference_cv.R` split cells into five stratified folds by cell type.
For each fold, the model was trained on four-fifths of cells and evaluated on
held-out pseudobulks constructed from the remaining cells. Pseudobulks included
natural held-out aggregates and random Dirichlet mixtures with known cell-type
composition. Topic proportions inferred from each pseudobulk were compared with
known proportions using Pearson correlation and RMSE. Fold-specific `phi`,
`theta`, true proportions, and metric tables were written to disk.

After cross-validation, `04_train_reference_full.R` trained a production GTM
reference on all retained single cells. The production model output
`phi_full.rds` defined feature probabilities for each cell-type topic and was
used for all downstream bulk inference.

## Bulk Methylation Encoding and Deconvolution

Bulk methylation counts were extracted from raw methylated-count and total-count
files using `01_extract_bulk_methylation.py`. Bulk bins were aligned to the
selected single-cell reference feature set. The script
`02_binarize_bulk_bidirectional.py` converted each bulk sample to the same
bidirectional feature representation used by the reference model. Within each
sample, hypomethylated and methylated features were selected by percentile
thresholding, subject to minimum bin coverage.

The trained `phi_full.rds` was applied to the bulk feature matrix with
`03_infer_bulk_celltype_proportions.R`. This step inferred topic proportions for
each bulk sample and wrote both raw topic-level theta estimates and aggregated
cell-type proportions.

## inferGEx Reconstruction

Cell-type-associated methylation profiles were reconstructed using
`01_reconstruct_celltype_profiles.R`. For each bulk sample, inferGEx assigned
feature-level bulk counts probabilistically across the reference cell-type
topics using the trained `phi` matrix. The resulting topic-specific feature
contributions were normalized by the inferred topic mass, producing a
feature-by-cell-type reconstructed methylation matrix for each sample.

The reconstruction step wrote the raw inferGEx allocation object
(`inferGEx_raw_result.rds`), reconstructed matrices
(`deconv_full_results.rds`), reconstructed theta estimates
(`theta_bulk_reconstructed.rds`), and a tabular cell-type proportion file
(`celltype_proportions_reconstructed.tsv`). Chromosome Y features were removed
by default before reconstruction to reduce sex-chromosome artifacts; this
behavior can be disabled with `--keep-chr-y`.

## Developmental and Sex-Associated Feature Testing

Developmental analyses used `02_test_developmental_reconstructed_features.R`.
For each reconstructed cell type, feature-level reconstructed signals were
modeled as a function of continuous age and sex:

```text
reconstructed feature signal ~ age + sex
```

Models were fitted using limma with empirical-Bayes variance moderation. Features
with too few nonzero samples or insufficient cross-sample variance were removed
before testing. The script reported age-effect results, sex-effect results,
cell-type-level FDR values, global FDR values, and the top-ranked developmental
features per cell type.

## MDD/Control Analysis

Diagnosis-associated reconstructed methylation differences were tested using
`01_test_mdd_reconstructed_features.R`. By default, samples with
`cause_of_death == "Suicide"` were labeled as putative MDD and all other samples
as controls. For each cell type and feature, the primary model was:

```text
reconstructed feature signal ~ diagnosis + age + sex
```

The diagnosis coefficient was interpreted as the adjusted case-control
difference in reconstructed methylation signal. Limma empirical-Bayes moderation
was used and P values were corrected within cell type and globally across tested
cell-type-feature pairs. The companion script
`02_test_mdd_celltype_proportions.R` tested whether inferred cell-type
proportions differed by diagnosis using the same covariates.

Because suicide is not equivalent to clinically adjudicated MDD, results from
the default labeling should be described as suicide-defined putative MDD/control
comparisons.

## Hormone-DMR and Receptor-Support Analysis

Hormone overlap analysis used the top reconstructed developmental features as
candidate cell-type-associated genomic regions. The script
`01_overlap_developmental_features_with_hormone_dmrs.py` intersected these
regions with hormone-associated DMR coordinates and summarized overlaps by cell
type, hormone, and sex. An optional follow-up script,
`02_add_receptor_peak_support.py`, intersected overlapping DMRs with receptor
peak BED files to identify candidates with external receptor-binding support.

These analyses were interpreted as genomic co-localization and prioritization.
They do not establish hormone causality, receptor occupancy, or cell-type-specific
bulk DMR methylation without independent experimental validation.

## Visualization

Plotting scripts in `scripts/07_plots` generated figures from saved result
tables only. Cross-validation diagnostics summarized pseudobulk recovery;
developmental and MDD plots summarized model coefficients and P values; hormone
plots summarized DMR overlap counts by hormone and cell type.
