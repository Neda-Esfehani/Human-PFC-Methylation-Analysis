# Cell-type proportion estimation from methylation data

This repository contains the cleaned analysis used to train a guided topic
model from single-nucleus methylation data, validate cell-type proportion
recovery with internal and independent external pseudobulks, estimate
cell-type proportions in bulk methylation samples, reconstruct
cell-type-associated feature profiles, and prioritize developmental regions
for hormone-receptor motif validation in direct bulk CpG methylation.

The code is deliberately staged. This repository includes only the analysis
scripts used for the thesis workflow; figure-rendering scripts and earlier
development drafts are not included.

A pre-trained model that produced the validation results below is included
under `model/`. See `model/README.md` for how to load it.

## Validation results

Numbers are for the five-cell-type guided GTM in this repository, trained on
GSE130711 single-nucleus CpG methylation with 500 bidirectional features per
cell type (1,607 unique features, 4,234 training cells, two donors).

### Internal cross-validation (200 held-out mixtures across 5 folds)

- Median mixture Pearson: 0.935
- Median mixture RMSE: 0.062

Per cell type (Pearson / RMSE / bias):

| Cell type | Pearson | RMSE | Bias |
|---|---|---|---|
| Astro | 0.993 | 0.051 | −0.031 |
| Exc   | 0.996 | 0.024 | −0.002 |
| Inh   | 0.993 | 0.098 | +0.094 |
| Micro | 0.994 | 0.068 | −0.045 |
| Oligo | 0.994 | 0.046 | −0.017 |

### Independent external validation (snmC-seq / snmC-seq2, three unseen donors)

- bulkstyle median mixture Pearson: 0.912
- bulkstyle median mixture RMSE: 0.072

Per cell type (bulkstyle Pearson / RMSE):

| Cell type | Pearson | RMSE |
|---|---|---|
| Astro | 0.983 | 0.092 |
| Exc   | 0.991 | 0.040 |
| Inh   | 0.976 | 0.080 |
| Micro | 0.978 | 0.093 |
| Oligo | 0.955 | 0.059 |

## Analysis order

| Stage | Script | Main output |
|---|---|---|
| 1 | `01_extract_reference.py` | Bidirectionally encoded single-cell matrix |
| 2 | `02_select_features.py` | Cell-type-discriminative feature union |
| 3 | `03_cross_validate_gtm.R` | Held-out proportion recovery |
| 3 | `03_plot_cross_validation.R` | CV result figures |
| 4 | `04_train_final_gtm.R`; `04_extract_training_trace.py` | Final GTM topic-feature matrix and ELBO trace |
| 4 | `04_plot_training_convergence.R` | Convergence trace figure |
| 5 | `05_prepare_external_reference.py`; `05_validate_external_pseudobulks.R` | Unseen-donor snmC-seq proportion validation |
| 5 | `05_plot_external_validation.R` | External validation figures |
| 6 | `06_validate_pseudobulk_reconstruction.R`; `06_plot_pseudobulk_validation.R` | Internal pseudobulk-profile reconstruction test |
| 7 | `07_prepare_bulk_counts.py`; `07_encode_bulk.py` | Real-bulk CpG count cache and bidirectional feature matrix |
| 8 | `08_estimate_bulk_proportions.R` | Real-bulk cell-type proportions |
| 10 | `10_reconstruct_celltype_profiles.R` | inferGEx gamma-based feature-by-cell-type profiles |
| 11 | `11_analyze_reconstructed_trajectories.R` | Direction-specific `__meth`/`__hypo` developmental candidates |
| 12-13 | `12_prepare_direct_bulk_validation.py`; `13_analyze_direct_bulk_validation.R` | Direct-bulk analysis of reconstructed developmental hits |
| 14-15 | `14_prepare_hormone_motif_validation.py`; `15_analyze_hormone_motif_validation.R` | Receptor-motif and external hormone-DMR validation in direct bulk methylation |

## Reproducing on your system

1. Install dependencies from `environment.yml` (Python 3.11, R 4.5, SpaTM, and
   companion packages). On a Digital Research Alliance of Canada cluster:

   ```bash
   module load StdEnv/2023 r/4.5.0 python/3.11
   ```

2. Download the reference datasets from GEO:
   - Training: GSE130711 (single-nucleus CpG methylation, hg19 ALLC).
     Bin into a 100 kb chrom MCDS; the trained model in `model/` uses this.
   - External validation: snmC-seq / snmC-seq2 GEO release, same
     single-cell methylation pipeline, different donors.

3. Edit `config/pipeline.yaml`. The file ships with `/path/to/...`
   placeholders that must be replaced before any script will resolve its
   inputs. The important ones are:

   - `project.root` and `project.results_dir` — your working directory.
   - `reference.mcds_file`, `reference.cell_labels_csv` — the training
     reference you built in step 2.
   - `external_validation.mcds_file`, `external_validation.cell_labels_csv`
     — the independent snmC-seq pseudobulk reference.
   - `bulk.raw_*_dir`, `bulk.sample_metadata_csv` — your own bulk cohort.
   - `hormone.*` — JASPAR PWM paths, receptor peak files, external
     hormone-CpG tables, if running stages 14-15.

4. Run the pipeline from the project root:

   ```bash
   python3 scripts/01_extract_reference.py --config config/pipeline.yaml
   python3 scripts/02_select_features.py   --config config/pipeline.yaml
   Rscript  scripts/03_cross_validate_gtm.R --config config/pipeline.yaml
   Rscript  scripts/04_train_final_gtm.R    --config config/pipeline.yaml
   sbatch   scripts/05_external_validation.sbatch
   ```

   The full ordered workflow is in `scripts/run_pipeline.sh`.

Results are written under `results/`; source data are never copied into the
repository. Each major model stage records a JSON summary and R
`sessionInfo()`.

### Slurm notes

The sbatch scripts under `scripts/` request resources appropriate for an
Alliance login/compute setup. Edit the `#SBATCH --account=...` line in each
to the account you are allowed to charge.

## Pre-trained model

`model/` holds the fitted topic-feature matrix (`phi.rds`), training
proportions, convergence trace, top features per cell type, and the R
`sessionInfo()` from the fitting run. If you only want to deconvolve bulk
methylation, you can skip stages 1-4 and point your bulk-estimation script at
`model/phi.rds`. See `model/README.md` for details.

## Interpretation boundary

The fold-based pseudobulk experiment is an internal validation using held-out
cells from the training reference. A separate external pseudobulk analysis
uses unseen-donor snmC-seq/snmC-seq2 cells and the fixed final model. Because
its labels include a combined Micro/Endo class, its Micro result is not a
pure microglia-only benchmark.

The bulk cohort has no ground-truth cell-type proportions, so its estimates
are an application of the externally validated fixed model rather than
another accuracy benchmark.

Stage 9 tests age and sex associations with relative cell-type composition.
Stages 10-11 test developmental associations in inferGEx-reconstructed
encoded feature profiles. Stages 12-13 evaluate the reconstructed hits in
measured bulk methylation from the same cohort. Stages 14-15 use external
hormone-associated DMR annotations and receptor motifs to prioritize those
regions, then calculate their CpG methylation directly from real-bulk
counts. No stage measures hormone concentrations in the 27 target specimens.

## Genome build note

The training reference MCDS (`GSE130711_HCGN_HCHN_chrom100k.mcds`) is binned
on hg19 coordinates — the original ALLC release is aligned to hg19. The bulk
CpG inputs used in this project are hg38. Downstream genomic annotation
across both coordinate systems requires explicit alignment and is not
performed by this pipeline. The `reference.genome_build` field in
`config/pipeline.yaml` is set to `hg19` accordingly.
