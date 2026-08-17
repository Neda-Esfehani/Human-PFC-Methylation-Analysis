# Cell-type proportion estimation from methylation data

This repository contains the cleaned analysis used to train a guided topic model
from single-nucleus methylation data, validate cell-type proportion recovery
with internal and independent external pseudobulks, estimate cell-type
proportions in bulk methylation samples, reconstruct cell-type-associated
feature profiles, and prioritize developmental regions for hormone-receptor
motif validation in direct bulk CpG methylation.

The code is deliberately staged. This repository includes only the analysis
scripts used for the thesis workflow; figure-rendering scripts and earlier
development drafts are not included.

The complete manuscript-style Materials and Methods and Results text for the
final analysis is provided in
[MANUSCRIPT_MATERIALS_METHODS_RESULTS.md](docs/MANUSCRIPT_MATERIALS_METHODS_RESULTS.md).

## Analysis order

| Stage | Script | Main output |
|---|---|---|
| 1 | `01_extract_reference.py` | Bidirectionally encoded single-cell matrix |
| 2 | `02_select_features.py` | Cell-type-discriminative feature union |
| 3 | `03_cross_validate_gtm.R` | Held-out proportion recovery |
| 4 | `04_train_final_gtm.R`; `04_extract_training_trace.py` | Final GTM topic-feature matrix and ELBO trace |
| 5 | `05_prepare_external_reference.py`; `05_validate_external_pseudobulks.R` | Unseen-donor snmC-seq proportion validation |
| 7 | `07_prepare_bulk_counts.py`; `07_encode_bulk.py` | Real-bulk CpG count cache and bidirectional feature matrix |
| 8 | `08_estimate_bulk_proportions.R` | Real-bulk cell-type proportions |
| 10 | `10_reconstruct_celltype_profiles.R` | inferGEx gamma-based feature-by-cell-type profiles |
| 11 | `11_analyze_reconstructed_trajectories.R` | Direction-specific `__meth`/`__hypo` developmental candidates |
| 12-13 | `12_prepare_direct_bulk_validation.py`; `13_analyze_direct_bulk_validation.R` | Direct-bulk analysis of reconstructed developmental hits |
| 14-15 | `14_prepare_hormone_motif_validation.py`; `15_analyze_hormone_motif_validation.R` | Receptor-motif and external hormone-DMR validation in direct bulk methylation |

See [PIPELINE_REFERENCE.md](docs/PIPELINE_REFERENCE.md) for every input and
output contract. The manuscript-ready methods are in
[MATERIALS_AND_METHODS.md](docs/MATERIALS_AND_METHODS.md), and the fixed-model
external results are summarized in
[EXTERNAL_VALIDATION_REPORT.md](docs/EXTERNAL_VALIDATION_REPORT.md).

## Configuration

All paths, thresholds, model settings, phenotype definitions, and external
resources are declared in [pipeline.yaml](config/pipeline.yaml). No analysis
script contains a run-specific data path.

Earlier reconstruction-dependent MDD scripts, plotting scripts, and draft
workflow folders are excluded from this release.

## Running

Load an environment containing Python 3.11, R 4.5, SpaTM, and the packages in
`environment.yml`. On the current cluster, R may first need to be loaded with:

```bash
module load StdEnv/2023 r/4.5.0
```

Run an individual stage from the project root:

```bash
python3 scripts/01_extract_reference.py --config config/pipeline.yaml
Rscript scripts/03_cross_validate_gtm.R --config config/pipeline.yaml
```

On a Slurm cluster, the independent external validation can be submitted with:

```bash
sbatch scripts/05_external_validation.sbatch
```

The large raw bulk-count aggregation can be submitted separately with:

```bash
sbatch scripts/07_prepare_bulk_counts.sbatch
```

After that job succeeds, encode and estimate the proportions with:

```bash
sbatch scripts/08_bulk_proportions.sbatch
```

Run inferGEx reconstruction and reconstructed-feature testing with:

```bash
sbatch scripts/10_reconstruction_and_trajectories.sbatch
```

After confirming the genome assembly of the external hormone-CpG files and
recording it in `hormone.external_cpg_genome_build`, run motif validation with:

```bash
sbatch scripts/14_hormone_motif_validation.sbatch
```

After genome-build verification, the complete ordered workflow is:

```bash
bash scripts/run_pipeline.sh config/pipeline.yaml
```

Results are written under `results/`; source data are never copied into the
repository. Each major model stage records a JSON summary and R `sessionInfo()`.

## Interpretation boundary

The fold-based pseudobulk experiment is an internal validation using held-out
cells from the training reference. A separate external pseudobulk analysis uses
unseen-donor snmC-seq/snmC-seq2 cells and the fixed final model. Because its labels
include a combined Micro/Endo class, its Micro result is not a pure
microglia-only benchmark.
The bulk cohort has no ground-truth cell-type proportions, so its estimates are
an application of the externally validated fixed model rather than another
accuracy benchmark.
Stage 9 tests age and sex associations with relative cell-type composition.
Stages 10-11 test developmental associations in inferGEx-reconstructed encoded
feature profiles. Stages 12-13 evaluate the reconstructed hits in measured bulk
methylation from the same cohort. Stages 14-15 use external hormone-associated
DMR annotations and receptor motifs to prioritize those regions, then calculate
their CpG methylation directly from real-bulk counts. No stage measures hormone
concentrations in the 27 target specimens.
