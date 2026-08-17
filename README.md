# Cell-type proportion estimation from methylation data

This repository contains the cleaned analysis used to train a guided topic model
from single-nucleus methylation data, validate cell-type proportion recovery
with internal and independent external pseudobulks, estimate cell-type
proportions in bulk methylation samples, reconstruct cell-type-associated
feature profiles, and prioritize developmental regions for hormone-receptor
motif validation in direct bulk CpG methylation.

The code is deliberately staged. Statistical scripts write tables and serialized
objects; paired plotting scripts only read those outputs and create figures.
Only the root-level numbered scripts listed below are canonical. An earlier
draft already present in this directory was preserved; see
[PUBLICATION_MANIFEST.md](docs/PUBLICATION_MANIFEST.md) before packaging a
public release.

A focused, result-free description of model training, internal proportion
validation, and donor-independent external validation is provided in
[METHODS_STEPS_1_TO_3.md](docs/METHODS_STEPS_1_TO_3.md).
The complete manuscript-style Materials and Methods and Results text for the
final eight-step analysis is provided in
[MANUSCRIPT_MATERIALS_METHODS_RESULTS.md](docs/MANUSCRIPT_MATERIALS_METHODS_RESULTS.md).

## Analysis order

| Stage | Analysis script | Figure script | Main output |
|---|---|---|---|
| 1 | `01_extract_reference.py` | - | Bidirectionally encoded single-cell matrix |
| 2 | `02_select_features.py` | - | Cell-type-discriminative feature union |
| 3 | `03_cross_validate_gtm.R` | `03_plot_cross_validation.R` | Held-out proportion recovery |
| 4 | `04_train_final_gtm.R` | `04_plot_training_convergence.R` | Final GTM topic-feature matrix and ELBO trace |
| 5a | `05_prepare_external_reference.py`; `05_validate_external_pseudobulks.R` | `05_plot_external_validation.R` | Unseen-donor snmC-seq proportion validation |
| 7a | `07_prepare_bulk_counts.py` | - | CpG count cache for 27 retained bulk samples |
| 7b | `07_encode_bulk.py` | - | Real-bulk bidirectional feature matrix |
| 8 | `08_estimate_bulk_proportions.R` | `08_plot_bulk_proportions.R` | Real-bulk cell-type proportions |
| 10 | `10_reconstruct_celltype_profiles.R` | - | inferGEx gamma-based feature-by-cell-type profiles |
| 11 | `11_analyze_reconstructed_trajectories.R` | `11_plot_reconstructed_trajectories.R` | Direction-specific `__meth`/`__hypo` developmental candidates; collapsed bins are sensitivity-only |
| 12-13 | `12_prepare_direct_bulk_validation.py`; `13_analyze_direct_bulk_validation.R` | `13_plot_direct_bulk_validation.R` | Direct-bulk sensitivity analysis of reconstructed developmental hits |
| 14-15 | `14_prepare_hormone_motif_validation.py`; `15_analyze_hormone_motif_validation.R` | `15_plot_hormone_motif_validation.R` | Receptor-motif and external hormone-DMR validation in direct bulk methylation |
| 9 (supplementary branch) | `09_analyze_developmental_proportions.R` | `09_plot_developmental_proportions.R` | Age- and sex-associated compositional analyses |

See [PIPELINE_REFERENCE.md](docs/PIPELINE_REFERENCE.md) for every input and
output contract. The manuscript-ready methods are in
[MATERIALS_AND_METHODS.md](docs/MATERIALS_AND_METHODS.md), and the fixed-model
external results are summarized in
[EXTERNAL_VALIDATION_REPORT.md](docs/EXTERNAL_VALIDATION_REPORT.md).

## Configuration

All paths, thresholds, model settings, phenotype definitions, and external
resources are declared in [pipeline.yaml](config/pipeline.yaml). No analysis
script contains a run-specific data path.

Earlier reconstruction-dependent MDD and hormone scripts remain available for
provenance but are not called by the canonical runner or included in the
publication source list. The cleaned workflow includes reconstruction and a
focused hormone-motif validation branch; MDD analysis remains excluded.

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

Run inferGEx reconstruction, reconstructed-feature testing, and trajectory
figures with:

```bash
sbatch scripts/10_reconstruction_and_trajectories.sbatch
```

The developmental proportion analysis is a supplementary branch and can be
run independently with:

```bash
sbatch scripts/09_developmental_proportions.sbatch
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

Create a source-only publication archive, excluding the preserved legacy draft
and all generated results, with:

```bash
bash scripts/package_publication_release.sh
```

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
