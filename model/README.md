# Pre-trained GTM model

This directory contains the trained guided topic model that produced the
validation results reported in the main README.

## Artifacts

| File | Description |
|---|---|
| `phi.rds` | Topic-feature probability matrix (encoded features × cell types). Rows are features, columns are `Exc`, `Oligo`, `Inh`, `Astro`, `Micro`. Columns sum to 1. Load in R with `readRDS("model/phi.rds")`. |
| `training_theta.rds` | Document-topic mixture matrix on the training cells. |
| `training_ndk.rds` | Cell-by-topic sufficient-statistic counts used during fitting. |
| `summary.json` | Shape, topic order, feature/cell counts, effective features per topic, and wall time for the final-model fit. |
| `convergence_summary.json` | Terminal iteration and training-ELBO step. |
| `convergence_trace.tsv` | Per-iteration ELBO trace (useful input to `scripts/04_plot_training_convergence.R`). |
| `top30_features_per_celltype.csv` | Thirty highest-`phi` features per cell type, with encoded feature IDs and genomic bins. |
| `session_info.txt` | `sessionInfo()` from the fitting R session (package versions). |

## Model provenance

- Reference dataset: GEO GSE130711 single-nucleus CpG methylation, 4,234 cells
  from two donors (UMB5577, UMB5580), 1,607 cell-type-discriminative features
  after bidirectional encoding.
- Hyperparameters: see `config/pipeline.yaml` (`training:` block). One topic
  per cell type, balanced guidance, 100 iterations, convergence threshold
  1e-8, seed 42.
- Inference mode: single-thread (serial). An earlier parallel-inference path
  was identified as non-deterministic and is not used by the scripts in this
  repository.

## Loading the model in R

```r
phi <- readRDS("model/phi.rds")
dim(phi)                 # features x 5 cell types
head(colnames(phi))      # cell-type names
head(rownames(phi))      # encoded feature ids
colSums(phi)             # sanity: all equal to 1
```

## Reproducing the model

See the top-level `README.md`. Running `scripts/01_extract_reference.py` +
`scripts/02_select_features.py` + `scripts/04_train_final_gtm.R` with the
same reference data, cell labels, and config values reproduces this model
bit-for-bit (modulo platform-specific numerical differences).
