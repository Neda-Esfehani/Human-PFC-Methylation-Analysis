# Publication manifest

The canonical cleaned workflow is the numbered set of scripts located directly
under `scripts/`, together with `scripts/lib/config_utils.py`,
`scripts/lib/mcds_utils.py`, `scripts/lib/gtm_utils.R`, and
`scripts/run_pipeline.sh`.

The external validation has an optional canonical Slurm wrapper at
`scripts/05_external_validation.sbatch`.
The raw bulk-count preparation has an optional canonical Slurm wrapper at
`scripts/07_prepare_bulk_counts.sbatch`.
Bulk encoding, inference, and plotting have a canonical Slurm wrapper at
`scripts/08_bulk_proportions.sbatch`.
Developmental proportion analysis and plotting have a canonical Slurm wrapper
at `scripts/09_developmental_proportions.sbatch`.
Reconstruction and reconstructed trajectory analysis have a canonical Slurm
wrapper at `scripts/10_reconstruction_and_trajectories.sbatch`.
Direct-bulk validation has a canonical Slurm wrapper at
`scripts/12_direct_bulk_validation.sbatch`.
Hormone-motif validation has a canonical Slurm wrapper at
`scripts/14_hormone_motif_validation.sbatch`.

The earlier reconstruction, MDD, and hormone scripts in the legacy
subdirectories are retained as development provenance. They are not part of
the canonical runner or source archive. Reconstruction and focused
hormone-motif validation are instead implemented by the cleaned numbered
scripts directly under `scripts/`; MDD remains excluded.

The following directories were already present in the target folder during
construction and were preserved unchanged:

- `scripts/01_training/`
- `scripts/02_validation/`
- `scripts/03_bulk/`
- `scripts/04_reconstruction/`
- `scripts/05_mdd/`
- `scripts/06_hormone/`
- `scripts/07_plots/`
- `workflows/`

They are an earlier draft and are not called by the canonical runner. Exclude
them from the public code archive unless they are intentionally retained as
legacy provenance. The lowercase `docs/materials_and_methods.md` also belongs
to that draft. `docs/MATERIALS_AND_METHODS.md` is the detailed technical
methods reference, and `docs/MANUSCRIPT_MATERIALS_METHODS_RESULTS.md` is the
current eight-step manuscript narrative based on the final results.
