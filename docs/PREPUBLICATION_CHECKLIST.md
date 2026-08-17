# Prepublication checklist

- Record the exact SpaTM commit or package version.
- Run the complete workflow from an empty `results/` directory.
- Archive `config/pipeline.yaml`, every `summary.json`, and every
  `session_info.txt` with the code release.
- Confirm that the bulk metadata contain 29 unique sample IDs and that the
  retained cache contains exactly 27 after excluding only `S-281` and `5387`.
- Archive `04_bulk/raw_cache/cache_contract.json` with the analysis outputs.
- State whether the all-channel policy, top-500 feature count, and 40%
  bulk threshold were selected after examining alternative settings.
- Describe fold-based training-reference pseudobulks as internal validation.
- Describe the external pseudobulks as donor-independent synthetic-mixture
  validation, not validation in native bulk tissue.
- Document the NDARK identifier normalization and archive both original and
  annotation-matched IDs.
- Report the external Micro topic as Micro/Endo because the source label
  combines those identities.
- Confirm that the developmental analysis contains all 27 retained samples and
  that robust compositional outlier flags were not used for automatic removal.
- Report the strong age-repository confounding and the sparse repository levels;
  present repository adjustment as a sensitivity analysis.
- Describe stage 9 as an analysis of age- and sex-associated relative
  composition, not as direct evidence of hormone effects.
- Verify and record the genome assembly of both external hormone-CpG files
  before enabling stage 12; do not use `allow_unverified_genome_builds` for the
  publication run.
- Report reconstructed profiles as inferGEx topic-normalized encoded feature
  scores rather than directly observed cell-type-specific CpG beta values.
- Confirm that exact `__meth` and `__hypo` features are the primary
  developmental-analysis and hormone-prioritization space. Report collapsed
  genomic bins only as a sensitivity analysis.
- Interpret fitted coefficients on their original channel scale. Use the
  sign-reversed `methylation_direction_estimate` only for cross-channel
  methylation gain/loss summaries.
- Confirm that every reconstructed sample passes signal-recomposition and
  stage-8 proportion-agreement checks.
- State that hormone-motif candidates were selected from developmental hits
  and that their direct bulk trajectories are targeted characterization rather
  than independent replication or evidence of measured hormone exposure.
- Deposit or document access to raw inputs without placing controlled data in
  the public code repository.
