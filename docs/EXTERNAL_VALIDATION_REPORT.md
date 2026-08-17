# Independent External Proportion Validation

## Dataset independence

The final model was trained using 4,238 raw nuclei from UMB5577 and UMB5580.
External validation instead used the
`snmC-seq_and_snmC-seq2.GEO.mcds` reference, containing 6,435 nuclei from three
unseen donors: UMB4540, NDARKD326LNK, and NDARKJ183CYT. Cell-ID and donor-ID
audits both found zero overlap with the training MCDS.

Source-specific cell-ID differences were normalized before joining the
annotation table. The NDARK donor token was assigned from the documented
age-to-donor mapping (58 years to NDARKD326LNK and 25 years to NDARKJ183CYT),
and an MCDS-only `_NA_` library token was removed. Original and normalized IDs
are retained in `prepared/cells.tsv`; 3,651 IDs required normalization.

Forty-one Outlier nuclei and one unmatched nucleus were excluded. The 6,393
retained nuclei comprised 4,024 Exc, 1,698 Inh, 259 Astro, 199 Oligo, and 213
cells labeled `NonN_Micro-Endo_TYROBP`. The latter population was retained and
mapped to the model's Micro topic. It is reported as Micro/Endo because the
source annotation does not resolve endothelial cells from microglia.

| External donor | Technology | Brain region | Retained nuclei |
|---|---|---|---:|
| UMB4540 | snmC-seq | MFG | 2,766 |
| NDARKD326LNK | snmC-seq | BA10 | 2,334 |
| NDARKJ183CYT | snmC-seq2 | BA10 | 1,293 |

The training and external MCDS files shared 30,946 hg38 100-kb bins. All 1,229
bins underlying the 1,607 trained feature rows were aligned. After the
predeclared chromosome-Y exclusion, 1,573 model features were used for
inference.

## Primary bulk-style validation

The fixed model was used without retraining or external calibration. Two
hundred pseudobulks of 500 nuclei were sampled with replacement. Composition
vectors were drawn from a symmetric Dirichlet distribution with concentration
1.0 and constrained to contain at least five nuclei from each of the five
classes. Raw methylated and coverage counts were aggregated and each
pseudobulk was encoded using the same coverage and percentile rules as the
intended real-bulk analysis before inferGEx proportion estimation.

Median Pearson correlation across cell types within each mixture was 0.828;
median per-mixture RMSE was 0.080.

| Cell type | Pearson across mixtures | RMSE | Bias |
|---|---:|---:|---:|
| Astro | 0.981 | 0.096 | +0.091 |
| Exc | 0.972 | 0.062 | +0.046 |
| Inh | 0.967 | 0.154 | -0.099 |
| Micro/Endo mapped to Micro | 0.980 | 0.087 | -0.076 |
| Oligo | 0.907 | 0.078 | +0.038 |

All 200 mixtures returned finite estimates at the first inferGEx alpha value,
0.1. Abundance changes were tracked strongly for all classes, but estimates
were not perfectly calibrated. On average, inhibitory fractions were
underestimated by 9.9 percentage points, Micro/Endo by 7.6 points, Astro
overestimated by 9.1 points, Exc by 4.6 points, and Oligo by 3.8 points. These
biases must be reported with the correlations because correlation measures
tracking, not agreement in absolute fraction.

## Platform-sensitivity analysis

Directly summing fixed-threshold single-cell features, without bulk-style
percentile normalization, produced a median per-mixture Pearson correlation of
-0.046 and median RMSE of 0.363. Its mean inhibitory estimate was 0.872,
compared with a mean true fraction of 0.223.

External nuclei activated a weighted mean of 819 retained model features per
cell, compared with 395 in the training reference. The shift was concentrated
in the methylated channel. For example, the mean methylated-feature activation
fraction was 0.775 in external Exc nuclei and 0.318 in training Exc nuclei.
Because training Inh nuclei had the strongest methylated-channel activation,
this global shift is consistent with the direct method's collapse toward the
Inh topic. This is evidence of a strong technical distribution shift, but it
does not establish its exact cause.

## Interpretation

The test supports relative cell-type proportion transfer to unseen donors when
external pseudobulks are preprocessed like the target bulk samples. It does not
show that absolute fractions are unbiased, that Micro alone is recovered, or
that performance will be identical in native bulk tissue. Donor, brain-region,
protocol, and annotation differences are jointly represented and cannot be
separated by this experiment.

## Manuscript-ready results

The fixed model was externally evaluated in 6,393 nuclei from three donors not
represented during training, including snmC-seq and snmC-seq2 data. Two hundred
synthetic pseudobulks with known five-class composition were processed with the
same percentile-based encoding intended for bulk samples. Median per-mixture
Pearson correlation was 0.828 and median RMSE was 0.080. Across-mixture
cell-type correlations ranged from 0.907 for Oligo to 0.981 for Astro. Despite
strong correlations, inhibitory and combined Micro/Endo fractions were
systematically underestimated by 0.099 and 0.076, respectively. Direct
aggregation without bulk-style percentile normalization performed poorly
(median correlation -0.046; RMSE 0.363), consistent with substantial technical
distribution shift between the training and external references.

## Figure guide

- **Primary proportion recovery:** `external_bulkstyle_true_vs_estimated`.
  Points are pseudobulks, the dashed line is identity, and panel labels report
  across-mixture Pearson correlation and RMSE.
- **Primary metric summary:**
  `external_bulkstyle_per_celltype_pearson_rmse`. Bars report cell-type Pearson
  correlation and RMSE across 200 pseudobulks.
- **Calibration:** `external_bulkstyle_bias`. Positive values indicate
  overestimation and negative values indicate underestimation.
- **Sensitivity comparison:** `external_proportion_method_comparison` and
  `external_direct_sensitivity_true_vs_estimated` compare bulk-style processing
  with direct fixed-threshold aggregation.

Machine-readable results are in `results/03_external_validation/results/`;
figures are in `results/figures/03_external_validation/`.
