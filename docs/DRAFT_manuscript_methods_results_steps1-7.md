# Superseded draft: Materials and Methods / Results (Steps 1-7)

> This document predates the final reconstruction, direct-bulk, and
> single-hormone control updates. Use
> [MANUSCRIPT_MATERIALS_METHODS_RESULTS.md](MANUSCRIPT_MATERIALS_METHODS_RESULTS.md)
> for the current eight-step manuscript text.

*Working draft written in manuscript voice. Covers the reference-model, validation, real-bulk
deconvolution, developmental-composition, and reconstructed-trajectory analyses (results
directories `01_reference` through `07_direct_bulk_validation`). Hormone-motif validation
(`08_hormone_validation`) is not yet included. Numbers were pulled directly from the
`summary.json`/`.tsv` outputs of the current run and should be re-checked if the pipeline is
re-executed before submission.*

---

## 2. Materials and Methods

### 2.1 Single-nucleus methylation reference and feature selection (Step 1)

Single-nucleus methylation data were obtained from GSE130711 and read as HCGN counts summarized
over non-overlapping 100-kb bins of the hg38 genome. Cell-type labels came from the accompanying
annotation table. A nucleus was kept if it had an assigned major cell-class label, a total encoded
signal of at least 100, and belonged to a class with at least 20 nuclei after filtering. Five
classes were analyzed: excitatory neurons (Exc), inhibitory neurons (Inh), astrocytes (Astro),
oligodendrocytes (Oligo), and microglia (Micro). This gave a reference of 4,234 nuclei (945 Exc,
670 Inh, 449 Astro, 1,439 Oligo, 731 Micro); no class was down-sampled.

For every nucleus and bin, the methylation fraction (methylated reads / covered reads) was
converted into a bidirectional binary code rather than used as a continuous value, so that the
guided topic model described below could be fit with a Bernoulli likelihood. A bin with coverage
below 3 was coded as zero in both channels. Otherwise, a "hypomethylated" indicator was set to 1 if
the fraction was below 0.40, and a "methylated" indicator was set to 1 if the fraction was above
0.60; fractions between 0.40 and 0.60 were coded as zero in both channels. Each bin could therefore
contribute two candidate feature rows, tagged `__hypo` and `__meth`. Features seen in fewer than 50
nuclei were dropped, and because more than 30,000 rows remained, the 30,000 with the largest
Bernoulli variance across nuclei were kept as a first computational screen (73.1 million non-zero
entries in total).

A second, supervised selection step then picked the features that actually separate the five cell
classes. For every feature *g* and class *k*, an enrichment score was computed as

s(g,k) = log2( (p(g,k) + 0.001) / (p(g,¬k) + 0.001) )

where p(g,k) is the fraction of class-*k* nuclei with the feature active and p(g,¬k) is the same
fraction in all other nuclei combined. Features seen in fewer than 10 nuclei overall were dropped
before ranking, and the 500 features with the largest |s(g,k)| were kept for each class (both
channels were eligible for every class). Taking the union of the five class-specific sets gave the
final model feature space: 1,607 features across 1,229 unique genomic bins. Table 1 shows how these
1,607 features split by class and channel.

**Table 1. Selected features per cell class and channel.**

| Class | Hypo | Meth | Total |
|---|---|---|---|
| Exc | 262 | 238 | 500 |
| Inh | 321 | 179 | 500 |
| Astro | 161 | 339 | 500 |
| Oligo | 147 | 353 | 500 |
| Micro | 247 | 253 | 500 |

Because the 500-per-class cutoff and the decision to allow both channels for every class were fixed
before cross-validation, they are treated here as pre-specified analysis choices rather than as
values tuned against validation performance.

### 2.2 Guided topic-model training and cross-validated proportion recovery (Step 2)

The selected feature-by-nucleus matrix was modeled with a guided topic model (GTM) implemented in
the in-house R package SpaTM (v0.5). One topic was assigned per cell class (5 topics total) and the
known class label was supplied as the guidance signal, with balanced guidance enabled so that
class-size differences did not dominate the fit. The model was trained for up to 100 iterations with
a convergence tolerance of 1e-8, a burn-in of 1 iteration, random initialization of the topic-loading
matrix, and 8 threads. Because SpaTM does not guarantee a fixed column order across runs, fitted
topics were always matched back to cell classes by name. The resulting topic-by-feature matrix,
phi (φ), is the reference profile used for every deconvolution step that follows.

Before fitting the model used for downstream bulk work, its ability to recover known cell-type
proportions was checked by cross-validation. Nuclei were split into 5 folds using stratified random
sampling within each class (seed 42). For each fold, a GTM was trained on the other four folds only,
and 40 synthetic pseudobulk mixtures (200 in total) were built from the held-out nuclei. Mixture
composition was drawn from a symmetric Dirichlet distribution (concentration 1.0), each mixture
contained 500 cells with a minimum of 5 cells per class, and cells could be resampled with
replacement. The fold-specific φ was then used to infer topic (cell-type) proportions in each
held-out mixture, and the estimates were compared against the known sampled fractions using Pearson
correlation and root-mean-squared error (RMSE), both per mixture and per cell type. Because feature
selection (Section 2.1) was performed once on the whole reference before the folds were drawn, this
cross-validation is not a fully nested procedure and may be mildly optimistic; it is still an
appropriate check of whether the *model*, as opposed to the feature list, can recover composition
from held-out cells.

After cross-validation, the final reference model was refit with the same settings using all 4,234
retained nuclei, giving the fixed φ used for every subsequent bulk and pseudobulk analysis in this
study.

### 2.3 Independent external validation on unseen donors (Step 3)

The final model was evaluated, without any retraining or recalibration, on single-nucleus
methylation data from three donors that were never part of the training reference: UMB4540 (middle
frontal gyrus, snmC-seq), NDARKD326LNK (BA10, snmC-seq), and NDARKJ183CYT (BA10, snmC-seq2). The two
training donors were UMB5577 and UMB5580. An explicit audit confirmed zero overlap in both cell IDs
and donor IDs between the training and external data. Donor tokens embedded in the two NDARK
libraries did not match the ages recorded in the specimen metadata, so these tokens were corrected
deterministically using the metadata age-to-donor mapping (58 years → NDARKD326LNK, 25 years →
NDARKJ183CYT) before matching annotations; this correction touched 3,651 cell identifiers.

Fine-grained cell labels were collapsed onto the five model classes. One label,
`NonN_Micro-Endo_TYROBP`, mixes microglial and endothelial identity; it was mapped to the Micro
class but is reported below as "Micro/Endo" to flag that this external benchmark is not a pure
microglia comparison. After excluding 41 "Outlier"-labeled nuclei and one nucleus with no matched
label, the external reference contained 6,393 nuclei (4,024 Exc, 1,698 Inh, 259 Astro, 199 Oligo,
213 Micro/Endo) from three donors (2,766 UMB4540, 2,334 NDARKD326LNK, 1,293 NDARKJ183CYT). The two
datasets shared 30,946 genomic bins in common, which covered all 1,229 bins needed for the 1,607
trained features. After removing chromosome Y, 1,573 features remained for inference — matching the
feature space used later for real bulk tissue.

Two hundred external pseudobulks of 500 cells each (symmetric Dirichlet, concentration 1.0, minimum
5 cells per class, sampling with replacement, seed 20260730) were built to mimic bulk sequencing.
The primary analysis summed raw methylated and total counts across the cells in each mixture,
dropped bins with total coverage under 10, and activated the top 40% most hypomethylated and top 40%
most methylated bins per mixture — the same percentile-based encoding intended for real bulk tissue
— before estimating proportions with inferGEx and the fixed, unmodified φ (alpha ∈ {0.1, 1, 10},
escalating only if the previous value gave a non-finite result). As a platform-sensitivity check, a
second, secondary analysis instead summed the *fixed-threshold* single-cell-style encoded features
directly within each mixture (no percentile re-normalization) and inferred proportions with
inferTopics. Both methods were scored the same way as in Section 2.2: per-mixture and per-cell-type
Pearson correlation, RMSE, and (for cell types) mean bias.

### 2.4 Real-bulk encoding and cell-type proportion estimation (Step 4)

Bulk postmortem brain methylation data covered 29 samples in the metadata. Two samples, S-281 and
5387, were excluded following a pre-specified exclusion list, leaving 27 samples; no sample was
dropped based on brain region. Site-level methylated and total CpG counts were streamed chromosome
by chromosome, and only CG-context sites were kept and summed into the same 100-kb bins used for the
single-nucleus reference, restricted to the 1,229 bins underlying the final selected features
(chromosome Y excluded). A small contract file (sample order, feature checksum, chromosome list, bin
width) protected against silently mixing an updated feature list with a stale count cache.

Each of the 27 samples was then encoded the same way as the external pseudobulks: bins with coverage
under 10 were dropped, and the top 40% of bins by hypomethylation score and by methylation score were
activated in their respective channels, with thresholds calculated separately per sample. The fixed
φ (restricted to the retained features, renormalized to be column-stochastic) was applied to all 27
samples jointly in a single, unguided inferGEx run (150 iterations, 4 threads). As in the external
validation, alpha ∈ {0.1, 1, 10} was tried in order and the first value giving finite results for
every sample was kept; for this cohort that was alpha = 10. The resulting topic weights were summed
into the five cell classes and renormalized within each sample to give proportions that sum to 1.
Raw inferGEx output, per-sample proportions, and feature-activation diagnostics were all saved for
later reuse, and figures were produced in a separate script that reads only these saved tables.

### 2.5 Developmental composition analysis and feature-profile reconstruction (Step 5)

**5a — composition vs. age and sex (supplementary).** The 27 bulk-derived proportion vectors were
analyzed as compositional data, since the five fractions are non-negative and sum to 1. Any exact
zero was replaced with 1e-6 and the vector renormalized. Per-cell-type effects were modeled on the
centered-log-ratio (CLR) scale,

CLR(x_ik) = log(x_ik) − (1/K) Σ_j log(x_ij), K = 5,

with age centered and sex coded (male as reference). Three nested specifications were fit: age +
sex; age × sex; and age + sex + repository (a sensitivity model, since age and tissue repository were
correlated in this cohort and several repositories contributed only one sample). Coefficients used
HC3 heteroskedasticity-consistent standard errors, computed directly from the hat matrix rather than
from an external robust-SE package, with two-sided *t* tests. Within each model and coefficient, the
five cell-type p-values were corrected for multiple testing with the Benjamini-Hochberg (BH)
procedure. Age slopes were additionally estimated separately within females and within males as a
descriptive secondary analysis. To test the composition as a whole rather than one cell type at a
time, a four-coordinate isometric-log-ratio (ILR) basis was built and, for each term of interest, a
reduced model (without that term) was compared to the full model with a residual-permutation
pseudo-F test (10,000 permutations, seed 20260803, plus-one correction in the p-value). Finally,
CLR abundances were checked against technical variables (total coverage, number of covered bins,
number/fraction of active features, post-mortem interval, RNA integrity number) by Spearman
correlation, and any sample with an absolute robust (median/MAD) CLR z-score above 3.5 in any
coordinate was flagged as a diagnostic outlier without being excluded automatically.

**5b — inferGEx reconstruction of cell-type feature profiles (main branch).** To go from cell-type
*proportions* to cell-type-*associated methylation signal*, the per-sample inferGEx gamma weights
already produced in Section 2.4 were reused (inferGEx itself was not rerun, and the same cohort-level
alpha was kept). For encoded feature *g*, topic *k*, and sample *s*, a topic-attributed contribution
was computed by summing that feature's encoded signal over all inferGEx assignment records, weighted
by the (unnormalized) gamma weight for topic *k*; dividing this by the inferred fraction of topic *k*
in sample *s* gave a reconstructed, topic-normalized feature score. Chromosome Y was excluded as
before. As an internal consistency check, topic fractions recomputed from these contribution
matrices were required to reproduce the stored deconvolution proportions to within 1e-8 (a
diagnostic contribution-sum check was also recorded but is not expected to balance exactly, because
raw gamma rows are unnormalized weights rather than a partition of the observed signal). These
reconstructed scores are best read as topic-normalized activation scores, not as directly measured
CpG beta values, and the direction-specific `__meth`/`__hypo` channels were always kept separate in
the primary analysis; a bounded, direction-collapsed version of each bin was produced only as a
secondary sensitivity representation.

### 2.6 Developmental trajectories in reconstructed feature profiles (Step 6)

Within each cell type, a reconstructed feature was analyzed only if its score was non-zero in at
least 5 of the 27 samples and had a standard deviation of at least 0.01. Feature-wise linear models
were fit with limma (empirical-Bayes moderation with an intensity trend), mirroring the strategy used
for the composition analysis: a primary model (score ~ centered age + sex), an age × sex interaction
model, a repository-adjusted sensitivity model, and a pre-specified categorical contrast comparing
late adolescence/young adulthood against childhood (adjusted for sex). P-values were corrected by BH
within each cell type and, separately, across all five cell types combined, for every combination of
model and coefficient. For each cell type, the 100 direction-specific features with the smallest
primary age p-values were kept as developmental candidates for visualization and for the direct-bulk
and hormone-motif work that builds on this step. For the heatmap figures, the 20 strongest
methylation-gain and 20 strongest methylation-loss features (by age p-value) were chosen separately
within each cell type; samples were ordered by age (no clustering), and rows were split by direction
and ordered by −log10(p) within each direction.

### 2.7 Direct-bulk sensitivity validation of reconstructed candidates (Step 7)

The top-100 age-ranked reconstructed features per cell type (500 feature-slots in total, mapping to
335 unique genomic bins) were traced back to real, measured CpG methylation in the same 27 bulk
samples, using the validated count cache from Section 2.4 rather than the reconstructed scores
themselves. After requiring adequate coverage, 330 bins remained. Two models were fit directly on
observed bulk methylation fraction for each bin: a continuous model (methylation ~ centered age +
sex) and the same childhood-vs-late-adolescence/young-adult stage contrast used in Section 2.6
(adjusted for sex), with a repository-adjusted version of the age model as a sensitivity check.
P-values were BH-corrected across the 330 coverage-qualified candidate bins within each model. Because
these candidate bins were chosen using reconstructed scores from the very same cohort, this step is a
same-cohort sensitivity/consistency check rather than an independent replication, and a direct-bulk
association on its own cannot confirm that a signal is specific to the cell type that nominated it.

---

## 3. Results

### 3.1 Reference construction and feature selection (Step 1)

Filtering the GSE130711 single-nucleus dataset produced a reference of 4,234 nuclei across five
cortical cell classes, dominated by oligodendrocytes (1,439) and excitatory neurons (945), with
microglia (731), inhibitory neurons (670), and astrocytes (449) contributing smaller but still
adequately sized groups. The bidirectional encoding and variance screen reduced an initially much
larger feature space to 30,000 candidate rows, and class-specific enrichment ranking then picked a
compact, 1,607-feature model space (1,229 genomic bins). No single class or channel dominated this
final set (Table 1): methylation-channel features were somewhat enriched for the glial classes
(Astro 339/500, Oligo 353/500) while hypomethylation-channel features were somewhat enriched for the
neuronal classes (Exc 262/500, Inh 321/500), consistent with the broad genome-wide hypomethylation
signature reported for neurons relative to glia. This step produced no figures; it is a data-
preparation stage feeding the modeling in Step 2.

### 3.2 Guided topic-model training and cross-validated recovery (Step 2)

Training converged smoothly: the evidence lower bound (ELBO) rose from −7.164 to −6.863 over 100
iterations (Fig. 4), with almost all of the gain occurring in the first 25 iterations and the
per-iteration change falling below 1×10⁻⁴ well before the run ended, indicating that the configured
100-iteration budget was more than sufficient. The five fitted topics used a broadly similar number
of "effective" features (ranging from 627 for Astro to 862 for Inh out of 1,607 total), so no single
class was represented by a disproportionately narrow or wide slice of the feature space.

Five-fold cross-validation on 200 held-out synthetic mixtures showed strong recovery of known cell-
type proportions overall (median per-mixture Pearson r = 0.935, median RMSE = 0.062). Recovery was
consistently high across all five cell types (Fig. 2; r = 0.993–0.996 for every class), but RMSE and
bias were not uniform: inhibitory neurons had both the largest RMSE (0.098) and a clear positive bias
(+0.094), meaning the model tended to over-estimate the inhibitory fraction, especially in mixtures
where the true Inh fraction was low (visible as a consistent shift above the identity line in Fig. 1).
Excitatory neurons showed the tightest recovery (RMSE = 0.024, bias ≈ 0), and astrocytes, microglia,
and oligodendrocytes fell in between (RMSE 0.046–0.068), with a handful of high-fraction Astro and
Oligo mixtures deviating more visibly from the identity line than the bulk of points (Fig. 1). The
distribution of per-mixture correlations (Fig. 3) was strongly right-skewed, with the large majority
of the 200 mixtures clustered above r = 0.9 and only a small minority — well under 10% — falling below
r = 0.5, including a few mixtures with near-zero or slightly negative correlation. These few weak
mixtures did not correspond to a particular fold and are treated as expected sampling variability
rather than a systematic failure mode.

### 3.3 Independent external validation on unseen donors and platforms (Step 3)

Applying the fixed, un-retrained model to 200 pseudobulks built from three held-out donors (6,393
nuclei, zero overlap with training donors or cells) gave good, though somewhat weaker, recovery than
the internal cross-validation: median per-mixture Pearson r = 0.828 and median RMSE = 0.080 for the
bulk-style encoding intended to mirror real tissue (Table 2, Fig. 5–6). Per-cell-type correlations
ranged from 0.907 (Oligo) to 0.981 (Astro), and every class showed a small but non-trivial bias
(Fig. 7): astrocytes and excitatory neurons were over-estimated on average (+0.091 and +0.046), while
inhibitory neurons and the combined Micro/Endo class were under-estimated (−0.099 and −0.076).
Because the microglial label in this external dataset also contains endothelial cells, the Micro/Endo
result should be read as a mixed-population benchmark rather than a pure microglia test.

**Table 2. External pseudobulk proportion recovery (200 mixtures), by encoding strategy.**

| Method | Median mixture Pearson r | Median mixture RMSE |
|---|---|---|
| Bulk-style percentile encoding + inferGEx (primary) | 0.828 | 0.080 |
| Direct fixed-threshold aggregation + inferTopics (sensitivity) | −0.046 | 0.363 |

The platform-sensitivity comparison in Table 2 was informative in its own right: aggregating the
fixed single-cell activation thresholds directly, without the per-mixture percentile
re-normalization used for real bulk tissue, essentially destroyed the recovery signal (median r
≈ 0, RMSE more than four times higher). This supports treating the percentile-based bulk encoding
in Sections 2.3–2.4 as a necessary step for cross-platform transfer, rather than an arbitrary
design choice.

### 3.4 Real-bulk cell-type proportion estimates (Step 4)

Applying the validated model to the 27 retained bulk samples gave a consistent compositional profile
across the cohort (Fig. 8–9): excitatory neurons were the largest estimated fraction on average
(29.0%, range roughly 21–33%), followed by oligodendrocytes (23.5%, the most sample-to-sample
variable of the five classes, range roughly 19–30%), inhibitory neurons (17.3%), astrocytes (16.0%),
and microglia (14.3%, the smallest and least variable class). No sample showed a grossly aberrant
composition in the stacked per-sample view (Fig. 8), and the boxplot summary (Fig. 9) shows that
Exc and Oligo were also the two classes with the widest inter-sample spread, while Inh, Astro, and
Micro were comparatively stable across the cohort. Because no ground-truth proportions exist for
these bulk specimens, this step is best read as an application of the externally validated model
rather than a further accuracy benchmark.

### 3.5 Developmental composition and reconstructed feature profiles (Step 5)

**Composition vs. age and sex.** Across the 27 samples (ages 8–22; 16 male, 11 female), none of the
five cell-type CLR abundances showed a significant association with age or sex after BH correction,
either in the primary age + sex model or in the age × sex interaction model (all FDR ≥ 0.43; Fig. 11
shows every annual-change estimate's confidence interval crossing zero). Adding repository as a
covariate did not change this picture, and the nominally lowest repository p-value (Exc vs. Harvard,
p = 0.047) did not survive correction and is, in any case, based on a single Harvard sample. A
descriptive, sex-stratified secondary analysis found one nominally structured pattern: inhibitory-
neuron CLR abundance declined significantly with age within females only (β = −0.0089/year, p =
0.0063, FDR = 0.032, n = 11), but not within males (p = 0.73, n = 16). Given the small
within-sex sample sizes, this is reported as an exploratory observation rather than a confirmed
sex-specific effect. Global permutation tests on the four-coordinate ILR representation likewise
found no significant association of the overall composition with age, sex, their interaction,
repository-adjusted age, or repository itself (all permutation p ≥ 0.27, 10,000 permutations; Table
3), and the CLR-PCA ordination (Fig. 12) showed no visible age gradient or sex separation along
either of the first two components (61.5% and 22.5% of variance). None of the technical covariates
tested (coverage, covered bins, active features, PMI, RIN) survived FDR correction against any
cell-type CLR abundance (Fig. 13), and only 2 of 27 samples were flagged by the robust-outlier rule,
which did not trigger any exclusion.

**Table 3. Global (ILR) permutation tests of estimated bulk composition.**

| Test | Pseudo-F | Permutation P |
|---|---|---|
| Age | 0.33 | 0.793 |
| Sex | 1.28 | 0.275 |
| Age × sex | 1.13 | 0.314 |
| Age, repository-adjusted | 0.60 | 0.588 |
| Repository | 0.84 | 0.546 |
| *Permutations = 10,000 for every test.* | | |

**Feature-profile reconstruction.** Recomposed topic fractions matched the stored deconvolution
proportions to within 5×10⁻¹⁶ — effectively exact — confirming that the reconstruction procedure
correctly inverts the stored inferGEx assignments. The diagnostic contribution-sum check, which is
not expected to balance because gamma rows are unnormalized weights, showed a maximum discrepancy of
16.9 and was retained only as a monitoring value rather than a pass/fail criterion. This step
produced no analysis figures of its own; it supplies the reconstructed feature scores used
throughout Step 6.

### 3.6 Developmental trajectories in reconstructed feature profiles (Step 6)

After the minimum-variability filter, roughly 45% of the 1,573 candidate features per cell type were
retained for testing (722–723 of 1,573, depending on cell type). No single feature reached FDR < 0.05
for the continuous age term in any cell type, either within that cell type or globally across all
five (Fig. 14); nominal (unadjusted P < 0.05) hits were nevertheless more common than chance alone
would predict, ranging from 34/722 (Oligo, 4.7%) to 54/722 (Exc, 7.5%). The coarser, pre-specified
developmental-stage contrast (late adolescence/young adulthood vs. childhood) was slightly better
powered: it produced one feature surviving FDR < 0.05 globally (in astrocytes) and a higher share of
nominal hits per cell type (41–64 of ~722, i.e. roughly 6–9%).

The 100 top age-ranked features retained per cell type (500 slots total) mapped to 336 unique
genomic features, meaning 124 of the 500 slots were re-used candidates shared across more than one
cell type. Pairwise overlap among the five top-100 lists (Fig. 18) was modest throughout (Jaccard
0.06–0.18), with the two largest overlaps both involving oligodendrocytes (Oligo–Astro and
Oligo–Micro, 31 and 26 shared features respectively) — consistent with glial cell types sharing more
of their developmental signal with one another than with the neuronal classes. The same pattern
held for the smaller heatmap feature sets (20 gain + 20 loss per cell type; Fig. 17 shows the
oligodendrocyte panel as an example): 158 unique features were displayed across 200 heatmap rows
overall, with the Exc–Oligo pair sharing the most rows (8 of 20 possible).

Ten representative developmental trajectories, one to two per cell type (Fig. 15; P = 0.0001–0.006),
showed visually clear, mostly monotonic age trends running in both directions — for example, a
strong methylation gain with age at chr10:10,800,000–10,900,000 in oligodendrocytes (P = 0.0001) and
a methylation loss with age at chr11:75,000,000–75,100,000 in astrocytes (P = 0.00033). The
stage-binned view of the same ten features (Fig. 16) showed the same direction and, for several of
them (notably the Astro and Micro examples), a pattern dominated by a childhood-to-adolescence step
change rather than a smooth linear trend, which is consistent with the stage contrast slightly
out-performing the continuous age model in the FDR analysis above.

### 3.7 Direct-bulk validation of reconstructed developmental candidates (Step 7)

Mapping the 500 top reconstructed feature-slots back to unique genomic bins gave 335 candidates, of
which 330 had adequate direct bulk CpG coverage for testing. Fit directly on measured (not
reconstructed) bulk methylation, the continuous-age model recovered a nominal signal above chance
(50/330 bins, 15%, versus an expected ~5%) but no bin survived BH correction (Fig. 19). The
categorical stage contrast performed better: 76/330 bins (23%) were nominal, and 30/330 survived
FDR < 0.1 (Fig. 20) — all 30 with a positive direction, i.e. every FDR-significant region gained
methylation from childhood to late adolescence/young adulthood, with annual-equivalent changes of
about +0.11 to +0.26 percentage points (Fig. 22). Recovery was broadly even across the five
reconstructed cell types rather than concentrated in one (Fig. 21): 22–25 of each cell type's
candidate bins were nominally significant and 7–10 survived FDR correction, with microglia and
inhibitory neurons contributing the most FDR-surviving regions (10 and 8, respectively). The clearest
individual hit was chr12:114,100,000–114,200,000 (Inh candidate list; P ≈ 1.4×10⁻⁴ in the stage
model). Because these 330 bins were themselves selected using reconstructed scores from the same 27
samples, this result is best read as a same-cohort sensitivity check: the reconstructed developmental
candidates correspond to real, directionally consistent methylation changes in the original bulk
data, but this does not by itself independently replicate the age association or prove that any
single region's signal is specific to the cell type that nominated it.

---

## Figure list (draft numbering → source file)

| # | File (under `results/figures/...`) | Content |
|---|---|---|
| 1 | `02_training/cv_true_vs_estimated.png` | CV true vs. estimated proportion, 5-panel scatter |
| 2 | `02_training/cv_per_celltype_pearson_rmse.png` | CV Pearson r and RMSE per cell type |
| 3 | `02_training/cv_mixture_correlations.png` | Histogram of per-mixture Pearson r (200 mixtures) |
| 4 | `02_training/final_model_elbo_convergence.png` | ELBO and ΔELBO vs. training iteration |
| 5 | `03_external_validation/external_bulkstyle_true_vs_estimated.png` | External scatter, per class, with r/RMSE |
| 6 | `03_external_validation/external_bulkstyle_per_celltype_pearson_rmse.png` | External r and RMSE bar chart |
| 7 | `03_external_validation/external_bulkstyle_bias.png` | External mean bias by cell type |
| 8 | `04_bulk/cell_type_proportions_by_sample.png` | Stacked 100% bar, 27 bulk samples |
| 9 | `04_bulk/cell_type_proportion_distributions.png` | Boxplot + jitter, 5 cell types |
| 10 | `05_developmental_proportions/developmental_proportion_trajectories.png` | Proportion vs. age, by sex, 5 panels |
| 11 | `05_developmental_proportions/developmental_clr_age_effects.png` | Forest plot, annual CLR change per cell type |
| 12 | `05_developmental_proportions/developmental_composition_pca.png` | CLR-PCA ordination |
| 13 | `05_developmental_proportions/developmental_technical_qc.png` | Spearman rho heatmap vs. technical covariates |
| 14 | `06_reconstructed_trajectories/reconstructed_age_volcano.png` | Volcano, annual reconstructed-score change, 5 panels |
| 15 | `06_reconstructed_trajectories/reconstructed_top_age_trajectories.png` | 10 example trajectories vs. age |
| 16 | `06_reconstructed_trajectories/reconstructed_top_age_stage_boxplots.png` | Same 10 features, by stage |
| 17 | `06_reconstructed_trajectories/reconstructed_feature_heatmap_{CellType}.png` | Gain/loss heatmap, one per cell type (5 files) |
| 18 | `06_reconstructed_trajectories/reconstructed_top_feature_overlap.png` | Pairwise top-100 overlap heatmap |
| 19 | `07_direct_bulk_validation/direct_bulk_age_volcano.png` | Direct-bulk volcano, continuous age |
| 20 | `07_direct_bulk_validation/direct_bulk_stage_volcano.png` | Direct-bulk volcano, stage contrast |
| 21 | `07_direct_bulk_validation/direct_bulk_cell_type_recovery.png` | Nominal/FDR recovery counts per cell type |
| 22 | `07_direct_bulk_validation/direct_bulk_recovered_region_boxplots.png` | 30-panel stage boxplots, FDR-significant regions |

*Renumber to match final manuscript figure order; PDF versions of every file above exist alongside
the PNGs for print-quality figures.*
