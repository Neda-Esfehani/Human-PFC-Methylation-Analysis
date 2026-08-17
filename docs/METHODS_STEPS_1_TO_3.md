# Methods: Model Training and Cell-Type Proportion Validation

## Overview

The analysis was designed to train a guided topic model from single-nucleus
DNA methylation data and evaluate its ability to estimate the proportions of
five major brain cell classes: excitatory neurons (Exc), inhibitory neurons
(Inh), astrocytes (Astro), oligodendrocytes (Oligo), and microglia (Micro).
The workflow comprised three phases: (1) construction of the training
reference and specification of the guided topic model, (2) internal
cross-validation followed by fitting of the final reference model, and (3)
donor-independent external pseudobulk validation. These analyses evaluated
cell-type proportion estimation only; cell-type-specific profile
reconstruction was not part of this validation workflow.

All preprocessing thresholds, random seeds, model parameters, and input paths
were defined in a single configuration file. Sparse matrices were used
throughout. Statistical analyses wrote machine-readable tables before any
figures were generated, and plotting scripts read only these stored outputs.

### Data sources and analyzed specimens

The training MCDS was
`GSE130711_HCGN_HCHN_chrom100k.mcds`, accompanied by
`cluster-labels-with-class.csv`. It contained sn-m3C-seq nuclei from two
unaffected-control BA10 donors: UMB5577 (male, 21 years) and UMB5580 (male,
29 years), corresponding to the reference described by Lee et al. (2019;
PMID: 31501549). The raw MCDS contained 4,238 nuclei. Following the configured
cell-level filters, 4,234 nuclei were retained: 945 Exc, 670 Inh, 449 Astro,
1,439 Oligo, and 731 Micro.

The external MCDS was `snmC-seq_and_snmC-seq2.GEO.mcds`, accompanied by
`cluster-labels.csv`. It contained 6,435 nuclei from three unaffected-control
donors not present in the training MCDS: UMB4540 (male, 25 years, middle
frontal gyrus, snmC-seq; Luo et al., 2017, PMID: 28798132),
NDARKD326LNK (male, 58 years, BA10, snmC-seq), and NDARKJ183CYT (male,
25 years, BA10, snmC-seq2). After annotation matching and
exclusion of 41 Outlier nuclei and one unmatched nucleus, 6,393 nuclei were
available for external mixture construction. This retained reference contained
4,024 Exc, 1,698 Inh, 259 Astro, 199 Oligo, and 213 Micro/Endo nuclei.

These counts define the analyzed data sets and are not model-performance
outcomes. No external nucleus was incorporated into feature selection or
model fitting.

### Executable analysis sequence

The implemented sequence was:

1. `01_extract_reference.py`: extract HCGN counts, apply cell and initial
   feature filters, construct the bidirectional sparse matrix, and save cell
   and feature metadata.
2. `02_select_features.py`: calculate class-specific activation enrichment,
   select the fixed feature union, and save the aligned selected matrix.
3. `03_cross_validate_gtm.R`: create stratified folds, fit five fold-specific
   GTMs, generate held-out pseudobulks, infer proportions, and save validation
   tables.
4. `03_plot_cross_validation.R`: read the saved cross-validation tables and
   generate figures without refitting or recomputing statistics.
5. `04_train_final_gtm.R`: fit the final GTM to all retained training nuclei
   and save the fixed topic-feature reference.
6. `04_extract_training_trace.py` and
   `04_plot_training_convergence.R`: extract and visualize the ELBO trace from
   the final training log.
7. `05_prepare_external_reference.py`: normalize external identifiers, audit
   independence, align genomic bins, and save raw and encoded external
   matrices.
8. `05_validate_external_pseudobulks.R`: construct external mixtures and run
   the primary bulk-style and secondary direct-aggregation proportion
   analyses.
9. `05_plot_external_validation.R`: generate external-validation figures only
   from the stored estimates and metrics.

The final-model file created in item 5 was read unchanged in item 8. External
validation did not call the GTM training function.

### Fixed analysis parameters

| Component | Parameter | Value |
|---|---|---|
| Reference | Genome build | hg38 |
| Reference | Genomic unit | Non-overlapping 100-kb bins |
| Reference | Methylation context | HCGN |
| Reference | Cell classes | Exc, Inh, Astro, Oligo, Micro |
| Cell filter | Minimum total encoded signal | 100 |
| Cell filter | Minimum retained nuclei per class | 20 |
| Single-cell bin filter | Minimum coverage | 3 |
| Initial feature filter | Minimum active nuclei | 50 |
| Initial feature cap | Maximum directional rows | 30,000 |
| Binary encoding | Hypomethylated fraction | \(m<0.40\) |
| Binary encoding | Methylated fraction | \(m>0.60\) |
| Feature ranking | Minimum active nuclei | 10 |
| Feature ranking | Rows selected per class | 500 by absolute score |
| GTM | Topics | One per cell class |
| GTM | Balanced guidance | Enabled |
| GTM | Maximum iterations | 100 |
| GTM | Burn-in | 1 |
| GTM | Convergence threshold | \(10^{-8}\) |
| GTM | Training threads | 8 |
| Internal validation | Folds | 5 |
| Internal validation | Pseudobulks | 40 per fold |
| Internal validation | Nuclei per pseudobulk | 500 |
| Internal validation | Minimum nuclei per class | 5 |
| Internal validation | Dirichlet concentration | 1.0 for each class |
| Internal validation | Fold seed | 42 |
| Internal validation | Mixture seeds | 43-47 |
| External validation | Pseudobulks | 200 |
| External validation | Nuclei per pseudobulk | 500 |
| External validation | Minimum nuclei per class | 5 |
| External validation | Dirichlet concentration | 1.0 for each class |
| External validation | Mixture seed | 20260730 |
| Bulk-style encoding | Minimum aggregate bin coverage | 10 |
| Bulk-style encoding | Activated score percentile | Top 40% per channel |
| External inference | inferGEx alpha candidates | 0.1, 1.0, 10.0 |
| External inference | Threads and iterations | 4 and 100 |
| Deployment alignment | Excluded chromosome | chrY |

## Step 1: Training-reference construction and model specification

### Training reference and cell annotations

The model-training reference consisted of single-nucleus methylation data
stored in an MCDS object derived from the sn-m3C-seq reference. HCGN
methylated and coverage counts were analyzed in non-overlapping 100-kb hg38
genomic bins. Cell identifiers were matched exactly to a separate annotation
table containing major cell-class labels.

Annotation tables were read as comma-separated files and duplicate cell IDs
were removed before constructing the ID-to-label map. Training cells were
joined to the `MajorClass` column. The external annotation table contained
21 fine `MajorType` labels, which were collapsed to the five model classes
using the explicit prefix rules described in Step 3.

Only nuclei assigned to one of the five configured classes were eligible.
Nuclei were required to have at least 100 active signals in the bidirectional
feature representation described below. A cell class was retained only if it
contained at least 20 eligible nuclei. No class-specific downsampling was
performed during reference construction.

The MCDS was opened with `xarray` using the `h5netcdf` engine and sorted phony
dimensions when required by the source file. Coordinate variables were
promoted to dimensions so that standard and phony-dimension MCDS layouts could
be read by the same function. The requested `mc_type` was located by its
string label rather than by a hard-coded array index. The `mc` and `cov`
channels were also located by name. Extraction stopped if either channel was
absent or if any methylated count exceeded its corresponding coverage. Counts
were represented as 32-bit integers.

Genomic-bin identifiers were constructed as
`chromosome:start-end` from the MCDS chromosome, start, and end fields.
Matrices were written in feature-by-cell orientation as SciPy compressed
sparse matrices. Cell metadata, feature coordinates, input-file SHA-256
checksums, matrix dimensions, and class counts were written separately to
permit alignment and provenance checks at every later stage.

### Bidirectional methylation encoding

For nucleus \(i\) and genomic bin \(g\), the methylation fraction was defined
as

\[
m_{gi} = \frac{MC_{gi}}{COV_{gi}},
\]

where \(MC_{gi}\) is the methylated count and \(COV_{gi}\) is total coverage.
Bins with coverage below three were treated as unobserved and were inactive in
both channels.

Each genomic bin was represented by separate hypomethylated and methylated
binary features:

\[
X^{hypo}_{gi} =
\mathbb{1}(COV_{gi} \ge 3 \ \mathrm{and}\ m_{gi} < 0.40),
\]

\[
X^{meth}_{gi} =
\mathbb{1}(COV_{gi} \ge 3 \ \mathrm{and}\ m_{gi} > 0.60).
\]

Fractions from 0.40 through 0.60 were therefore inactive in both channels.
The two channels were retained as distinct feature rows, denoted by `__hypo`
and `__meth` suffixes. This representation preserves the direction of
methylation differences instead of treating hypo- and hypermethylation as a
single signal.

Feature rows active in fewer than 50 retained nuclei were removed. When the
number of remaining rows exceeded 30,000, the 30,000 rows with the greatest
cross-cell variance of the `log1p`-transformed encoded values were retained as
an initial computational screen. Because the encoded values were binary, this
ranking was equivalent, up to a constant scale, to ranking by Bernoulli
variance. The resulting screened training matrix contained 30,000 feature rows.

### Cell-type-discriminative feature selection

The screened feature matrix was converted to presence/absence form. For
feature \(g\) and cell class \(k\), the within-class and outside-class
activation rates were calculated as

\[
p_{g,k} =
\frac{1}{n_k}\sum_{i:y_i=k}\mathbb{1}(X_{gi}>0)
\]

and

\[
p_{g,\neg k} =
\frac{1}{n_{\neg k}}\sum_{i:y_i\ne k}\mathbb{1}(X_{gi}>0).
\]

A class-enrichment score was then defined as

\[
s_{gk} =
\log_2\left(
\frac{p_{g,k}+10^{-3}}{p_{g,\neg k}+10^{-3}}
\right).
\]

Features observed in fewer than 10 nuclei were not eligible for this ranking.
For each cell class, the 500 eligible rows with the largest absolute
enrichment scores were selected. Both hypomethylated and methylated channels
were eligible for every class. The union of the five class-specific feature
sets formed a common feature space used for cross-validation, final training,
and external validation. Duplicate selections across classes were retained
only once. The union contained 1,607 directional feature rows corresponding to
1,229 unique genomic bins. The selected matrix remained in feature-by-cell
orientation and its row order was treated as part of the model contract:
subsequent matrices and \(\phi\) were required to match this exact order.

The enrichment score was signed: a positive value indicated more frequent
activation within the target class, whereas a negative value indicated
depletion in that class. Ranking by absolute score therefore allowed both
class-enriched and class-depleted features to enter the reference. Selection
was performed independently for each class before taking the union; it was not
based on a single global ranking.

### Guided topic-model specification

The selected feature-by-nucleus matrix was modeled using the guided topic model
implemented in SpaTM. Known major cell labels were supplied as guidance during
training. One topic was specified for each cell class, yielding five guided
topics. Balanced guidance was enabled to reduce domination of the fitting
procedure by more abundant classes. Topic columns were carried through the
workflow by their cell-class names. Downstream code matched topics by those
names and did not assume that their numeric column positions were
alphabetical.

SpaTM initialized a document-topic prior matrix \(\alpha\) from the known
labels. With balanced guidance enabled, the prior for the matching topic of a
nucleus was weighted by the inverse prevalence of that nucleus's class in the
current training set; nonmatching topic priors were set to 0.01. The
feature-topic prior \(\beta\) was initialized uniformly to 0.001 for every
feature-topic pair. These priors were generated separately within each
cross-validation training fold and again for the final full-reference fit, so
the inverse-frequency weights reflected the nuclei present in that specific
fit.

In topic-model notation, each nucleus was treated as a document and each
active directional genomic feature as an observed item. Conceptually, the
model estimates

\[
\boldsymbol{\theta}_i \sim \mathrm{Dirichlet}(\boldsymbol{\alpha}_i),
\qquad
\boldsymbol{\phi}_k \sim \mathrm{Dirichlet}(\boldsymbol{\beta}_k),
\]

followed by topic assignments for observed feature counts. Guidance enters
through the nucleus-specific \(\boldsymbol{\alpha}_i\), while
\(\boldsymbol{\phi}_k\) represents the distribution of directional genomic
features associated with topic \(k\).

For feature \(g\), topic \(k\), and nucleus \(i\), the fitted model estimated a
topic-feature distribution \(\phi_{gk}\) and nucleus-topic weights
\(\theta_{ik}\). The topic-feature matrix \(\phi\) subsequently served as the
fixed reference for proportion inference.

Models were fitted for at most 100 iterations using eight threads, a one-
iteration burn-in, random gamma initialization, and a convergence threshold of
\(10^{-8}\). The training objective was extracted from the model log and
stored as an iteration-level convergence trace for diagnostic plotting. SpaTM
can print the final iteration more than once; the extraction script retained
the last record for each iteration, sorted records by iteration, and calculated
both signed and absolute iteration-to-iteration ELBO changes. The ELBO and
absolute ELBO change were plotted on linear and log scales, respectively.

After model fitting, SpaTM `buildPhi` converted feature-topic sufficient
statistics and the \(\beta\) prior into \(\phi\), while `buildTheta` converted
nucleus-topic sufficient statistics and the \(\alpha\) prior into
\(\theta\). The fold-specific and final \(\phi\) matrices were assigned the
selected feature identifiers as row names before serialization.

## Step 2: Internal cross-validation and final model fitting

### Stratified fold construction

Internal validation used five-fold cross-validation. Within each cell class,
nuclei were randomly shuffled using seed 42 and distributed cyclically among
the five folds. This produced approximately class-stratified folds while
keeping each nucleus in exactly one test fold.

For fold \(f\), a new guided topic model was fitted using only nuclei assigned
to the other four folds. The labels and feature counts of test-fold nuclei
were not supplied to that fold-specific model-fitting procedure. Each
fold-specific topic-feature matrix was saved separately and used only to infer
the pseudobulks constructed from its corresponding held-out fold.

The immutable assignment table stored one row per nucleus with its cell ID,
class, and fold. Fold-specific \(\phi\) and training \(\theta\) matrices were
saved before pseudobulk inference. Consequently, any estimated fraction could
be traced to the exact model and held-out-cell pool used to generate it.

### Held-out pseudobulk generation

Forty pseudobulks were generated from the held-out nuclei in each fold. Each
pseudobulk contained 500 sampled nuclei. A target five-class composition was
drawn from a symmetric Dirichlet distribution:

\[
\boldsymbol{\pi}_j \sim
\mathrm{Dirichlet}(1,1,1,1,1).
\]

The continuous target composition was converted to integer cell counts while
requiring at least five nuclei from every class and preserving a total of 500
nuclei. Specifically, each target fraction was multiplied by 500, rounded to
an integer, and bounded below by five. If the resulting total exceeded 500,
one cell was repeatedly removed from the eligible class with the largest
positive excess over its unrounded target. If the total was below 500, cells
were repeatedly added to the class maximizing
\(\pi_k-n_k/\sum_l n_l\), where \(n_k\) is the current integer count.
Nuclei were then sampled with replacement within each held-out class. The known
true proportion for class \(k\) in pseudobulk \(j\) was the final sampled
class count divided by 500.

Fold construction used random seed 42. Pseudobulk sampling used seed
\(42+f\) for fold \(f\), corresponding to seeds 43 through 47. All random
draws, including the gamma draws used to generate the Dirichlet compositions
and the within-class nucleus sampling, occurred after setting the fold-specific
seed.

The encoded pseudobulk feature count was calculated by summing the
bidirectional single-nucleus features:

\[
B_{gj} = \sum_i w_{ij}X_{gi},
\]

where \(w_{ij}\) is the number of times nucleus \(i\) was sampled into
pseudobulk \(j\). The fold-specific \(\phi\) matrix was held fixed, and SpaTM
`inferTopics` was used for up to 100 iterations to estimate pseudobulk topic
weights. In SpaTM 0.5, `inferTopics` used an unguided symmetric topic prior of
1 during this inference, with eight threads and a one-iteration burn-in. Topic
weights were aggregated by their named cell class, normalized to sum to one,
and interpreted as the estimated cell-type fractions.

This internal pseudobulk construction summed already encoded single-nucleus
features. It did not first aggregate raw methylated and coverage counts and did
not apply the sample-specific percentile encoding used in the primary external
analysis. This distinction is important because the internal test evaluates
held-out cells under the training representation, whereas the primary external
test evaluates the preprocessing intended for real bulk deployment.

### Internal validation measures

For each pseudobulk, agreement across the five cell classes was evaluated using
Pearson correlation and root mean squared error:

\[
RMSE_j =
\sqrt{\frac{1}{K}\sum_{k=1}^{K}
\left(\hat{\pi}_{jk}-\pi_{jk}\right)^2},
\]

where \(K=5\), \(\pi_{jk}\) is the known sampled fraction, and
\(\hat{\pi}_{jk}\) is the estimated fraction.

For each cell class, Pearson correlation and RMSE were also calculated across
all held-out pseudobulks. Mean bias was defined as

\[
Bias_k =
\frac{1}{J}\sum_{j=1}^{J}
\left(\hat{\pi}_{jk}-\pi_{jk}\right).
\]

Positive bias indicates systematic overestimation and negative bias indicates
systematic underestimation. Correlation was interpreted as the ability to
track relative abundance changes, whereas RMSE and bias were used to assess
absolute agreement and calibration.

Per-mixture correlation treated the five true fractions and five estimated
fractions as paired vectors within one pseudobulk. Per-class correlation
instead treated all pseudobulks as observations and compared the true and
estimated abundance of one class across mixtures. These quantities answer
different questions and were stored in separate tables. In the internal
analysis, per-mixture Pearson correlation was set to missing if either
five-value vector had zero standard deviation.

### Scope of the internal validation

This procedure held out nuclei during GTM fitting, but the common feature set
had been selected once using the complete training reference before fold
assignment. Consequently, this analysis is not fully nested
cross-validation, and feature selection may contribute optimistic bias. It
should be described as internal, held-out-cell validation rather than
validation in an independent donor cohort. A fully nested analysis would
repeat feature filtering and class-specific feature selection inside every
training fold.

### Final reference-model fitting

After internal validation, the guided topic model was refitted using all
eligible training-reference nuclei in the fixed selected feature space and
with the same hyperparameters. The resulting five-topic \(\phi\) matrix was
saved as the final reference. This matrix was frozen before external
validation; external cells, labels, or pseudobulk outcomes were not used to
modify its features, topics, or training parameters.

The full-reference fit used seed 42. In addition to \(\phi\), the final
training \(\theta\) matrix and document-topic count matrix (`ndk`) were saved
for auditability. The serialized \(\phi\) matrix, rather than a model refitted
inside the external-analysis script, was the sole trained reference supplied
to Step 3.

## Step 3: Donor-independent external pseudobulk validation

### External reference and independence audit

External validation used an MCDS reference containing snmC-seq and snmC-seq2
data from UMB4540, NDARKD326LNK, and NDARKJ183CYT. The training reference
contained UMB5577 and UMB5580. Before validation, the pipeline compared both
individual cell identifiers and parsed donor identifiers between the training
and external MCDS objects. The workflow was configured to stop if either cell
or donor overlap was detected.

The donor tokens embedded in the downloaded MCDS identifiers for the two NDARK
specimens differed from the age-to-donor assignments in the specimen metadata
and annotation table. A deterministic, configuration-recorded normalization
assigned the 58-year specimen to NDARKD326LNK and the 25-year specimen to
NDARKJ183CYT. An additional `_NA_` library token present only in the MCDS
identifiers was removed before annotation matching. Both original and
normalized identifiers were retained for auditing.

External fine labels beginning with `Exc_`, `Inh_`, `NonN_Astro_`, and
`NonN_Oligo_` were mapped to Exc, Inh, Astro, and Oligo, respectively.
`NonN_Micro-Endo_TYROBP` cells were retained and mapped to the model's Micro
topic. Because this source label combines microglial and endothelial
identities, the corresponding validation class was reported as Micro/Endo and
was not interpreted as a pure microglial reference. Cells labeled Outlier or
lacking a mappable major-class label were excluded.

Donor IDs were parsed from cell identifiers using explicit `UMB` or `NDARK`
tokens. Cell-level overlap was computed from the original MCDS cell IDs,
whereas external donor IDs were obtained after the documented ID
normalization. Empty overlap tables were still written, making the absence of
overlap an auditable output rather than an unstored console assertion. The
preparation script required the retained external labels to contain exactly
the same five major classes represented by the final model.

### Cross-platform feature alignment

The external MCDS represented non-CpG methylation with the context label CGN,
whereas the training object used HCGN. These labels were treated as equivalent
source-specific names for the same non-CpG trinucleotide context. Genomic
coordinates were read directly when available or reconstructed from the
standard 100-kb bin identifiers. External counts were aligned to the training
feature space by exact hg38 chromosome, start, and end coordinates.

All trained feature rows were required to have a matching external genomic
bin. Methylated counts greater than coverage were treated as invalid. Such an
entry caused the workflow to stop if it occurred on a retained chromosome;
invalid entries on a configured excluded chromosome were masked. Chromosome Y
features were removed before external inference to match the intended
real-bulk workflow. After this exclusion, negative or non-finite \(\phi\)
entries were set to zero, a numerical stabilizer of \(10^{-8}\) was added, and
each topic column was renormalized to sum to one.

The external preparation retained two representations in the same cell and
feature order. First, raw methylated and coverage matrices were stored for
bulk-style pseudobulk construction. Second, a fixed-threshold bidirectional
matrix was stored for the direct-aggregation sensitivity analysis. A
feature-to-bin index explicitly linked every directional feature row to its
underlying raw 100-kb bin. Matrix dimensions, feature names, and cell names
were checked before inference, and the workflow stopped on any row- or
column-alignment failure.

For the direct-aggregation sensitivity analysis, external nuclei were encoded
with the training-reference rules: minimum bin coverage of three,
hypomethylated activation below 0.40, and methylated activation above 0.60.

### External pseudobulk construction

Using seed 20260730, 200 pseudobulks containing 500 nuclei each were generated
from the external reference. Five-class compositions were drawn from a
symmetric Dirichlet distribution with concentration parameter 1.0, converted
to integer counts, and constrained to include at least five nuclei from each
class. Sampling with replacement was performed within each external class.
The sampled counts defined the ground-truth proportions.

The external integer-count correction was identical to the internal procedure:
rounded class counts were bounded below by five and then incremented or
decremented until their sum was exactly 500. For every mixture, the pipeline
stored the class-specific sampled count, true fraction, hypomethylation
threshold, and methylation threshold. Repeated sampling of the same nucleus was
represented by an integer weight, allowing both encoded and raw matrices to be
aggregated by matrix multiplication without physically duplicating columns.

### Primary bulk-style inference

The primary external analysis reproduced the preprocessing intended for
native bulk samples. Rather than summing pre-encoded single-cell features, raw
methylated and coverage counts were summed across all nuclei sampled into each
pseudobulk:

\[
MC_{gj}^{bulk} = \sum_i w_{ij}MC_{gi},
\qquad
COV_{gj}^{bulk} = \sum_i w_{ij}COV_{gi}.
\]

Bins with aggregate coverage below 10 were considered unobserved. For the
remaining bins, the aggregate methylation fraction was calculated, with
hypomethylation score defined as \(1-m_g^{bulk}\) and methylation score as
\(m_g^{bulk}\). Within each pseudobulk, the top 40% of observed bins for each
score were activated in the corresponding hypo or meth channel. Thus,
thresholds were derived independently for every pseudobulk while the genomic
feature set and trained \(\phi\) matrix remained fixed.

Operationally, the 60th percentile of each score distribution was calculated
among bins meeting the aggregate coverage threshold. A directional model
feature was assigned a count of one when its underlying bin was observed and
its corresponding score was greater than or equal to that percentile;
otherwise it was assigned zero. Because ties at the percentile threshold were
included, the activated proportion could be slightly greater than 40%.

SpaTM `inferGEx` was applied separately to each encoded pseudobulk using the
unchanged final \(\phi\) matrix. Alpha candidates of 0.1, 1.0, and 10.0 were
attempted in that order, with escalation only when an inference result
contained non-finite topic-assignment weights. Inference used four threads and
100 iterations. For topic \(k\), the estimated fraction was obtained by
summing feature signal weighted by its inferred topic-assignment
probabilities and normalizing across the five topics:

\[
\hat{\pi}_{jk} =
\frac{\sum_g B_{gj}\gamma_{gjk}}
{\sum_{k'=1}^{K}\sum_g B_{gj}\gamma_{gjk'}}.
\]

Each external pseudobulk was represented as a one-column
`SingleCellExperiment` and converted to an unguided
`SingleCellTopicExperiment` with \(K=5\). Candidate-specific random seeds were
defined as

\[
20260730 + 100000 + 100j + c,
\]

where \(j\) is the one-based mixture index and \(c\) is the one-based alpha
candidate index. The first candidate producing entirely finite gamma values
was retained. The workflow stopped if no candidate produced a finite result.
The selected alpha was recorded separately for every pseudobulk.

The assignment matrix returned by `inferGEx` identifies the genomic feature
associated with each inferred assignment row. The observed pseudobulk signal
for that feature was multiplied by the corresponding topic gamma weights.
These weighted signals were summed by topic and divided by the total weighted
signal across all topics. The resulting fractions were then ordered by the
named model classes and checked for finite values and unit row sums.

### Cross-platform sensitivity analysis

A secondary analysis tested whether the original fixed-threshold single-cell
representation transferred directly to the external platform. The
single-cell encoded features were summed within each pseudobulk and analyzed
with `inferTopics` using the same frozen \(\phi\) matrix. This analysis was
treated as a platform-sensitivity comparison; the bulk-style procedure was the
primary validation because it matched the intended deployment workflow.

The sensitivity analysis therefore differed from the primary analysis at two
linked points: it aggregated features that had been thresholded separately in
individual nuclei, and it used `inferTopics` rather than `inferGEx`. It was not
used to tune the primary estimates, derive correction factors, or alter
\(\phi\).

Feature-activation rates were additionally summarized by dataset, cell class,
and feature channel to characterize technical distribution shifts between the
training and external references. These diagnostics did not alter the model
or calibrate the estimated proportions. For dataset \(d\), class \(k\), and
channel \(h\), activation was summarized as the number of active feature-cell
entries divided by the product of the number of eligible feature rows and the
number of nuclei in that class. Mean active features per nucleus was calculated
from column sums of the encoded matrix.

### External validation measures and interpretation

The known and estimated fractions were compared using the same per-mixture and
per-class Pearson correlation, RMSE, and bias definitions used for internal
validation. All five classes, including Micro/Endo mapped to the Micro topic,
were included in these calculations.

For external metrics, only finite true-estimated pairs were used. Correlation
was assigned a missing value when fewer than three finite pairs were available
or when either vector had a standard deviation no greater than \(10^{-12}\).
Estimated and true proportions were also checked to ensure that every
pseudobulk summed to one within numerical tolerance.

This design tests transfer of a fixed model to unseen donors and different
single-nucleus methylation protocols under controlled synthetic mixtures. It
does not constitute validation in native bulk tissue, does not separately
identify the effects of donor, brain region, sequencing protocol, and
annotation system, and does not validate pure microglial abundance because
the external source combines Micro and Endo cells.

### Visualization procedures

Internal and external true-versus-estimated plots displayed one point per
pseudobulk and cell class, faceted by class, with both axes constrained to
0-1 and a dashed identity line of slope one and intercept zero. No regression
line, smoother, or post-hoc calibration was added. Internal per-mixture
correlations were displayed as a histogram, and per-class Pearson correlation
and RMSE were displayed as separate bar panels.

External primary figures included the same true-versus-estimated display, a
two-panel per-class Pearson/RMSE summary, and a bias plot centered on a
horizontal zero line. The direct and bulk-style methods were compared using
their median per-mixture Pearson correlation and RMSE in separate panels. The
direct-method true-versus-estimated plot was retained as a sensitivity figure.
The combined source class was displayed as `Micro/Endo` in figures, although
its underlying model-topic name remained `Micro`.

Figures were exported as PDF and 320-dpi PNG files with white backgrounds.
All labels shown on the figures were calculated in the analysis scripts and
read from stored TSV files; the plotting scripts did not recalculate
pseudobulk compositions or model estimates.

## Reproducibility, software, and audit trail

The analyses were run in R 4.5.0 and Python 3.11. The model-fitting and
inference implementation used SpaTM 0.5, Git commit
`55deffc83c677b472b6f4315aacbf2b904879f3c`. Principal R dependencies included
SingleCellExperiment 1.32.0, S4Vectors 0.48.0, Matrix 1.7-4,
data.table 1.18.2.1, jsonlite 2.0.0, yaml 2.3.12, and optparse 1.8.2.
Python dependencies included NumPy, pandas, SciPy, xarray, h5netcdf, netCDF4,
and PyYAML. Exact R session information was captured for final training and
external inference.

The following intermediate objects were retained:

- Training extraction: sparse encoded counts, cell metadata, feature metadata,
  and a JSON provenance summary.
- Feature selection: the aligned selected matrix, directional feature table,
  unique-bin table, and selection summary.
- Internal validation: immutable fold assignments, five fold-specific
  \(\phi\) matrices, five training \(\theta\) matrices, mixture-level
  predictions, per-mixture metrics, per-class metrics, and a JSON summary.
- Final training: final \(\phi\), training \(\theta\), `ndk`, convergence
  trace, convergence summary, model summary, and R session information.
- External preparation: original and normalized cell IDs, retained and
  excluded annotations, raw methylated and coverage matrices, encoded matrix,
  aligned feature tables, cell- and donor-overlap audits, and preparation
  summary.
- External validation: complete mixture design, true and estimated fractions
  for both inference methods, per-mixture and per-class metrics, alpha choices,
  feature-activation diagnostics, analysis summary, and R session information.

The principal file-level data lineage was:

| Stage | File | Role |
|---|---|---|
| Extraction | `01_reference/raw/counts.npz` | Screened directional feature-by-cell matrix |
| Extraction | `01_reference/raw/cells.tsv` | Retained training cell IDs, classes, signal, and coverage |
| Extraction | `01_reference/raw/features.tsv` | Directional feature IDs and genomic coordinates |
| Selection | `01_reference/selected/counts.npz` | Fixed selected feature-by-cell matrix |
| Selection | `01_reference/selected/features.tsv` | Selected rows and all class-enrichment scores |
| Selection | `01_reference/selected/features_bin_only.tsv` | Unique underlying genomic bins |
| Internal CV | `02_training/cross_validation/fold_assignments.tsv` | Fixed cell-to-fold assignments |
| Internal CV | `02_training/cross_validation/phi_foldNN.rds` | Fold-specific topic-feature references |
| Internal CV | `02_training/cross_validation/proportion_predictions.tsv` | True and estimated held-out fractions |
| Internal CV | `02_training/cross_validation/mixture_metrics.tsv` | Per-pseudobulk metrics |
| Internal CV | `02_training/cross_validation/cell_type_metrics.tsv` | Per-class metrics across pseudobulks |
| Final fit | `02_training/final_model/phi.rds` | Frozen final topic-feature reference |
| Final fit | `02_training/final_model/training_theta.rds` | Training nucleus-topic weights |
| Final fit | `02_training/final_model/convergence_trace.tsv` | Iteration-level ELBO and ELBO changes |
| External prep | `03_external_validation/prepared/cells.tsv` | External original IDs, matched IDs, donors, and classes |
| External prep | `03_external_validation/prepared/excluded_cells.tsv` | Excluded or unmatched external cells |
| External prep | `03_external_validation/prepared/raw_mc.npz` | Aligned raw methylated counts |
| External prep | `03_external_validation/prepared/raw_cov.npz` | Aligned raw coverage counts |
| External prep | `03_external_validation/prepared/encoded_counts.npz` | Fixed-threshold external feature matrix |
| External prep | `03_external_validation/prepared/training_external_*_overlap.tsv` | Cell- and donor-independence audits |
| External test | `03_external_validation/results/mixture_design.tsv` | Sampled counts, true fractions, and thresholds |
| External test | `03_external_validation/results/bulkstyle_proportion_values.tsv` | Primary true and estimated fractions |
| External test | `03_external_validation/results/direct_proportion_values.tsv` | Sensitivity-analysis fractions |
| External test | `03_external_validation/results/*_metrics_by_mixture.tsv` | Per-pseudobulk metrics |
| External test | `03_external_validation/results/*_metrics_by_cell_type.tsv` | Per-class metrics |
| External test | `03_external_validation/results/infergex_alpha_by_mixture.tsv` | Alpha selected for each primary inference |
| External test | `03_external_validation/results/feature_activation_by_dataset.tsv` | Platform-shift diagnostic |

All paths in this table are relative to the configured results directory.
Every major stage also wrote a JSON summary, and R-based model stages captured
`sessionInfo()` where applicable.

Figures were generated only after these objects had been written. Plotting code
did not call model fitting, pseudobulk sampling, or metric-calculation
functions. This separation ensures that cosmetic changes to figures cannot
change the statistical outputs.

## Prespecification and reporting boundaries

The code fixes all thresholds and seeds in configuration, but this alone does
not establish that every choice was prospectively prespecified. If the
bidirectional thresholds, top-500 feature count, 40% bulk activation rule, or
other settings were selected after inspecting alternative analyses, that
selection should be disclosed as exploratory.

The internal and external analyses answer different questions and should not
be pooled into one performance estimate. Internal validation measures
held-out-cell recovery under the training representation and is subject to
non-nested feature-selection leakage. External validation measures transfer of
a frozen model to unseen donors and protocols under synthetic mixtures
processed like bulk samples. Neither experiment alone establishes accuracy in
native heterogeneous bulk brain tissue.
