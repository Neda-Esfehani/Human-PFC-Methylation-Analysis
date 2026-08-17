# Cell-type-informed analysis of developmental DNA methylation in human prefrontal cortex

## Materials and Methods

### Study design and analytical overview

The purpose of this study was to estimate major brain cell-type proportions from
bulk DNA methylation data and then use those estimates to investigate
cell-type-associated methylation changes across childhood and adolescence. The
analysis was organized into eight steps. First, a single-nucleus methylation
reference was prepared and informative features were selected. Second, a guided
topic model was trained and assessed by internal cross-validation. Third, the
fixed model was tested in independent donors and sequencing protocols. Fourth,
the validated model was applied to bulk brain methylation samples. Fifth,
developmental variation in cell-type composition was evaluated and
cell-type-associated feature profiles were reconstructed. Sixth, reconstructed
features were tested for developmental change. Seventh, the strongest
reconstructed candidates were examined directly in the measured bulk
methylation data. Finally, developmental candidates were prioritized by overlap
with hormone-associated differentially methylated regions (DMRs) and hormone
receptor motifs.

This staged design was used to separate three related but different questions:
whether the model could estimate cell-type composition, whether developmental
signals could be localized to cell-type-associated methylation profiles, and
whether the nominated genomic regions were supported by directly measured bulk
methylation and independent hormone-related annotations. MDD-related analyses
were not included in the final workflow. Statistical analyses wrote complete
tables before figures were generated, allowing each plot to be reproduced from
stored results without refitting a model.

### Step 1. Single-nucleus reference construction and feature selection

Single-nucleus sn-m3C-seq methylation data from GSE130711 were used as the training
reference. Counts were summarized in non-overlapping 100-kb bins on the hg38
genome. Nuclei were assigned to five broad classes that can be estimated
reliably in bulk cortex: excitatory neurons (Exc), inhibitory neurons (Inh),
astrocytes (Astro), oligodendrocytes (Oligo), and microglia (Micro). Nuclei with
insufficient signal or without a supported major-class label were removed. No
cell class was down-sampled, because retaining the complete reference preserved
the available biological variability within each class. Balanced label
guidance was instead used during model fitting to reduce the influence of class
size.

Methylation was represented using separate methylated and hypomethylated
channels. A genomic bin was assigned to the hypomethylated channel when its
methylation fraction was below 0.40 and to the methylated channel when its
fraction was above 0.60, provided that coverage was at least three. Intermediate
values were left inactive in both channels. This bidirectional encoding was
chosen because methylation gain and methylation loss can carry different
cell-type information. Keeping the two directions separate also prevented a
strong signal in one direction from being hidden by averaging it with the
opposite direction.

Rare features were removed, and an initial variance screen retained 30,000
features for efficient analysis. Cell-type-discriminative features were then
identified by comparing the frequency of each active feature within one class
against its frequency in the other four classes. The 500 strongest features
were selected for each cell type, allowing both methylated and hypomethylated
channels. Their union defined the final model feature space. This two-stage
selection reduced genome-wide noise while retaining features that distinguished
the five biological classes.

### Step 2. Guided topic-model training and internal validation

A guided topic model implemented in SpaTM was used to learn one methylation
topic for each of the five cell classes. Known single-nucleus labels guided the
topics during training, which made the learned topics directly interpretable as
cell-type reference profiles. The resulting topic-by-feature matrix, referred
to as the reference matrix, was used in all later pseudobulk and bulk analyses.
The model was trained for up to 100 iterations, and convergence was assessed
from the evidence lower bound (ELBO) trace.

Model performance was first examined by five-fold cross-validation. Nuclei were
divided into folds while preserving the relative representation of each cell
class. For each fold, the model was trained on four folds and tested on synthetic
pseudobulk mixtures generated only from the held-out nuclei. Forty mixtures
were produced per fold, giving 200 mixtures in total. Each mixture contained
500 nuclei, and its true composition was randomly generated while ensuring that
all five classes were represented. Estimated proportions were compared with the
known sampled fractions using Pearson correlation, root mean squared error
(RMSE), and mean bias.

Pseudobulk validation was selected because true proportions are known exactly
in a synthetic mixture, whereas the real bulk samples have no measured cell
counts. Cross-validation therefore provided a direct test of whether the model
could recover composition from cells not used to fit that fold. Feature
selection was performed once before fold assignment, so this experiment tests
the stability of the fitted model for a fixed feature definition rather than a
fully nested feature-selection procedure. After this assessment, the final
reference model was trained using all retained nuclei so that no reference data
were discarded from downstream analyses.

### Step 3. Independent validation in unseen donors

The final model was next evaluated without retraining on single-nucleus
methylation data from three donors absent from the training set: UMB4540,
NDARKD326LNK, and NDARKJ183CYT. These samples included snmC-seq and snmC-seq2
data and therefore tested transfer across both donors and related sequencing
protocols. The training donors were UMB5577 and UMB5580. Cell and donor
identifiers were audited before analysis, and no overlap was found between the
training and external datasets.

Fine external labels were grouped into the same five broad model classes. The
available `Micro-Endo` label was retained and mapped to the Micro topic rather
than excluded. This decision preserved the complete external non-neuronal
reference, but it also means that external Micro performance represents a mixed
microglial/endothelial population rather than pure microglia. Outlier-labeled
nuclei and unmatched cells were excluded. All genomic bins needed by the model
were present in the external data after coordinate alignment.

Two hundred external pseudobulks of 500 cells were generated. Two encoding
strategies were compared. The first summed fixed-threshold single-cell features
directly. The second first pooled methylated and total counts and then activated
the top 40% of methylated and hypomethylated bins within each mixture, matching
the intended treatment of real bulk samples. The percentile-based approach was
made the primary strategy because sequencing depth and signal distributions
differ between single-cell and bulk-like data; sample-relative ranking reduces
dependence on an absolute threshold. The same fixed reference model was used
for both strategies, so the comparison tested preprocessing transfer rather
than retraining.

### Step 4. Cell-type proportion estimation in real bulk methylation

The bulk metadata contained 29 postmortem brain samples. Only S-281 and 5387
were removed according to the predefined exclusion list, leaving 27 samples
aged 8 to 22 years. Brain-region metadata were not used as an additional
exclusion rule. The retained cohort included 16 male and 11 female samples.

Site-level methylated and total counts were aggregated into the same hg38
100-kb bins used for the reference. CpG counts were retained for the 1,229 bins
represented in the selected reference features. Bins with insufficient
coverage were omitted, chromosome Y was excluded, and the top 40% of observed
bins in the methylated and hypomethylated directions were activated separately
for each sample. The percentile encoding was carried forward from external
validation because it was substantially more robust to platform and coverage
differences than direct aggregation of fixed single-cell thresholds.

The fixed reference matrix was applied jointly to all 27 samples using
inferGEx. Joint inference was used so that every sample was analyzed under the
same model and optimization setting. The final run used 150 iterations, which
matched the stable configuration of the original reconstruction workflow and
allowed the sample-specific assignment weights needed for later profile
reconstruction to be estimated together. Topic weights were combined into the
five cell classes and normalized within each sample to produce proportions
that summed to one.

### Step 5. Developmental composition analysis and profile reconstruction

#### Developmental analysis of estimated composition

Estimated cell-type proportions were first examined to determine whether broad
changes in cellular composition could explain developmental variation in the
bulk methylomes. Because the five proportions sum to one, they were analyzed as
compositional measurements rather than independent outcomes. Cell-type-specific
models used a centered log-ratio transformation and tested age, sex, and an
age-by-sex interaction. A repository-adjusted model was included as a
sensitivity analysis because age and tissue source were partly associated in
this cohort. The complete five-part composition was also tested using a global
permutation procedure with 10,000 permutations. Technical measures, including
coverage, postmortem interval, and RNA integrity, were examined for association
with the estimated composition.

This composition analysis was treated as a parallel characterization rather
than the main molecular endpoint. A stable proportion does not mean that a cell
type has a stable methylation profile. Therefore, the pipeline continued to
profile reconstruction even when no broad compositional change was detected.

#### Reconstruction of cell-type-associated feature profiles

The inferGEx assignments from Step 4 were reused to estimate how much of each
encoded bulk feature was associated with each cell-type topic in each sample.
The assigned contribution was normalized by the estimated fraction of that
topic, producing a cell-type-associated feature score. This reconstruction was
performed after deconvolution because bulk methylation is an average across
cell types and can dilute changes that occur in only one cellular population.

The reconstructed score is an inferGEx-derived activation score in arbitrary
units. It is not a directly measured methylation percentage or beta value.
Methylated (`meth`) and hypomethylated (`hypo`) features were retained as
separate primary features, consistent with their definitions during training.
This was an important modification from an intermediate version that collapsed
both directions into one genomic-bin score. Collapsing can simplify a summary,
but it can also obscure whether a developmental association originated from a
methylated or hypomethylated feature. Collapsed-bin results were therefore kept
only as a sensitivity analysis and were not used to choose downstream hormone
candidates.

As a reconstruction check, cell-type fractions recalculated from the
topic-attributed profiles were compared with the stored deconvolution
proportions. Agreement was required before developmental testing was allowed to
continue.

### Step 6. Developmental testing of reconstructed profiles

Reconstructed features were tested separately within each cell type. Features
were required to vary across samples and to be observed in at least five of the
27 samples. The primary model tested continuous age while adjusting for sex. An
age-by-sex model and a repository-adjusted age model were used as secondary
analyses. A categorical developmental contrast compared late
adolescence/young adulthood with childhood while adjusting for sex.

Both continuous age and developmental stage were examined because methylation
development may not be strictly linear. A gradual process can be captured by
the age model, whereas a transition concentrated between childhood and later
adolescence may be detected more clearly by the stage contrast. Feature-wise
models were fitted with limma empirical-Bayes moderation, and p values were
adjusted by the Benjamini-Hochberg method within each cell type and across all
five cell types.

For each cell type, the 100 exact-channel features with the smallest age p
values were retained as a reproducible candidate set for downstream analysis.
These candidates were selected by rank even when they did not reach a strict
genome-wide significance threshold; consequently, downstream analyses are
described as targeted validation or sensitivity analyses rather than new
independent discovery. Heatmaps displayed the 20 strongest methylation-gain and
20 strongest methylation-loss features per cell type. Samples were ordered from
youngest to oldest, developmental-stage boundaries were marked, and feature
rows were ordered by statistical evidence within gain and loss sections.

### Step 7. Validation of reconstructed candidates in direct bulk methylation

The top 100 reconstructed features per cell type were mapped back to their
100-kb genomic bins. Directly measured CpG methylation was then calculated from
the original bulk counts for each candidate bin. This step asked whether the
developmental regions nominated by reconstruction were also detectable in the
measured data before cell-type decomposition.

Direct bulk methylation was tested using a continuous age model and the same
late-stage-versus-childhood contrast used for reconstructed profiles, both
adjusted for sex. A repository-adjusted age model was retained as a sensitivity
analysis. Benjamini-Hochberg correction was applied across coverage-qualified
candidate bins, using a 10% FDR threshold for this targeted validation stage.
The more permissive threshold was used because these were preselected
candidates in a small cohort, while still controlling the expected proportion
of false discoveries.

The direct-bulk analysis was not considered independent replication because
the candidate regions and measured methylation came from the same 27 samples.
Its purpose was instead to confirm that reconstructed candidates corresponded
to real genomic methylation patterns. A positive direct-bulk result also cannot
prove cell-type specificity, because measured bulk methylation remains an
average across all constituent cells.

### Step 8. Hormone-associated DMR and receptor-motif validation

The final step integrated three sources of evidence: top reconstructed
developmental regions, sex-specific hormone-associated DMR lists supplied from
an analysis of hormone levels and bulk methylation, and DNA sequence motifs for
the corresponding hormone receptors. Testosterone and DHEA were linked to AR,
cortisol to NR3C1, estradiol and estrone to ESR1/ESR2, and progesterone to PGR.
All coordinates were required to match the hg38 reference before overlap
analysis.

The 500 top exact-channel reconstructed features were used. If both directional
features from the same bin appeared within one cell type, the feature with the
stronger age evidence represented that bin for motif scanning while its
original channel label was retained. Selected 100-kb bins were scanned on both
DNA strands. The primary candidate definition required a receptor motif to
physically overlap a hormone-associated DMR assigned to the same receptor.
Proximity to a significant hormone-associated CpG was recorded separately and
was not used as the main candidate definition.

Hormones were analyzed individually rather than as hormone pairs. This change
made each result traceable to one hormone, its DMR set, and its receptor motif,
and avoided selecting regions because two hormone trajectories happened to
differ. A nested support plot counted, for each sex-specific hormone list, the
number of unique DMRs overlapping top reconstructed bins, the subset containing
any receptor motif, and the subset containing the hormone-matched receptor
motif.

For the main trajectory visualization, methylation was measured over the full
external hormone-associated DMR intervals that overlapped a matched receptor
motif, rather than over fixed-width motif-centered windows. These DMR intervals
were variable in length because their boundaries were inherited from the
external hormone-DMR calls. Direct CpG methylation was extracted from all 27
bulk samples by summing methylated and total CpG counts within each DMR and
calculating methylation when aggregate coverage was at least 20. Each DMR was
standardized across samples, and standardized values were averaged with equal
weight across unique matched DMRs for each hormone and sample after collapsing
duplicate cell-type annotations. Female and male trajectories were displayed
separately using local-linear smooths over age, and a pooled matched-control
trajectory was shown as a gray reference. The smooth curves were descriptive
visualizations and were not themselves treated as significance tests.

A complementary motif-centered analysis was retained as a sensitivity and
region-level modeling framework. In that analysis, a 2-kb window centered on
each matched motif was paired with a strict genomic background control of the
same length and chromosome. The control was required not to overlap any selected
developmental region, any supplied hormone DMR, or any configured receptor
motif, and the closest available match by CpG content was selected. Models
tested age, sex, and age-by-sex effects in candidate windows and in
candidate-minus-control methylation. Repository-adjusted models were used as
sensitivity analyses, and targeted tests used BH FDR < 0.10.

This final step was designed for biological prioritization, not proof of a
hormone mechanism. Motif occurrence does not establish receptor binding, the
supplied DMR lists were already selected for hormone association, and the
present pipeline did not refit the original hormone-level models. Therefore,
evidence was interpreted as convergence among developmental, DMR, and sequence
annotations rather than as a causal hormone effect.

### Statistical reporting and reproducibility

Broad feature-discovery analyses used a 5% FDR as the main significance level,
whereas the targeted direct-bulk and hormone-validation stages used a 10% FDR.
Nominal p values are reported only as exploratory evidence. All random
procedures used recorded seeds. Parameters and data paths were stored in a
single configuration file. The final analysis used Python 3.11, R 4.5.0,
SpaTM 0.5, and limma 3.66.0. Complete tabular results, fitted objects, quality
checks, and session information were saved under the corresponding results
directories.

## Results and Findings

### Step 1. The reference retained five well-represented brain cell classes

After filtering, the reference contained 4,234 nuclei: 945 excitatory neurons,
670 inhibitory neurons, 449 astrocytes, 1,439 oligodendrocytes, and 731
microglia. The initial 30,000-feature screen was reduced to 1,607 selected
features representing 1,229 unique genomic bins. Because class-specific lists
overlapped, the final union was substantially smaller than 2,500 features.

The directional composition of the selected lists differed by cell type. The
neuronal lists contained more hypomethylated features, particularly inhibitory
neurons, while astrocyte and oligodendrocyte lists contained more methylated
features (Table 1). This distribution supports the decision to retain both
channels rather than impose one common direction on every cell class.

**Table 1. Reference nuclei and selected directional features.**

| Cell class | Retained nuclei | Hypo features in top 500 | Meth features in top 500 |
|---|---:|---:|---:|
| Exc | 945 | 262 | 238 |
| Inh | 670 | 321 | 179 |
| Astro | 449 | 161 | 339 |
| Oligo | 1,439 | 147 | 353 |
| Micro | 731 | 247 | 253 |

### Step 2. The guided model converged and recovered internal pseudobulk composition

The final model ELBO improved from -7.164 to -6.863 and stabilized by the end of
100 iterations (Fig. 1D). The final per-iteration ELBO change approached zero,
which indicated normal convergence rather than divergence or oscillation.

Across 200 held-out pseudobulks, median mixture-level Pearson correlation was
0.935 and median RMSE was 0.062 (Fig. 1A-C). Only three mixtures had a
correlation below 0.5. Per-cell-type correlations were uniformly high, ranging
from 0.993 to 0.996. Excitatory neurons had the lowest RMSE (0.024) and almost
no mean bias. Inhibitory neurons had the largest RMSE (0.098) and a positive
bias of 0.094. Thus, the model systematically assigned about nine percentage
points too much inhibitory signal on average in these internal mixtures. This
bias is important when interpreting absolute inhibitory proportions, even
though the model ranked changes in inhibitory abundance accurately.

**Table 2. Internal and external pseudobulk performance.**

| Validation setting | Median mixture Pearson r | Median mixture RMSE |
|---|---:|---:|
| Internal five-fold validation | 0.935 | 0.062 |
| External bulk-style validation | 0.828 | 0.080 |
| External fixed-threshold aggregation | -0.046 | 0.363 |

### Step 3. Performance transferred to independent donors when bulk-style encoding was used

The external reference retained 6,393 nuclei from three unseen donors after 42
excluded or unmatched cells were removed. It contained 4,024 Exc, 1,698 Inh,
259 Astro, 199 Oligo, and 213 Micro/Endo nuclei. The external and training
datasets shared no donor or cell identifiers, and all 1,229 genomic bins needed
by the model were available.

Using the bulk-style percentile encoding, the 200 external pseudobulks reached
a median Pearson correlation of 0.828 and median RMSE of 0.080 (Fig. 2A-C).
Cell-type correlations remained high: 0.981 for Astro, 0.980 for Micro/Endo,
0.972 for Exc, 0.967 for Inh, and 0.907 for Oligo. The larger errors were not
uniform across cell types. Inhibitory neurons had the highest RMSE (0.154) and
were underestimated by 0.099 on average. Astrocytes were overestimated by
0.091, and Micro/Endo was underestimated by 0.076. These shifts indicate that
the fixed model remained informative across donors and protocols but required
cautious interpretation of absolute class fractions.

Direct aggregation of fixed single-cell encodings failed to recover external
mixture composition (median r = -0.046; RMSE = 0.363). In contrast, pooling raw
counts followed by per-mixture percentile encoding preserved the signal. This
comparison provided direct evidence for using bulk-style encoding in the real
bulk cohort rather than carrying single-cell thresholds into a different data
distribution.

### Step 4. Bulk samples showed consistent but variable cellular composition

The final deconvolution included all 27 retained samples and 1,573 non-Y model
features. The model selected a stable joint inferGEx solution after 150
iterations. Excitatory neurons formed the largest estimated component, with a
mean proportion of 0.290 and a range of 0.210-0.334 (Fig. 3A-B).
Oligodendrocytes were the second largest component (mean 0.235, range
0.193-0.298), followed by inhibitory neurons (mean 0.173), astrocytes (mean
0.160), and microglia (mean 0.143). Excitatory and oligodendrocyte estimates
showed the widest between-sample ranges, whereas inhibitory and astrocyte
fractions were comparatively stable. No sample displayed a single class that
overwhelmed the complete composition.

These values describe model-estimated relative composition and are not direct
cell counts. The external validation supports their use for cohort-level
comparison, while the observed class-specific biases caution against treating
small absolute differences as exact biological percentages.

### Step 5. Broad composition was stable, while reconstruction passed its internal consistency check

The developmental cohort spanned ages 8-22 and included six childhood, 15
mid-adolescent, and six late-adolescent/young-adult samples. In the primary
composition models, no cell type showed an age or sex association after BH
correction (minimum age FDR = 0.911; minimum sex FDR = 0.972; Fig. 4A-B).
Age-by-sex interactions and repository-adjusted age effects were also not
significant. Global tests of the complete composition were negative for age,
sex, age-by-sex interaction, repository-adjusted age, and repository (all
permutation p >= 0.526; Fig. 4C). The CLR ordination likewise showed no clear
age gradient or separation by sex; its first two components explained 74.1%
and 18.9% of compositional variation. No sex-stratified age slope or tested
technical association survived multiple-testing correction (minimum technical
FDR = 0.202; Fig. 4D). Four samples were flagged by the robust compositional
outlier screen for review, but none was removed automatically. Repository
sensitivity coefficients for the single Harvard sample reached FDR < 0.05 in
Astro and Oligo; because that repository level contained only one specimen,
these coefficients cannot distinguish a repository effect from an individual
sample effect and were not interpreted biologically.

Reconstructed topic fractions reproduced the stored deconvolution proportions
with a maximum difference of 5.0 x 10^-16. This effectively exact agreement
confirmed that the stored inferGEx assignments were transferred correctly into
the reconstruction. The reconstructed profiles were therefore advanced to
feature-level developmental testing. Their values remain topic-normalized
scores, not methylation percentages.

### Step 6. Reconstructed profiles contained developmental candidates, with stronger evidence for stage than linear age

After variability filtering, 722 features were tested in each of Exc, Inh,
Astro, and Oligo, and 723 were tested in Micro. Continuous-age models produced
34-54 nominal features per cell type. No feature survived a 5% FDR, although
one oligodendrocyte methylated-channel feature at
chr10:10,800,000-10,900,000 met within-cell FDR < 0.10 (p = 1.0 x 10^-4,
FDR = 0.075) and did not survive global correction (Fig. 5A).

The developmental-stage contrast produced 41-64 nominal features per cell
type. One astrocyte methylated-channel feature at
chr11:75,000,000-75,100,000 survived both within-cell and global 5% FDR
(p = 2.0 x 10^-6; global FDR = 0.0068). Its reconstructed meth-channel score
was lower in late adolescence/young adulthood than in childhood, corresponding
to a reconstructed methylation-loss pattern.

The example trajectories and stage boxplots showed both increasing and
decreasing developmental patterns (Fig. 5B-C). Several candidates appeared to
change mainly between childhood and adolescence rather than at a constant
annual rate, which helps explain why the categorical stage comparison was more
sensitive than the continuous-age model.

The top-100 lists contained 500 cell-type feature slots but only 336 unique
exact-channel features and 335 unique genomic bins. Therefore, some regions
were nominated by more than one cell type. Pairwise sharing was nevertheless
moderate: overlaps ranged from 12 to 31 features, corresponding to Jaccard
indices of 0.064-0.183 (Fig. 5D). The largest overlap was between astrocytes and
oligodendrocytes (31 features), followed by microglia and oligodendrocytes (26
features). Separate cell-type heatmaps retained these shared regions while
making the direction, original channel, age ordering, sex, and developmental
stage visible (Supplementary Figs. S2-S6).

### Step 7. Direct bulk methylation recovered a stage-associated subset of reconstructed candidates

The 500 reconstructed feature slots mapped to 335 unique genomic bins, of which
330 passed direct-bulk coverage requirements. In the continuous-age model,
50/330 bins had nominal p < 0.05, but none reached BH FDR < 0.10 (Fig. S7).
The lowest continuous-age FDR was 0.132.

The developmental-stage comparison provided stronger support: 76/330 bins
were nominally significant and 30/330 reached FDR < 0.10 (Fig. 6A). Two of
these also met FDR < 0.05. All 30 showed higher measured bulk methylation in
late adolescence/young adulthood than in childhood, with adjusted differences
of approximately 1.4-3.0 methylation percentage points. The strongest region
was chr12:114,100,000-114,200,000, nominated by the inhibitory list
(p = 1.3 x 10^-4; FDR = 0.0367).

Recovery was not restricted to one nominating cell class. Seven stage-FDR bins
were represented in the Astro, Exc, and Oligo lists, eight in the Inh list, and
ten in the Micro list; shared bins can contribute to more than one list
(Fig. 6B). Stage boxplots for the 30 recovered regions showed that the result
was generally a shift across developmental groups rather than dependence on a
single sample (Fig. 6C).

These results support a real developmental methylation signal at a subset of
the reconstructed candidates despite dilution in bulk tissue. However, they do
not independently validate cell-type specificity, and the contrast between
reconstructed losses and predominantly positive direct-bulk stage effects
illustrates that bulk and cell-type-associated scores are not interchangeable.

### Step 8. Hormone-receptor overlap prioritized candidate regions but did not establish direct age effects

The 500 direction-specific candidate features became 499 cell-type/bin records
after one within-cell duplicate bin was resolved, representing 335 unique
genomic bins. Motif scanning identified 215,005 sequence matches across these
large candidate intervals. Requiring physical overlap with a
receptor-matched, hormone-associated DMR reduced this to 1,017 strict overlap
records and 703 unique candidate-control pairs across 29
cell-type/receptor/hormone groups. All 703 genomic controls passed the strict
chromosome, length, DMR, developmental-hit, and motif exclusion checks.

The single-hormone support plot showed that the proportion of overlapping DMRs
with a hormone-matched motif differed substantially by hormone (Fig. 7A;
Table 3). AR-linked DMRs showed the strongest matched support. For example,
33/43 female-derived and 106/144 male-derived testosterone DMRs contained a
matched AR motif. DHEA showed similarly high fractions (20/25 female and 56/76
male). Matched support was lower for estradiol, estrone, and progesterone and
was especially limited for cortisol, where 0/14 female-derived and 4/64
male-derived overlapping DMRs contained an NR3C1 motif. Because the supplied
DMR lists differed greatly in size, these counts are most informative as
within-hormone fractions rather than as direct comparisons of absolute bars.

**Table 3. DMR support among top reconstructed developmental bins.**

| Source | Hormone | DMRs overlapping top bins | With any receptor motif | With matched motif | Matched proportion |
|---|---|---:|---:|---:|---:|
| Female | Testosterone | 43 | 36 | 33 | 76.7% |
| Female | DHEA | 25 | 21 | 20 | 80.0% |
| Female | Cortisol | 14 | 11 | 0 | 0.0% |
| Female | Estradiol | 66 | 56 | 16 | 24.2% |
| Female | Estrone | 21 | 18 | 6 | 28.6% |
| Female | Progesterone | 16 | 14 | 6 | 37.5% |
| Male | Testosterone | 144 | 120 | 106 | 73.6% |
| Male | DHEA | 76 | 66 | 56 | 73.7% |
| Male | Cortisol | 64 | 57 | 4 | 6.2% |
| Male | Estradiol | 244 | 208 | 49 | 20.1% |
| Male | Estrone | 56 | 49 | 15 | 26.8% |
| Male | Progesterone | 98 | 87 | 45 | 45.9% |

The DMR-interval trajectory summary used variable-length matched DMRs rather
than fixed windows. After duplicate cell-type annotations were collapsed, the
six hormone panels contained 138 testosterone, 76 DHEA, 64 estradiol, 51
progesterone, 21 estrone, and four cortisol matched DMRs (Fig. 8). DMR lengths
ranged from 78 to 3,840 bp overall, with a median of 735 bp. The local-linear
curves suggested hormone-specific and sex-dependent trajectory shapes, but
confidence depended strongly on the number and age distribution of contributing
samples and DMRs. Cortisol was especially underpowered because only four matched
DMRs contributed to that panel, and several hormone panels showed wide
uncertainty near the edges of the age range.

Across the DMR-interval summary, the matched-control trajectory remained close
to zero with a gradual age-associated increase, whereas several candidate
trajectories deviated from that reference. Testosterone and progesterone showed
female curves that rose during adolescence before returning toward baseline,
while the corresponding male curves were flatter or declined later in the age
range. Estrone showed one of the clearest sex-separated descriptive patterns,
with a male curve peaking around mid-adolescence and declining thereafter and a
female curve increasing into later adolescence. Estradiol and DHEA showed more
subtle or more uncertain sex separation, and cortisol was dominated by wide
uncertainty. These patterns were interpreted as descriptive support for
prioritized hormone-DMR loci, not as direct evidence of measured hormone effects.

The complementary motif-centered 2-kb analysis contained 247 testosterone, 134
DHEA, 54 progesterone, 52 estradiol, nine estrone, and three cortisol candidate
windows after genomic windows shared across cell-type annotations were
collapsed. Cell-type-faceted figures showed that averaging across all candidates
could also hide variation among the nominating cell-type groups (Supplementary
Figs. S8-S13).

No individual direct motif window had an age association or age-by-sex
interaction at FDR < 0.10. At the grouped level, no candidate-minus-control age
effect reached FDR < 0.10; the smallest age FDR was 0.146. Five reconstructed
association records, corresponding to three unique preselected reconstructed
features, met FDR < 0.10 in the targeted reconstructed analysis. These records
reuse the developmental reconstruction data and sometimes repeat the same
feature under more than one hormone annotation, so they are not independent
validation.

Together, the hormone analysis identified regions where developmental ranking,
hormone-associated DMR evidence, and receptor sequence motifs converged. The
strong AR overlap is useful for candidate prioritization, but the absence of
corrected direct-bulk age effects means that the present results do not
demonstrate receptor binding or a hormone-driven developmental mechanism.

### Overall findings

The pipeline produced three main findings. First, the guided methylation model
estimated major cell-type composition accurately in internal pseudobulks and
remained informative in unseen donors when bulk-style encoding was used.
Second, broad estimated cell-type composition was largely stable across the
studied age range, while reconstructed cell-type-associated profiles contained
regional developmental candidates that were more apparent in a stage contrast
than in a strictly linear age model. Third, 30 of these candidate bins showed
developmental-stage differences in directly measured bulk methylation, and a
subset also overlapped hormone-associated DMRs and matched receptor motifs.
The evidence therefore supports a cell-type-informed strategy for prioritizing
developmental methylation regions, while leaving cell-type specificity and
hormonal causality as questions for independent experimental validation.

## Proposed figure organization

The following organization links the manuscript text to the final generated
figures. PDF files with matching stems are available for publication.

| Proposed figure | Final source figure |
|---|---|
| Figure 1A | [Internal true versus estimated proportions](../results/figures/02_training/cv_true_vs_estimated.png) |
| Figure 1B | [Internal per-cell-type Pearson and RMSE](../results/figures/02_training/cv_per_celltype_pearson_rmse.png) |
| Figure 1C | [Internal mixture-level correlations](../results/figures/02_training/cv_mixture_correlations.png) |
| Figure 1D | [Final-model convergence](../results/figures/02_training/final_model_elbo_convergence.png) |
| Figure 2A | [External true versus estimated proportions](../results/figures/03_external_validation/external_bulkstyle_true_vs_estimated.png) |
| Figure 2B | [External per-cell-type Pearson and RMSE](../results/figures/03_external_validation/external_bulkstyle_per_celltype_pearson_rmse.png) |
| Figure 2C | [External cell-type bias](../results/figures/03_external_validation/external_bulkstyle_bias.png) |
| Figure 3A | [Bulk proportions by sample](../results/figures/04_bulk/cell_type_proportions_by_sample.png) |
| Figure 3B | [Bulk proportion distributions](../results/figures/04_bulk/cell_type_proportion_distributions.png) |
| Figure 4A | [Developmental proportion trajectories](../results/figures/05_developmental_proportions/developmental_proportion_trajectories.png) |
| Figure 4B | [CLR age-effect estimates](../results/figures/05_developmental_proportions/developmental_clr_age_effects.png) |
| Figure 4C | [Composition PCA](../results/figures/05_developmental_proportions/developmental_composition_pca.png) |
| Figure 4D | [Composition technical QC](../results/figures/05_developmental_proportions/developmental_technical_qc.png) |
| Figure 5A | [Reconstructed age volcano](../results/figures/06_reconstructed_trajectories/reconstructed_age_volcano.png) |
| Figure 5B | [Top reconstructed age trajectories](../results/figures/06_reconstructed_trajectories/reconstructed_top_age_trajectories.png) |
| Figure 5C | [Top reconstructed stage boxplots](../results/figures/06_reconstructed_trajectories/reconstructed_top_age_stage_boxplots.png) |
| Figure 5D | [Top-feature overlap](../results/figures/06_reconstructed_trajectories/reconstructed_top_feature_overlap.png) |
| Figure 6A | [Direct-bulk stage volcano](../results/figures/07_direct_bulk_validation/direct_bulk_stage_volcano.png) |
| Figure 6B | [Direct-bulk recovery by cell type](../results/figures/07_direct_bulk_validation/direct_bulk_cell_type_recovery.png) |
| Figure 6C | [Recovered direct-bulk regions](../results/figures/07_direct_bulk_validation/direct_bulk_recovered_region_boxplots.png) |
| Figure 7A | [Single-hormone DMR/motif support](../results/figures/08_hormone_validation/single_hormone_dmr_motif_support.png) |
| Figure 7B | [Candidate support by receptor and cell type](../results/figures/08_hormone_validation/hormone_motif_candidate_support.png) |
| Figure 8 | [DMR-interval local-linear trajectories across hormones](../dmr_trajectory_local_linear_all_hormones.png) |
| Supplementary Figures S2-S6 | `reconstructed_feature_heatmap_{cell_type}.png` in `results/figures/06_reconstructed_trajectories/` |
| Supplementary Figure S7 | [Direct-bulk continuous-age volcano](../results/figures/07_direct_bulk_validation/direct_bulk_age_volcano.png) |
| Supplementary Figures S8-S13 | `real_bulk_trajectory_{hormone}.png` in `results/figures/08_hormone_validation/` |
