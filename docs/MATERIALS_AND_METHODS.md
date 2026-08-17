# Materials and Methods

This text describes the analysis implemented in this repository. Numbers in the
final manuscript should be checked against the JSON/TSV outputs from the exact
release run. With the current source data and legacy-equivalent settings, the
reference is expected to contain 4,234 nuclei assigned to five major classes.

## Study overview

Cell-type proportions were inferred from bulk postmortem brain methylation
using a guided topic model trained on an independent single-nucleus methylation
reference. The workflow comprised reference preprocessing and feature
selection, guided topic-model training, held-out internal pseudobulk
validation, final model fitting, independent external pseudobulk validation,
real-bulk encoding and proportion estimation, and developmental analysis of
the estimated cell-type composition. The main molecular branch subsequently
reconstructed cell-type-associated encoded feature profiles, tested their
developmental trajectories, and evaluated prioritized regions using hormone
receptor motifs, external hormone-associated CpGs, and direct bulk CpG counts.
Statistical result generation was separated from figure generation at every
downstream stage.

## Single-nucleus methylation reference

Single-nucleus methylation counts were obtained from GSE130711 and stored in an
MCDS object. The analysis used HCGN counts summarized over non-overlapping
100-kb hg38 genomic bins. Cell labels were read from the accompanying annotation
table. Nuclei were retained when they had an assigned major-class label, a total
encoded signal of at least 100, and belonged to a class represented by at least
20 retained nuclei. The five analyzed classes were excitatory neurons (Exc),
inhibitory neurons (Inh), astrocytes (Astro), oligodendrocytes (Oligo), and
microglia (Micro). No class downsampling was performed during extraction.

For each nucleus and genomic bin, the HCGN methylation fraction was calculated
as the methylated count divided by coverage. Bins with coverage below three
were encoded as zero in both channels. A bidirectional binary representation was
then constructed: the hypomethylated channel was one when the methylation
fraction was below 0.40, and the methylated channel was one when the fraction
was above 0.60. Values in the interval from 0.40 through 0.60 were zero in both
channels. Each genomic bin could therefore contribute two distinct feature rows,
identified by `__hypo` and `__meth` suffixes.

Features active in fewer than 50 nuclei were removed. If more than 30,000
feature rows remained, the 30,000 rows with the largest Bernoulli variance
across nuclei were retained as an initial computational screen.

## Cell-type-discriminative feature selection

Final features were selected independently for each cell class. For feature
\(g\) and class \(k\), an enrichment score was calculated as

\[
s_{gk} = \log_2\left(\frac{p_{g,k}+10^{-3}}
{p_{g,\neg k}+10^{-3}}\right),
\]

where \(p_{g,k}\) is the fraction of class-\(k\) nuclei in which the feature was
active and \(p_{g,\neg k}\) is the corresponding fraction among all other
nuclei. Features active in fewer than 10 nuclei overall were excluded before
ranking. The 500 features with the largest absolute score were retained per
class. Both hypomethylated and methylated channels were eligible for all five
classes. The union of the five class-specific sets formed the model feature
space.

The top-500 setting and all-channel policy must be described as exploratory if
they were chosen after comparing alternative policies or feature counts. The
code fixes them before cross-validation and final fitting, but code order alone
does not make a historically data-driven choice prespecified.

## Guided topic-model training

The selected sparse feature-by-nucleus matrix was modeled with SpaTM's guided
topic model (GTM). The known major cell class was supplied as the guidance
label, and one topic was fitted per cell class. Balanced guidance was enabled.
The model was run for a maximum of 100 iterations with a convergence threshold
of \(10^{-8}\), a burn-in of one iteration, random gamma initialization, and
eight computational threads. Topics were matched across model fits by their
cell-class names rather than by numeric column position. The fitted
topic-feature distribution, denoted \(\phi\), was the reference used for
deconvolution.

## Cross-validation of cell-type proportions

Nuclei were assigned to five folds by stratified random allocation within each
cell class using seed 42. For each fold, GTM was fitted using only the other four
folds. Forty synthetic mixtures were then generated from the held-out fold.
Mixture compositions were drawn from a symmetric Dirichlet distribution with
concentration parameter 1.0. Each mixture contained 500 sampled nuclei, with a
minimum of five nuclei per class; sampling with replacement was allowed.

The held-out encoded counts were summed within each mixture and topic
proportions were inferred using the fold-specific \(\phi\). Estimated and known
cell fractions were compared using per-mixture Pearson correlation and root
mean squared error (RMSE), and per-class correlation, RMSE, and bias across
mixtures. The fold-specific GTM did not use held-out nuclei during model
fitting. However, feature selection was performed once on the complete
reference before fold assignment; the analysis is therefore not fully nested
and may retain feature-selection leakage.

## Final reference model

After internal validation, GTM was refitted using all retained reference nuclei.

## Independent external validation of cell-type proportions

The final model was fixed before external analysis and was evaluated without
retraining or calibration on 6,435 nuclei from three donors absent from the
training reference. The training donors were UMB5577 and UMB5580. The external
donors were UMB4540 (middle frontal gyrus, snmC-seq), NDARKD326LNK (BA10,
snmC-seq), and NDARKJ183CYT (BA10, snmC-seq2). Both cell-ID and donor-ID audits
found zero overlap between the training and external datasets.

The donor tokens embedded in the downloaded MCDS identifiers for the two NDARK
specimens disagreed with the age-to-donor assignments in the specimen metadata
and annotation table. Before annotation matching, these tokens were normalized
using the metadata assignments (58 years to NDARKD326LNK and 25 years to
NDARKJ183CYT); an extra `_NA_` library token present only in the MCDS identifiers
was also removed. The original and normalized identifiers were retained in the
cell audit table. This deterministic normalization changed 3,651 identifiers.

Fine labels beginning with `Exc_`, `Inh_`, `NonN_Astro_`, and `NonN_Oligo_`
were mapped to Exc, Inh, Astro, and Oligo, respectively. The
`NonN_Micro-Endo_TYROBP` class was retained and mapped to Micro; this class
combines microglial and endothelial identities and is therefore reported as
Micro/Endo. Forty-one Outlier nuclei and one nucleus without a matched label
were excluded. The final external reference comprised 6,393 nuclei: 4,024 Exc,
1,698 Inh, 259 Astro, 199 Oligo, and 213 Micro/Endo. Retained donor counts were
2,766 for UMB4540, 2,334 for NDARKD326LNK, and 1,293 for NDARKJ183CYT.

External CGN methylated and coverage counts were aligned by hg38 100-kb
coordinates to the HCGN genomic-bin feature space used by the model. CGN and
HCGN denote the same non-CpG trinucleotide context in these source formats.
The two full MCDS objects shared 30,946 genomic bins; all 1,229 bins underlying
the 1,607 trained feature rows were present. External cells were encoded using
the training coverage threshold of three and fixed single-cell thresholds below
0.40 for the hypomethylated channel and above 0.60 for the methylated channel.
Chromosome Y features were removed before inference, leaving 1,573 feature rows
and matching the intended bulk workflow.

Two hundred external pseudobulks of 500 cells were generated with seed
20260730. Class compositions were drawn from a symmetric Dirichlet distribution
with concentration 1.0 and constrained to at least five cells per class.
Sampling with replacement was used.

The primary external analysis reproduced the intended bulk application. Raw
methylated and coverage counts were aggregated across the cells sampled into
each mixture. Bins with total coverage below 10 were omitted, and the top 40%
most hypomethylated and top 40% most methylated bins were activated in their
respective channels. Cell-type proportions were then estimated with inferGEx
and the unchanged final topic-feature matrix. Alpha values of 0.1, 1.0, and
10.0 were tried in order for each mixture, with escalation only after a
non-finite result.

As a platform-sensitivity analysis, the fixed-threshold single-cell features
were also summed directly within each pseudobulk and analyzed with
`inferTopics`. This secondary test evaluates whether the single-cell encoding
transfers without the percentile normalization used for bulk samples.

For both methods, estimated fractions were compared with known sampled
fractions using Pearson correlation and RMSE across the five classes within
each mixture. Pearson correlation, RMSE, and mean bias were also calculated
across mixtures for each cell type. This analysis evaluates cell-type
proportion transfer to unseen donors and different sequencing protocols. The
combined external Micro/Endo label and synthetic pseudobulk construction limit
interpretation as validation of pure microglial abundance or native bulk tissue.

## Real-bulk encoding and cell-type proportion estimation

The bulk metadata contained 29 samples. Two prespecified samples, S-281 and
5387, were excluded, yielding 27 retained samples. No sample was removed on the
basis of the `region_primary` field. Retained sample identifiers were required
to be unique and present, in a consistent order, in the methylated-count and
total-count header for every analyzed chromosome.

Site-level methylated and total counts were streamed chromosome by chromosome.
Sites whose trinucleotide context contained CG were assigned to the same 100-kb
genomic bins used in the single-cell reference. Counts were summed only for the
1,229 genomic bins represented by the final selected features. Chromosome Y was
excluded as configured. A cache contract containing the ordered sample IDs,
selected-feature checksum, chromosome set, and bin width was used to prevent
reuse of an incompatible partial cache.

For each bulk sample, bins with coverage below 10 were excluded.
Hypomethylation score was defined as one minus
the methylation fraction and methylation score as the methylation fraction. The
top 40% of observed bins for each score were activated in the corresponding
channel. Thresholds were calculated separately for every sample and recorded.
Feature row order was required to match the final \(\phi\) exactly.

The fixed final \(\phi\) matrix was restricted to the same retained features,
made nonnegative, and column-normalized. All 27 retained bulk samples were
supplied jointly to one unguided inferGEx analysis for 150 iterations using
four threads. Candidate alpha values of 0.1, 1, and 10 were evaluated in that
order for the complete cohort, and the first value yielding finite assignments
for every sample was retained. In this dataset, alpha 10 was required. Topic-
assigned signal was summed by the five model cell types and normalized within
each sample to obtain proportions summing to one. The raw inferGEx assignments,
sample-by-cell-type proportion tables, cohort-level alpha choice, and feature-
activation diagnostics were stored. Visualization was performed in a separate
script using only the stored tables. Feature profiles were not reconstructed
during proportion estimation; reconstruction was performed subsequently from
the saved inferGEx assignments as described below.

If the 40% threshold was selected after comparing 25% and 40% encodings, that
choice is a tuning decision and should be disclosed. Sensitivity results across
reasonable percentile thresholds are preferable to presenting 40% as
prespecified.

## Supplementary developmental analysis of estimated cell-type composition

This analysis was a parallel, supplementary characterization of the estimated
cell-type proportions. It was not used to select reconstructed methylation
features or hormone-motif candidates; the main molecular-analysis branch
proceeded directly from deconvolution to profile reconstruction.

Developmental analyses used the stored deconvolution results for all 27
retained bulk samples; no additional sample was excluded at this stage. The
five estimated fractions were ordered consistently as Exc, Inh, Oligo, Astro,
and Micro. Because these fractions are nonnegative and constrained to sum to
one, they were analyzed as compositional data rather than as five independent
outcomes. Any zero fraction was replaced by $10^{-6}$, after which the five
fractions were renormalized to sum to one. Cell-type-specific analyses used the
centered log-ratio (CLR) transformation,

\[
\operatorname{CLR}(x_{ik}) = \log(x_{ik}) -
\frac{1}{K}\sum_{j=1}^{K}\log(x_{ij}),
\]

where $x_{ik}$ is the estimated fraction of class $k$ in sample $i$ and
$K=5$. A sequential isometric log-ratio (ILR) basis was used for global tests
of the complete composition. This orthonormal representation contains four
coordinates and avoids the linear dependence among the five raw fractions.

The primary cell-type-specific model regressed each CLR abundance on centered
age and sex. Sex was encoded with male as the reference level. An exploratory
model added the age-by-sex interaction. Because age was strongly associated
with tissue repository in this cohort, a sensitivity model additionally
included repository as a categorical covariate. Repository-adjusted estimates
were interpreted cautiously because several repositories contributed only one
sample and age and repository were not independently balanced. Age slopes were
also estimated separately within female and male samples as descriptive
secondary analyses.

Ordinary least-squares coefficients were reported with HC3
heteroskedasticity-consistent standard errors and two-sided t tests. Within
each model and coefficient family, cell-type-specific p values were adjusted
by the Benjamini-Hochberg procedure. Annual age-effect estimates and 95%
confidence intervals were retained on the CLR scale. These effects therefore
describe change in a cell type relative to the geometric mean of the complete
cell-type composition, not an absolute change in cell count.

Global age, sex, age-by-sex, repository-adjusted age, and repository effects
were tested jointly across the four ILR coordinates. For each term, a reduced
model excluding that term was compared with the corresponding full model using
a residual-permutation pseudo-F test with 10,000 permutations and seed
20260803. The permutation p value included a plus-one correction in both its
numerator and denominator.

Potential technical associations were examined by Spearman correlation of each
CLR abundance with total coverage, number of observed bins, number and fraction
of active model features, postmortem interval, and RNA integrity number. A
sample was flagged for review when any CLR coordinate had an absolute
median/MAD-based robust z score greater than 3.5. Flags were reported as
diagnostics and did not trigger automatic exclusion. Plots were generated in a
separate script from the stored statistical tables and used the same fixed
cell-type colors as all preceding pipeline stages.

Age and sex were available as specimen metadata, but hormone concentrations
were not. Consequently, this stage evaluates developmental and sex-associated
variation in estimated composition and does not constitute a direct hormone
analysis.

## inferGEx reconstruction of cell-type-associated feature profiles

Reconstruction reused the sample-specific inferGEx gamma assignments returned
by the joint bulk analysis. inferGEx was not rerun, and the cohort-level alpha
selected in the proportion-estimation stage was retained. For encoded
feature $g$, cell-type topic $k$, and sample $s$, the topic-attributed
contribution was calculated by summing the encoded feature signal over all
inferGEx assignment records for feature $g$, weighted by the corresponding
unnormalized gamma weight for topic $k$. The reconstructed feature score was the
topic-attributed contribution divided by the inferred fraction of topic $k$
in sample $s$. Chromosome Y features were excluded using the same rule as in
bulk deconvolution.

Topic fractions recalculated from the contribution matrices were required to
reproduce the stored deconvolution proportions within $10^{-8}$. Because
inferGEx gamma rows are unnormalized weights, topic contributions were not
expected or required to sum to the encoded bulk feature vector; this discrepancy
was retained as a diagnostic only. The contribution matrices, topic-normalized
profiles, reconstructed fractions, and sample-level diagnostics were saved
before any developmental testing.

These reconstructed values are inferGEx topic-normalized scores derived from
the binary percentile encoding; they are not directly observed CpG beta values.
The primary analysis retained the exact direction-specific features used to
train the model. Thus, `__meth` and `__hypo` features from the same genomic bin
remained separate, and their reconstructed scores were neither inverted nor
averaged. A positive coefficient for a methylated-channel feature denotes an
increase in methylation-associated activation, whereas a positive coefficient
for a hypomethylated-channel feature denotes an increase in
hypomethylation-associated activation. For cross-channel directional summaries
only, a methylation-direction coefficient was derived by retaining the fitted
coefficient for `__meth` features and reversing its sign for `__hypo` features;
this operation did not alter test statistics or p values.

Collapsed genomic-bin scores were retained only as a sensitivity analysis. For
that secondary representation, scores were bounded to the interval from zero
to one, hypomethylated-channel scores were transformed as one minus the bounded
score, and available channels for the same genomic bin were averaged. These
collapsed results were not used to define the primary volcano plot or select
hormone-motif candidates.

## Developmental testing of reconstructed profiles

Within each cell type and feature space, features were retained when the
underlying reconstructed signal was nonzero in at least five samples and the
analyzed score had a standard deviation of at least 0.01. The
primary limma model included centered chronological age and sex. A separate
model tested the age-by-sex interaction, and a sensitivity model additionally
adjusted the age association for tissue repository. A prespecified
developmental-stage contrast compared late adolescence/young adulthood with
childhood while adjusting for sex. Empirical-Bayes moderation with intensity
trend estimation was applied to all feature-wise models.

Benjamini-Hochberg correction was performed within each cell type and again
globally across the five cell types for every combination of feature space,
model, and coefficient. The 100 exact direction-specific features with the
smallest primary age p values within each cell type were stored as candidates
for visualization and downstream hormone-motif analysis. Candidate trajectories
and heatmaps were generated by a separate plotting script using only stored
sample-level values.
Because downstream regions were selected using the same developmental data,
their trajectory plots are descriptive and not independent replication.

For heatmap visualization, the 20 features with the smallest age-association p
values were selected separately among methylation-gain and methylation-loss
features in each cell type. A separate heatmap was generated for each of the
five cell types. Reconstructed feature scores were standardized to row z scores,
samples were ordered from youngest to oldest without column clustering, and
features were split into methylation-gain and methylation-loss groups. Within
each group, features were ordered by decreasing negative base-10 logarithm of
the age-association p value; row clustering was not applied. Column annotations
encoded continuous age, developmental stage, and sex. Row annotations displayed
methylation direction, the original `meth` or `hypo` feature channel, and the
negative base-10 logarithm of the age-association p value. Vertical separators
marked the transitions from childhood to mid-adolescence and from
mid-adolescence to late adolescence/young adulthood.

## Hormone-receptor motif and direct bulk methylation validation

Hormone validation was conditional on confirming that the external
hormone-associated CpG coordinates used the same genome assembly as the hg38
trained feature space. The pipeline stopped before interval overlap when that
assembly was absent, unverified, or discordant. The external male- and
female-reference files were converted to long format by retaining records
marked significant for each supplied hormone. Testosterone and DHEA were
mapped to AR, cortisol to NR3C1, estradiol and estrone to ESR1 and ESR2, and
progesterone to PGR.

The top 100 direction-specific reconstructed developmental features per cell
type were mapped to their genomic coordinates and scanned against the
configured hormone-receptor position-frequency matrices. When both channels
from the same genomic bin occurred among the selected features for one cell
type, the feature with the smaller age-association p value represented that bin
for motif scanning; its complete feature identifier and channel were retained
in the candidate table. A pseudocount of
0.8 was added before conversion to log-odds position-weight matrices, and both
DNA strands were searched at a minimum relative motif score of 0.85. A primary
candidate required the genomic motif interval to overlap an external
hormone-associated DMR mapped to the same receptor. Each DMR was defined by the
interval identifier supplied in the external male- or female-reference file
and was required to contain at least one CpG marked significant for the mapped
hormone. Motif proximity within 500 bp of a receptor-matched significant CpG
was retained as a separate sensitivity analysis and was not used to define the
primary candidate set.

For descriptive support visualization, external DMRs were considered
separately for each hormone and source sex. Each unique DMR was counted once
when it overlapped any selected reconstructed developmental bin. Nested subsets
then counted DMRs containing any configured receptor motif within the selected
bin and DMRs containing the receptor motif matched to that hormone. Hormones
were summarized individually rather than as pairwise contrasts. Corresponding
counts of unique reconstructed bins were retained in the supporting table after
collapsing duplicate cell-type annotations.

For the main trajectory visualization, methylation was measured over the full
external hormone-associated DMR intervals that overlapped a matched receptor
motif, rather than over fixed-width motif-centered windows. These DMRs were
therefore variable in length. CpG-context methylated and total counts were
extracted directly from the original bulk files for the same 27 retained
samples, summed within each DMR, and converted to methylation when aggregate
coverage was at least 20. Thus, the validation trajectories were based on
observed real-bulk CpG methylation rather than reconstructed feature scores.
Each DMR was standardized across samples, and standardized values were averaged
with equal weight across unique matched DMRs for each hormone and sample after
collapsing duplicate cell-type annotations. Female and male candidate
trajectories were displayed separately using local-linear smooths over age, and
a pooled matched-control trajectory was shown as a gray dot-dashed reference.
The smooth curves were descriptive visualizations and were not themselves
treated as significance tests. Hormones were summarized individually rather than
as pairwise contrasts.

A complementary motif-centered analysis was retained as a sensitivity and
region-level modeling framework. For each candidate, a 2-kb window centered on
the motif was paired with a 2-kb genomic background window on the same
chromosome. The control search space excluded every developmental feature
interval selected for motif analysis and every hormone-associated DMR in either
external sex-specific file. Candidate controls were then scanned against all
configured receptor motifs using the same relative-score threshold as the
candidate scan, and any motif-positive window was rejected. Controls were
selected from up to eight eligible windows identified during 10,000 random
search attempts and were matched to the candidate by minimizing the absolute
difference in sequence CpG count. Windows with more than 10% ambiguous
reference bases and windows overlapping a control already assigned to another
candidate were also rejected. Control selection was deterministic under seed
20260617. Candidates without an eligible control were not advanced. HC3-robust
models tested direct motif-window methylation and paired motif-minus-control
methylation as functions of centered age, sex, and their interaction.
Repository-adjusted age models were retained as sensitivity analyses, and p
values were corrected by the Benjamini-Hochberg method within each coefficient
family.

This procedure provides targeted overlap and trajectory support for
developmental candidates. The external CpG files were themselves selected for
hormone association, and the target specimens lacked measured hormone
concentrations. The analysis therefore does not estimate a hormone effect,
demonstrate receptor occupancy, or constitute an independent test of the
original age association.

## Reproducibility and software

All parameters and source paths were stored in a single YAML configuration.
Sparse matrices were stored in SciPy NPZ format, tabular results as TSV or JSON,
and fitted R objects as RDS. Random seeds and immutable fold assignments were
saved. Model stages recorded R `sessionInfo()`. Python and R dependencies are
listed in `environment.yml`; the exact SpaTM version used for the release run
must be added to the manuscript and software archive from the recorded session
information.
