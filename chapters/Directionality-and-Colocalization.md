Chapter 12: Directionality and Colocalization
================

# Two questions that ordinary MR does not settle

Suppose an MR analysis suggests that exposure X affects outcome Y. Two
important questions remain:

1.  Is the direction really X to Y rather than Y to X?
2.  At an important genetic region, do X and Y share the same causal
    variant, or are two nearby variants creating the appearance of a
    shared signal?

These questions are related but different.

- **Directionality analysis** examines which trait is more likely to
  come earlier in the causal pathway.
- **Colocalization analysis** examines whether two regional association
  patterns are consistent with a shared causal variant.

Neither analysis replaces the three core MR assumptions. They add
different pieces of evidence.

# Part I: Establishing direction

# Why direction can remain uncertain

Genetic variants are assigned before disease develops, so ordinary
reverse causation cannot change a person’s inherited genotype. However,
the interpretation of the genetic association can still point in the
wrong causal direction.

Possible reasons include:

- Variants selected for X are actually more strongly related to Y.
- X may be a consequence or biomarker of Y rather than its cause.
- The same variants influence both traits through horizontal pleiotropy.
- One trait is measured much less reliably than the other.
- Binary-trait ascertainment changes the observed association scale.
- Winner’s curse inflates discovery associations.
- The selected phenotype does not represent the intended biological
  exposure.

Therefore, “genes come first” does not automatically identify which
phenotype comes first.

# Steiger directionality testing

## The basic principle

If the true pathway is:

``` text
Genetic instruments -> Exposure X -> Outcome Y
```

then the instruments should usually explain more variation in X than in
Y.

Steiger directionality compares:

``` text
R2_GX = variation in X explained by the instruments
R2_GY = variation in Y explained by the same instruments
```

The basic interpretation is:

| Comparison | Direction supported by the test |
|:---|:---|
| `R2_GX > R2_GY` | X to Y is more consistent with the data |
| `R2_GY > R2_GX` | Y to X, phenotype misspecification or invalid instruments should be considered |
| Similar values | Direction may be uncertain |

This is a directionality check, not proof of causation.

## A simple analogy

Imagine a lamp controlled by a dimmer switch.

- The switch directly explains a large change in electrical input.
- The change in room brightness occurs downstream.

If the “switch” appears to explain more variation in brightness than in
electrical input, perhaps the variables were measured differently, the
pathway was labelled incorrectly or another mechanism is involved.

# A worked Steiger example

The fictional table below contains the proportion of variance explained
by five instruments in an exposure and outcome.

``` r
steiger_dat <- data.frame(
  SNP = paste0("rs", 501:505),
  R2_exposure = c(0.012, 0.009, 0.015, 0.010, 0.011),
  R2_outcome = c(0.003, 0.002, 0.004, 0.003, 0.002)
)

steiger_dat
```

    ##     SNP R2_exposure R2_outcome
    ## 1 rs501       0.012      0.003
    ## 2 rs502       0.009      0.002
    ## 3 rs503       0.015      0.004
    ## 4 rs504       0.010      0.003
    ## 5 rs505       0.011      0.002

``` r
total_R2_exposure <- sum(steiger_dat$R2_exposure)
total_R2_outcome <- sum(steiger_dat$R2_outcome)

data.frame(
  trait = c("Exposure X", "Outcome Y"),
  variance_explained = c(total_R2_exposure, total_R2_outcome)
)
```

    ##        trait variance_explained
    ## 1 Exposure X              0.057
    ## 2  Outcome Y              0.014

The instruments explain 5.7% of variation in X and 1.4% in Y. This
pattern supports X to Y under the assumptions of the test. Summing
SNP-level R-squared values in this teaching example assumes that the
instruments are independent.

<div class="figure" style="text-align: center">

<img src="Directionality-and-Colocalization_files/figure-gfm/steiger-figure-1.png" alt="Figure 1. Steiger directionality concept using fictional data. The instruments explain more variance in the proposed exposure than in the outcome, which is more consistent with X causing Y than Y causing X under the test assumptions."  />
<p class="caption">

Figure 1. Steiger directionality concept using fictional data. The
instruments explain more variance in the proposed exposure than in the
outcome, which is more consistent with X causing Y than Y causing X
under the test assumptions.
</p>

</div>

## Estimating R-squared for a quantitative trait

For a biallelic SNP and a standardized quantitative phenotype, a
simplified approximation is:

``` text
R-squared approximately equals:

2 * effect-allele frequency * (1 - effect-allele frequency) * beta^2
```

This assumes the phenotype variance is one. For a phenotype in natural
units, trait variance must be handled appropriately.

For binary outcomes, R-squared estimation is more complicated. It
depends on quantities such as case fraction, population prevalence,
sample size and the scale used for the association. Use a method
designed for binary traits rather than applying the simple quantitative
formula blindly.

# Steiger filtering and Steiger testing

The terms are related but not identical.

- **Steiger filtering:** removes individual variants that explain more
  variance in the outcome than in the proposed exposure.
- **Steiger directionality testing:** evaluates whether the combined
  pattern supports the proposed direction.

Filtering can remove variants inconsistent with the proposed direction,
but it must not be used only because it produces a preferred result.
Record every filtered SNP and report results before and after filtering.

# Running directionality analysis with TwoSampleMR

After harmonization, a common workflow is:

``` r
library(TwoSampleMR)

direction_result <- directionality_test(harmonized_dat)
direction_result
```

The function needs or approximates SNP–trait correlations. Check
messages carefully. If correlations are calculated under assumptions
that both traits are quantitative when one is binary, prepare the
required information correctly before interpretation.

Steiger filtering can be performed with:

``` r
filtered_dat <- steiger_filtering(harmonized_dat)

table(filtered_dat$steiger_dir)

analysis_after_filtering <- mr(
  subset(filtered_dat, steiger_dir)
)
```

Package interfaces and required columns can change. Record the package
version and inspect the current documentation.

# Limitations of Steiger directionality

## Unequal measurement error

If X is measured poorly and Y is measured accurately, the instruments
may appear to explain less variation in X even when X truly causes Y.

This is especially important when comparing different technologies, such
as:

- DNA methylation versus gene expression.
- Self-reported behaviour versus a laboratory biomarker.
- A noisy clinical score versus a precisely measured protein.

## Binary traits and ascertainment

Case-control sampling alters the observed variance structure. Disease
prevalence and case proportion must be handled appropriately.

## Horizontal pleiotropy

A variant may explain outcome variation through another pathway, making
`R2_GY` unexpectedly large.

## Winner’s curse

Exposure associations selected from the discovery GWAS may be
overestimated, artificially favouring the exposure-to-outcome direction.

## Different sample sizes

Precision and R-squared estimation may differ across studies. A larger
outcome GWAS can detect associations that appear weak in a smaller
exposure GWAS.

## Similar traits

For highly related or reciprocally connected phenotypes, the
variance-explained difference may be small and unstable.

Use measurement-error sensitivity analysis when direction is central to
the conclusion.

# Bidirectional Mendelian randomization

## The design

Bidirectional MR performs two separate analyses:

``` text
Analysis A: instruments for X -> test X on Y
Analysis B: instruments for Y -> test Y on X
```

It is not one analysis with the labels reversed. Each direction requires
its own instrument selection, harmonization, strength assessment and
sensitivity analyses.

<div class="figure" style="text-align: center">

<img src="Directionality-and-Colocalization_files/figure-gfm/bidirectional-design-figure-1.png" alt="Figure 2. Bidirectional MR requires two separately designed analyses. Exposure instruments answer X to Y; outcome instruments answer Y to X. Each direction has its own validity assumptions."  />
<p class="caption">

Figure 2. Bidirectional MR requires two separately designed analyses.
Exposure instruments answer X to Y; outcome instruments answer Y to X.
Each direction has its own validity assumptions.
</p>

</div>

## Possible result patterns

| X to Y analysis | Y to X analysis | Cautious interpretation |
|:---|:---|:---|
| Supported | Not supported | Evidence is more consistent with X preceding Y |
| Not supported | Supported | Evidence is more consistent with Y preceding X |
| Supported | Supported | Reciprocal effects, shared biology or pleiotropy should be investigated |
| Not supported | Not supported | No clear causal direction, insufficient power or invalid instruments |

“Supported” means the effect estimate, uncertainty, assumptions and
sensitivity evidence are collectively credible—not merely that P is
below 0.05.

## Common bidirectional-MR mistakes

- Using X instruments for both directions.
- Selecting Y instruments from the same discovery associations used as
  outcomes without considering bias.
- Failing to remove overlapping or correlated instrument sets.
- Ignoring phenotype-definition differences.
- Interpreting two significant directions as proof of a feedback loop.
- Comparing P values instead of effect estimates, units and precision.
- Skipping colocalization when cis-regional signals are used.

# Part II: Establishing whether signals are shared

# Why an overlapping locus is not enough

Suppose gene expression and disease are both associated with a region on
chromosome 6. Their lead SNPs may be the same or highly correlated.

This can happen in two ways.

## Shared causal variant

``` text
One causal variant -> gene expression
                  -> disease
```

## Different causal variants in linkage disequilibrium

``` text
Causal variant A -> gene expression
       correlated through LD
Causal variant B -> disease
```

In the second situation, nearby correlated variants make the regional
peaks look similar even though the underlying causal variants differ.

This is sometimes called **LD confounding**. It is particularly
important for cis-MR using eQTL, pQTL or drug-target instruments.

# What colocalization asks

Colocalization evaluates the pattern of association across a dense set
of variants in one genomic region.

The question is:

> Are the two association patterns more consistent with the same causal
> variant or with different causal variants?

It uses far more regional information than comparing only the two lead
SNPs.

<div class="figure" style="text-align: center">

<img src="Directionality-and-Colocalization_files/figure-gfm/regional-signal-figure-1.png" alt="Figure 3. Fictional regional association patterns. In the upper panels, both traits peak around the same location. In the lower panels, the traits peak at different positions despite occupying the same broad region."  />
<p class="caption">

Figure 3. Fictional regional association patterns. In the upper panels,
both traits peak around the same location. In the lower panels, the
traits peak at different positions despite occupying the same broad
region.
</p>

</div>

These curves are teaching illustrations, not formal colocalization
results.

# The five coloc hypotheses

The commonly used `coloc.abf()` framework evaluates five mutually
exclusive regional hypotheses under its model.

| Hypothesis | Meaning                                                        |
|:----------:|:---------------------------------------------------------------|
|     H0     | Neither trait is associated in the region                      |
|     H1     | Only trait 1 is associated                                     |
|     H2     | Only trait 2 is associated                                     |
|     H3     | Both traits are associated, but with different causal variants |
|     H4     | Both traits are associated and share a causal variant          |

The output gives posterior probabilities:

``` text
PP.H0, PP.H1, PP.H2, PP.H3 and PP.H4
```

They sum to approximately one.

## The most important comparison

When there is good evidence that both traits are associated in the
region:

- High `PP.H4` supports a shared causal variant.
- High `PP.H3` supports different causal variants.

If H0, H1 or H2 receives substantial probability, the data may not
establish that both regional signals exist. A low `PP.H4` then should
not automatically be interpreted as strong evidence for distinct causal
variants.

# Example posterior patterns

The following values are fictional but illustrate how to read the
hypotheses.

``` r
posterior_examples <- data.frame(
  hypothesis = paste0("H", 0:4),
  shared_pattern = c(0.01, 0.02, 0.02, 0.08, 0.87),
  distinct_pattern = c(0.01, 0.02, 0.03, 0.88, 0.06)
)

posterior_examples
```

    ##   hypothesis shared_pattern distinct_pattern
    ## 1         H0           0.01             0.01
    ## 2         H1           0.02             0.02
    ## 3         H2           0.02             0.03
    ## 4         H3           0.08             0.88
    ## 5         H4           0.87             0.06

<div class="figure" style="text-align: center">

<img src="Directionality-and-Colocalization_files/figure-gfm/posterior-figure-1.png" alt="Figure 4. Fictional coloc posterior probabilities. The left pattern supports H4, a shared causal variant. The right pattern supports H3, two different causal variants. These are illustrative values rather than output from the regional curves above."  />
<p class="caption">

Figure 4. Fictional coloc posterior probabilities. The left pattern
supports H4, a shared causal variant. The right pattern supports H3, two
different causal variants. These are illustrative values rather than
output from the regional curves above.
</p>

</div>

## Is PP.H4 above 0.80 enough?

A threshold such as 0.80 or 0.90 is commonly used as a reporting rule,
but it is not a universal law.

Interpretation depends on:

- Strength of both regional associations.
- Number and density of shared variants.
- Region definition.
- Prior probabilities.
- Presence of multiple causal signals.
- Accuracy of effect estimates and LD information.
- Whether the decision was pre-specified.

Report all five posterior probabilities rather than only `PP.H4`.

# What colocalization does not prove

High `PP.H4` supports a shared causal variant under the model. It does
**not** distinguish these possibilities:

``` text
Shared variant -> Exposure -> Outcome

Shared variant -> Exposure
             \-> Outcome through another pathway

Shared variant -> Exposure and Outcome independently
```

Therefore, colocalization does not prove:

- Causal direction.
- Mediation through the exposure.
- Absence of horizontal pleiotropy.
- That the nominated gene is the causal gene.
- That an intervention on the exposure will change the outcome.

MR and directionality evidence are still required.

# Preparing data for colocalization

## Select one genomic region

Each input should represent one trait in one genomic region, such as a
locus bounded by recombination hotspots or a justified window around an
association signal.

Do not provide:

- A whole genome as one region.
- A whole chromosome as one region.
- Only genome-wide significant SNPs.
- Only the lead SNP and its closest proxies.

Use dense coverage of variants available in both datasets. Significance
filtering removes the regional association pattern that colocalization
needs.

## Essential fields

The preferred inputs commonly include:

| Field      | Meaning                                                   |
|:-----------|:----------------------------------------------------------|
| `beta`     | SNP effect estimate                                       |
| `varbeta`  | Variance of beta, calculated as `SE^2`                    |
| `snp`      | Variant identifier                                        |
| `position` | Genomic coordinate                                        |
| `type`     | `"quant"` for quantitative or `"cc"` for case-control     |
| `N`        | Sample size                                               |
| `MAF`      | Minor-allele frequency when required                      |
| `sdY`      | Standard deviation for a quantitative trait when required |
| `s`        | Proportion of cases for a case-control trait              |
| `LD`       | Signed SNP correlation matrix for SuSiE-based analysis    |

## Quality-control checks

- Same genome build.
- Same chromosome and region.
- Correct variant identity.
- One row per biallelic variant.
- Dense shared SNP set.
- Accurate beta and SE.
- Compatible alleles and frequencies.
- No accidental P-value filtering.
- Trait type correctly specified.
- Sample size and case fraction correctly supplied.
- LD matrix matched to SNP order and ancestry when required.

For signed LD methods, allele orientation between summary statistics and
the LD matrix is essential.

# Running coloc.abf in R

The following template uses a quantitative exposure and a case-control
outcome. Replace every placeholder with real regional data.

`coloc` datasets are lists, not ordinary data frames.

``` r
library(coloc)

# exp_region and out_region must contain the same SNPs in the same order
stopifnot(identical(exp_region$SNP, out_region$SNP))

dataset_exposure <- list(
  beta = exp_region$beta,
  varbeta = exp_region$se^2,
  snp = exp_region$SNP,
  position = exp_region$position,
  MAF = exp_region$MAF,
  N = 50000,
  sdY = 1,
  type = "quant"
)

dataset_outcome <- list(
  beta = out_region$beta,
  varbeta = out_region$se^2,
  snp = out_region$SNP,
  position = out_region$position,
  MAF = out_region$MAF,
  N = 80000,
  s = 20000 / 80000,
  type = "cc"
)

check_dataset(dataset_exposure)
check_dataset(dataset_outcome)

coloc_result <- coloc.abf(
  dataset1 = dataset_exposure,
  dataset2 = dataset_outcome,
  p1 = 1e-4,
  p2 = 1e-4,
  p12 = 1e-5
)

coloc_result$summary
head(coloc_result$results)
```

The prior values shown are common software defaults or examples, not
automatically correct for every scientific question.

# Understanding the priors

In `coloc.abf()`:

- `p1` is the prior probability that a variant is associated with trait
  1.
- `p2` is the prior probability that a variant is associated with trait
  2.
- `p12` is the prior probability that a variant is associated with both
  traits.

Posterior probabilities can change when priors change, especially when
data are only moderately informative.

Do not hide this dependence. Perform prior-sensitivity analysis.

``` r
library(coloc)

sensitivity(
  coloc_result,
  rule = "H4 > 0.8"
)

# A stricter rule can compare shared and distinct signals
sensitivity(
  coloc_result,
  rule = "H4 > 0.9 & H4/H3 > 3"
)
```

A conclusion is more robust when it remains similar across a
scientifically plausible range of priors.

# The single-causal-variant assumption

The original `coloc.abf()` approach commonly assumes at most one causal
variant for each trait in the analysed region.

Real loci may contain multiple independent signals. If two signals exist
for one or both traits, a single-signal analysis can:

- Miss genuine colocalization.
- Compare the wrong pair of signals.
- Produce misleading H3 or H4 support.

Possible responses include:

- Conditional analysis followed by signal-specific colocalization.
- Fine-mapping methods that model multiple signals.
- `coloc.susie()`, which combines colocalization with SuSiE-based signal
  separation.

# Using coloc.susie

`coloc.susie()` requires signed LD information and sample size. Each
dataset can use its own appropriate LD matrix, but SNP identity, order
and allele alignment must be exact.

``` r
library(coloc)
library(susieR)

# Add ancestry-matched, signed LD matrices in identical SNP order
dataset_exposure$LD <- exposure_LD
dataset_outcome$LD <- outcome_LD

stopifnot(identical(colnames(exposure_LD), dataset_exposure$snp))
stopifnot(identical(colnames(outcome_LD), dataset_outcome$snp))

susie_exposure <- runsusie(dataset_exposure)
susie_outcome <- runsusie(dataset_outcome)

multi_signal_coloc <- coloc.susie(
  susie_exposure,
  susie_outcome
)

multi_signal_coloc$summary
```

The output contains results for pairs of fine-mapped signals. Inspect
convergence, credible sets, LD quality and each signal pair rather than
quoting only the strongest H4 value.

# Shared variants across different ancestries

For `coloc.abf()`, dense association data can be analysed even when LD
patterns differ between studies, because each study’s association
pattern carries information about its own LD structure.

However:

- Variant coverage must be sufficiently dense in both datasets.
- Alleles and variant identities must still be correct.
- Differences in allele frequency and imputation quality matter.
- Interpretation across populations requires care.

For `coloc.susie()`, supply an appropriate signed LD matrix for each
study population. A single mismatched reference panel can misrepresent
multiple signals.

# A practical molecular example

Suppose a cis-eQTL near a gene is used to test whether higher gene
expression affects disease risk.

## MR result only

The eQTL instrument is associated with disease. This is compatible with
a causal expression effect, but a different disease variant in LD could
create the association.

## MR plus high H4

Expression and disease share a regional causal signal. This reduces
concern that two different linked variants explain the result.

## What still remains uncertain

The shared variant might affect disease through:

- The measured gene expression.
- Another nearby gene.
- Splicing rather than total expression.
- A regulatory mechanism active in another tissue.
- Multiple molecular traits simultaneously.

Therefore, investigate tissues, genes, molecular phenotypes and
functional annotations. Colocalization prioritizes mechanisms; it does
not finish the biological argument.

# Combining the evidence

| MR evidence | Directionality | Colocalization | Overall interpretation |
|:---|:---|:---|:---|
| Consistent and robust | Supports X to Y | High H4 | Stronger triangulated evidence, still conditional on assumptions |
| Consistent and robust | Supports X to Y | High H3 | MR may be driven by LD between distinct causal variants |
| Consistent and robust | Uncertain | High H4 | Shared signal exists, but causal direction remains unresolved |
| Inconsistent methods | Supports X to Y | High H4 | Shared signal does not resolve pleiotropy or invalid instruments |
| Weak or imprecise MR | Supports X to Y | High H4 | Shared genetics may exist, but causal-effect evidence is limited |
| Consistent MR | Supports Y to X | High H4 | Original direction should be reconsidered |
| Consistent MR | Supports X to Y | H0/H1/H2 dominate | Colocalization may be underpowered because both regional signals are not established |

No single row should be translated automatically into “causal” or “not
causal.”

# Directionality and colocalization protocol

## Directionality preparation

- Define X and Y before examining results.
- Select instruments independently for each direction.
- Harmonize alleles and scales.
- Calculate instrument strength.
- Prepare valid R-squared inputs for quantitative and binary traits.
- Record measurement reliability where possible.

## Directionality analysis

- Run X-to-Y MR.
- Run Y-to-X MR with Y instruments.
- Perform Steiger directionality testing.
- Report Steiger-filtered analysis as sensitivity, not silent
  replacement.
- Examine measurement-error sensitivity when relevant.
- Compare effects, confidence intervals and assumptions—not only P
  values.

## Colocalization preparation

- Define one justified genomic region.
- Obtain dense summary statistics for both traits.
- Confirm the same build and shared variant identities.
- Avoid significance-based SNP selection.
- Check betas, SEs, frequencies, sample sizes and trait types.
- Obtain ancestry-matched signed LD matrices for multi-signal analysis.

## Colocalization analysis

- Plot both regional association patterns.
- Run `coloc.abf()` when the single-signal assumption is defensible.
- Report PP.H0 through PP.H4.
- Compare H3 and H4 in the context of evidence for both traits.
- Test scientifically plausible priors.
- Use conditional or SuSiE-based methods when multiple signals are
  present.
- Inspect fine-mapping and convergence diagnostics.

## Reporting

- State region coordinates and genome build.
- State the number of shared SNPs.
- Report dataset identifiers and populations.
- Report `coloc` and R versions.
- Report priors and sensitivity rules.
- Report whether a single or multiple causal variant model was used.
- Report LD source and ancestry for SuSiE analysis.
- Preserve complete regional input and output tables.
- Explain what the combined evidence can and cannot establish.

# Common misunderstandings

## “Because genotype precedes disease, MR direction is always obvious”

No. Genotype precedes both traits, but phenotype labelling, pleiotropy
and measurement error can obscure which trait is causally upstream.

## “Steiger testing proves causal direction”

No. It compares variance explained and is sensitive to measurement
quality and other assumptions.

## “Bidirectional MR means using the same SNPs twice”

No. Each direction requires instruments selected for its own exposure.

## “The same lead SNP proves colocalization”

No. Correlated variants in LD can generate similar lead signals. The
regional pattern must be evaluated.

## “High H4 proves that the exposure mediates the disease association”

No. H4 supports a shared causal variant, not direction or mediation.

## “Low H4 always means H3”

No. H0, H1 or H2 may dominate when one or both traits lack strong
regional evidence.

## “Coloc needs only significant SNPs”

No. It needs dense regional coverage, including non-significant
variants.

## “PP.H4 above 0.80 is universally conclusive”

No. Posterior probabilities depend on data, priors, region definition
and model assumptions.

## “One coloc result is enough for a multi-signal locus”

No. Independent signals should be separated and compared appropriately.

# Knowledge check

1.  What two questions are addressed by directionality and
    colocalization analyses?
2.  What does the Steiger approach compare?
3.  What pattern generally supports X to Y?
4.  Why can unequal measurement error reverse a Steiger conclusion?
5.  What is the difference between Steiger filtering and directionality
    testing?
6.  Why does bidirectional MR require two instrument sets?
7.  What is LD confounding?
8.  Why is comparing lead SNPs insufficient for colocalization?
9.  What do H0, H1, H2, H3 and H4 represent?
10. What is the difference between high H3 and high H4?
11. Does high H4 prove that X causes Y?
12. Why should H0, H1 and H2 be inspected?
13. Why should regional SNPs not be selected by P-value threshold?
14. What does `varbeta` contain?
15. Why must case fraction `s` be supplied for case-control data?
16. What are `p1`, `p2` and `p12`?
17. Why is prior-sensitivity analysis necessary?
18. When should `coloc.susie()` be considered?
19. What additional input does SuSiE-based colocalization require?
20. What should be concluded when MR, directionality and colocalization
    all agree?

<details>

<summary>

<strong>Show suggested answers</strong>
</summary>

1.  Whether the proposed causal direction is credible and whether two
    regional associations share a causal variant.
2.  The variance in the exposure and outcome explained by the same
    genetic instruments.
3.  Instruments explain more variance in X than in Y, under the test
    assumptions.
4.  Poor measurement reduces observed variance explained and can make
    the truly upstream trait appear downstream.
5.  Filtering removes individually inconsistent variants; testing
    evaluates the overall directionality pattern.
6.  X-to-Y and Y-to-X are separate causal questions, each requiring
    valid instruments for its exposure.
7.  Different causal variants in the same region are correlated through
    linkage disequilibrium, creating an apparent shared association.
8.  One or two SNPs cannot distinguish a shared causal signal from
    correlated distinct signals.
9.  Neither trait; trait 1 only; trait 2 only; both with different
    variants; and both with a shared variant.
10. H3 supports distinct causal variants, whereas H4 supports a shared
    causal variant.
11. No. It supports signal sharing but not causal direction or
    mediation.
12. They reveal whether the data actually establish association for both
    traits in the region.
13. Colocalization needs the complete regional association pattern,
    which significance filtering destroys.
14. The variance of each beta, calculated as the squared standard error.
15. It is needed to characterize the sampling variance and trait model
    correctly.
16. Prior probabilities that a variant is associated with trait 1, trait
    2 or both traits.
17. Posterior probabilities can depend materially on prior choices.
18. When one or both traits may have multiple causal signals in the
    region.
19. Signed, correctly ordered, ancestry-appropriate LD matrices and
    sample size.
20. The evidence is more strongly triangulated, but remains conditional
    on MR, directionality and colocalization assumptions.

</details>

# Key points to remember

- Genetic variants occur before phenotypes, but the causal direction
  between two phenotypes can still be misidentified.
- Steiger directionality compares variance explained in the exposure and
  outcome.
- Measurement error, binary-trait scaling, pleiotropy and winner’s curse
  can affect Steiger results.
- Bidirectional MR requires independently selected instruments for each
  direction.
- Two associations in the same locus may arise from different causal
  variants in LD.
- Colocalization compares dense regional association patterns, not only
  lead SNPs.
- H3 supports different causal variants; H4 supports a shared causal
  variant.
- High H4 does not establish causal direction, mediation or absence of
  pleiotropy.
- Original `coloc.abf()` commonly assumes at most one causal variant per
  trait in the region.
- `coloc.susie()` can compare multiple fine-mapped signals using signed
  LD matrices.
- Priors, region definition, variant coverage and LD quality must be
  reported.
- The strongest conclusion comes from triangulating MR, directionality,
  colocalization and biological evidence.

# References

1.  Hemani, G., Tilling, K., & Davey Smith, G. (2017). Orienting the
    causal relationship between imprecisely measured traits using GWAS
    summary data. *PLOS Genetics, 13*(11), e1007081.
    <https://doi.org/10.1371/journal.pgen.1007081>

2.  Giambartolomei, C., Vukcevic, D., Schadt, E. E., Franke, L.,
    Hingorani, A. D., Wallace, C., & Plagnol, V. (2014). Bayesian test
    for colocalisation between pairs of genetic association studies
    using summary statistics. *PLOS Genetics, 10*(5), e1004383.
    <https://doi.org/10.1371/journal.pgen.1004383>

3.  Wallace, C. (2020). Eliciting priors and relaxing the single causal
    variant assumption in colocalisation analyses. *PLOS Genetics,
    16*(4), e1008720. <https://doi.org/10.1371/journal.pgen.1008720>

4.  Wallace, C. (2021). A more accurate method for colocalisation
    analysis allowing for multiple causal variants. *PLOS Genetics,
    17*(9), e1009440. <https://doi.org/10.1371/journal.pgen.1009440>

5.  Burgess, S., Foley, C. N., Allara, E., Staley, J. R., &
    Howson, J. M. M. (2020). A robust and efficient method for Mendelian
    randomization with hundreds of genetic variants. *Nature
    Communications, 11*, 376.
    <https://doi.org/10.1038/s41467-019-14156-4>

6.  Hemani, G., Bowden, J., & Davey Smith, G. (2018). Evaluating the
    potential role of pleiotropy in Mendelian randomization studies.
    *Human Molecular Genetics, 27*(R2), R195–R208.
    <https://doi.org/10.1093/hmg/ddy163>

7.  Sanderson, E., Glymour, M. M., Holmes, M. V., et al. (2022).
    Mendelian randomization. *Nature Reviews Methods Primers, 2*, 6.
    <https://doi.org/10.1038/s43586-021-00092-5>

8.  Burgess, S., Davey Smith, G., Davies, N. M., et al. (2023).
    Guidelines for performing Mendelian randomization investigations:
    update for summer 2023. *Wellcome Open Research, 4*, 186.
    <https://doi.org/10.12688/wellcomeopenres.15555.3>

9.  Zuber, V., Grinberg, N. F., Gill, D., et al. (2022). Combining
    evidence from Mendelian randomization and colocalization: review and
    comparison of approaches. *American Journal of Human Genetics,
    109*(5), 767–782. <https://doi.org/10.1016/j.ajhg.2022.04.001>

10. Skrivankova, V. W., Richmond, R. C., Woolf, B. A. R., et al. (2021).
    Strengthening the Reporting of Observational Studies in Epidemiology
    Using Mendelian Randomization: The STROBE-MR Statement. *JAMA,
    326*(16), 1614–1621. <https://doi.org/10.1001/jama.2021.18236>

11. TwoSampleMR documentation. Steiger directionality and sensitivity
    analyses. MRC Integrative Epidemiology Unit.
    <https://mrcieu.github.io/TwoSampleMR/articles/perform_mr.html>

12. coloc documentation. Data structures, approximate-Bayes-factor
    colocalization, prior sensitivity and SuSiE workflows.
    <https://chr1swallace.github.io/coloc/>

------------------------------------------------------------------------

**Previous chapter:** Diagnosing unreliable results  
**Next chapter:** Multivariable and advanced Mendelian randomization
