Chapter 7: GWAS Summary Statistics and Genetic Instruments
================

# Why GWAS summary statistics matter

Most modern two-sample MR studies do not begin with individual genotypes
and phenotypes. They begin with **GWAS summary statistics**: one row per
genetic association and columns describing the variant, alleles, effect
estimate and uncertainty.

These files may contain millions of rows. MR normally selects a much
smaller set of exposure-associated variants and retrieves their
associations with the outcome.

The calculations can be automated, but the scientific decisions cannot.
A researcher must understand:

- What every column means.
- Which allele the effect refers to.
- How the phenotype was measured and scaled.
- Whether the reported value is a beta, odds ratio or log odds ratio.
- How variants were quality controlled.
- Why correlated variants should not usually be counted as independent
  instruments.

A perfectly executed analysis of misunderstood columns will still
produce the wrong result.

## Learning objectives

After completing this chapter, you should be able to:

1.  Explain what GWAS summary statistics contain.
2.  Identify essential variant, allele and association columns.
3.  Interpret beta, standard error, P value and effect-allele frequency.
4.  Distinguish effects for continuous and binary traits.
5.  Perform basic summary-statistic quality checks in R.
6.  Apply a pre-specified exposure-association threshold.
7.  Explain linkage-disequilibrium clumping.
8.  Estimate approximate single-SNP instrument strength.
9.  Distinguish genome-wide, cis and trans instruments.
10. Document every stage of instrument selection.

# What is a GWAS?

A genome-wide association study tests genetic variants across the genome
for association with a phenotype.

For each variant, a regression model commonly asks:

> On average, how much does the phenotype differ for each additional
> copy of the effect allele?

For a continuous phenotype such as LDL-C, the result may be a change in
mmol/L per effect allele. For a binary phenotype such as coronary
disease, logistic regression commonly reports a log odds ratio or an
odds ratio per effect allele.

GWAS association does not automatically establish causation. A
significant SNP may:

- Directly influence the phenotype.
- Tag another causal variant through linkage disequilibrium.
- Be affected by population structure or technical artefacts.
- Influence several traits.

MR uses selected associations as instruments only after considering
these possibilities.

# Anatomy of a summary-statistics file

Column names differ across consortia. Always read the publication,
README file and data dictionary.

| Information | Common column names | Meaning |
|:---|:---|:---|
| Variant identifier | SNP, rsid, ID | Identifier such as rs12345 |
| Chromosome | CHR, chromosome | Chromosome containing the variant |
| Position | BP, POS, base_pair_location | Genomic coordinate |
| Effect allele | EA, A1, ALT | Allele to which the effect estimate refers |
| Other allele | OA, A2, REF | The alternative allele in the comparison |
| Effect-allele frequency | EAF, effect_allele_frequency | Frequency of the effect allele |
| Effect estimate | BETA, beta, OR | Estimated genetic association |
| Standard error | SE, standard_error | Uncertainty of the effect estimate |
| P value | P, p_value | Evidence against no genetic association |
| Sample size | N, n | Number of analysed participants |
| Case count | NCASE, n_case | Number of cases for a binary outcome |
| Control count | NCONTROL, n_control | Number of controls |
| Imputation quality | INFO, RSQ | Estimated genotype-imputation quality |

## Fields that belong to the dataset, not only each row

Record separately:

- Genome build, such as GRCh37 or GRCh38.
- Population ancestry.
- Phenotype definition.
- Measurement unit and transformation.
- Covariates used in the GWAS.
- Whether effects are adjusted for medication.
- Whether genomic-control correction was applied.
- Sample and cohort composition.
- Software and analysis model.

These details determine whether two files can be combined meaningfully.

# Effect allele and other allele

Suppose a row contains:

| SNP       | Effect allele | Other allele | Beta |
|:----------|:-------------:|:------------:|-----:|
| rsExample |       G       |      A       | 0.12 |

The interpretation is:

> Each additional G allele is associated with an average 0.12-unit
> increase in the phenotype compared with A.

If another dataset reports the same association using A as the effect
allele, its beta should have the opposite sign.

The terms effect allele, alternative allele, minor allele and risk
allele are not automatically equivalent:

- The **effect allele** is simply the allele used for reporting the
  association.
- The **minor allele** is the less frequent allele in a particular
  population.
- The **risk allele** increases a specified disease measure.
- The **alternative allele** is defined relative to a genome reference
  sequence.

Never infer the effect allele from its frequency or assume that A1
always means the same thing without checking the documentation.

# Understanding beta and outcome scale

## Continuous traits

For an untransformed continuous trait, beta represents the average
phenotype difference per additional effect allele.

Example:

> Beta = 0.05 mmol/L for LDL-C means each effect allele is associated
> with an average 0.05 mmol/L higher LDL-C.

If LDL-C was standardized before GWAS, beta is expressed in
standard-deviation units instead. The numerical value cannot be
interpreted as mmol/L unless it is converted using appropriate
information.

## Binary traits

For case-control GWAS using logistic regression, the effect is usually
reported as either:

- A **log odds ratio**, often stored in a BETA column.
- An **odds ratio**, often stored in an OR column.

These must not be treated as the same number.

| Reported value | Null value | Example interpretation               |
|:---------------|:----------:|:-------------------------------------|
| Log odds ratio |     0      | Positive values indicate higher odds |
| Odds ratio     |     1      | OR above 1 indicates higher odds     |

If a method requires log odds, convert an odds ratio using R’s `log()`
function. Do not apply `log()` when the reported beta is already on the
log-odds scale.

## Liability to a binary exposure

When the exposure is binary, such as smoking initiation, genetic
instruments usually represent **liability** or propensity toward the
exposure. The MR estimate is not automatically the effect of forcing
every individual to change from “never” to “ever.”

# Standard error, confidence interval and P value

## Standard error

The standard error describes the statistical uncertainty of the
estimated association. Smaller standard errors indicate greater
precision.

An approximate 95% confidence interval for a beta is:

> beta minus 1.96 × SE to beta plus 1.96 × SE

## P value

The P value measures compatibility with a null association under the
model. It does not measure:

- The size of the genetic effect.
- The clinical importance of the effect.
- The probability that the result is causal.
- Whether the MR assumptions hold.

A tiny effect can have a very small P value in an enormous sample. A
meaningful effect can have a larger P value in a small sample.

## A practical R example

``` r
gwas <- data.frame(
  SNP  = c("rs101", "rs102", "rs103", "rs104", "rs105", "rs106"),
  CHR  = c(1, 1, 2, 2, 4, 7),
  BP   = c(105000, 188000, 250000, 910000, 505000, 720000),
  EA   = c("G", "T", "A", "C", "A", "T"),
  OA   = c("A", "C", "G", "T", "T", "C"),
  EAF  = c(0.32, 0.44, 0.18, 0.51, 1.08, 0.27),
  BETA = c(0.08, 0.04, -0.11, NA, 0.03, 0.07),
  SE   = c(0.012, 0.018, 0.020, 0.015, 0.010, -0.01),
  P    = c(2e-11, 0.026, 4e-8, 3e-10, 0.003, 8e-9),
  N    = c(180000, 180000, 175000, 179000, 180000, 165000)
)

gwas
```

    ##     SNP CHR     BP EA OA  EAF  BETA     SE       P      N
    ## 1 rs101   1 105000  G  A 0.32  0.08  0.012 2.0e-11 180000
    ## 2 rs102   1 188000  T  C 0.44  0.04  0.018 2.6e-02 180000
    ## 3 rs103   2 250000  A  G 0.18 -0.11  0.020 4.0e-08 175000
    ## 4 rs104   2 910000  C  T 0.51    NA  0.015 3.0e-10 179000
    ## 5 rs105   4 505000  A  T 1.08  0.03  0.010 3.0e-03 180000
    ## 6 rs106   7 720000  T  C 0.27  0.07 -0.010 8.0e-09 165000

The example deliberately contains problems. The next code identifies
basic issues.

``` r
gwas$valid_alleles <-
  gwas$EA %in% c("A", "C", "G", "T") &
  gwas$OA %in% c("A", "C", "G", "T") &
  gwas$EA != gwas$OA

gwas$valid_eaf  <- !is.na(gwas$EAF) & gwas$EAF > 0 & gwas$EAF < 1
gwas$valid_beta <- is.finite(gwas$BETA)
gwas$valid_se   <- is.finite(gwas$SE) & gwas$SE > 0
gwas$valid_p    <- !is.na(gwas$P) & gwas$P > 0 & gwas$P <= 1

gwas$passes_basic_qc <- with(
  gwas,
  valid_alleles & valid_eaf & valid_beta & valid_se & valid_p
)

gwas[, c("SNP", "valid_alleles", "valid_eaf",
         "valid_beta", "valid_se", "valid_p", "passes_basic_qc")]
```

    ##     SNP valid_alleles valid_eaf valid_beta valid_se valid_p passes_basic_qc
    ## 1 rs101          TRUE      TRUE       TRUE     TRUE    TRUE            TRUE
    ## 2 rs102          TRUE      TRUE       TRUE     TRUE    TRUE            TRUE
    ## 3 rs103          TRUE      TRUE       TRUE     TRUE    TRUE            TRUE
    ## 4 rs104          TRUE      TRUE      FALSE     TRUE    TRUE           FALSE
    ## 5 rs105          TRUE     FALSE       TRUE     TRUE    TRUE           FALSE
    ## 6 rs106          TRUE      TRUE       TRUE    FALSE    TRUE           FALSE

This code detects obvious formatting problems. It does not replace
study-level QC, allele-frequency comparison, build checking,
imputation-quality filtering or scientific assessment.

# Selecting genetic instruments

Instrument selection should follow the protocol written before examining
outcome associations.

The standard sequence is:

1.  Select variants associated with the exposure.
2.  Apply variant-quality filters.
3.  Remove or account for correlated variants.
4.  Assess instrument strength.
5.  retrieve the selected variants from the outcome dataset.
6.  harmonize exposure and outcome alleles.

Never select exposure instruments because they are also associated with
the outcome. That uses outcome information to construct the instrument
set and can bias inference.

# Step 1: Select by exposure association

A conventional genome-wide significance threshold is:

> P less than 5 × 10⁻⁸

This threshold helps reduce false-positive selection across millions of
tests. It is not a guarantee that the variant is biologically valid or
free from pleiotropy.

<div class="figure" style="text-align: center">

<img src="GWAS-Summary-Statistics-and-Genetic-Instruments_files/figure-gfm/association-threshold-figure-1.png" alt="Figure 1. Illustrative exposure GWAS. Variants above the horizontal line pass the conventional genome-wide significance threshold. Significance identifies candidates for instrument selection; LD clumping and scientific assessment are still required."  />
<p class="caption">

Figure 1. Illustrative exposure GWAS. Variants above the horizontal line
pass the conventional genome-wide significance threshold. Significance
identifies candidates for instrument selection; LD clumping and
scientific assessment are still required.
</p>

</div>

## When relaxed thresholds are used

For some molecular traits, few variants reach genome-wide significance.
A researcher may use a relaxed threshold, but should:

- Justify it before outcome analysis.
- Report it clearly.
- Evaluate instrument strength carefully.
- Recognize increased winner’s-curse and false-positive risk.
- Perform sensitivity analyses using stricter instruments where
  possible.

Using a relaxed threshold only because the strict analysis was
non-significant is outcome-driven selection.

# Step 2: Apply variant-quality filters

Candidate filters may include:

- Reliable variant identifiers or genomic coordinates.
- Correct and consistent genome build.
- Valid effect and other alleles.
- Suitable imputation quality.
- Adequate minor allele frequency.
- Finite beta and positive standard error.
- Valid P value.
- No unresolved duplicated rows.
- Appropriate handling of multi-allelic variants.

The exact thresholds should reflect the source GWAS and research
question. Every exclusion should be recorded.

# Step 3: Remove correlated variants using LD clumping

## Why correlation matters

Nearby variants can carry similar association information because of
linkage disequilibrium. If ten strongly correlated variants tag one
underlying signal, treating them as ten independent instruments
overstates the amount of information.

## What clumping does

LD clumping is commonly a greedy procedure:

1.  Choose the variant with the smallest exposure P value as the index
    SNP.
2.  Identify nearby variants correlated with that index SNP.
3.  Remove those correlated variants from the candidate set.
4.  Move to the most significant remaining variant.
5.  Continue until no candidates remain.

<div class="figure" style="text-align: center">

<img src="GWAS-Summary-Statistics-and-Genetic-Instruments_files/figure-gfm/ld-clumping-figure-1.png" alt="Figure 2. Conceptual LD clumping. Several significant variants may represent two underlying loci. Within each LD neighbourhood, the strongest exposure-associated variant is retained as the index instrument and correlated neighbours are removed."  />
<p class="caption">

Figure 2. Conceptual LD clumping. Several significant variants may
represent two underlying loci. Within each LD neighbourhood, the
strongest exposure-associated variant is retained as the index
instrument and correlated neighbours are removed.
</p>

</div>

## Parameters that must be reported

- Exposure P-value threshold.
- LD correlation threshold.
- Physical window size.
- LD reference population.
- Genome build.
- Software and version.

Strict MR clumping settings are often more conservative than PLINK’s
generic defaults. Do not assume software defaults match the protocol.

## The LD reference panel

LD must be estimated in a population reasonably matched to the exposure
GWAS. A variant may be absent from a reference panel because it is rare,
poorly represented or labelled differently. Absence does not mean the
biological variant does not exist.

# Step 4: Assess instrument strength

For a single SNP, an approximate F statistic can be calculated as:

> F = beta² divided by SE²

This is equivalent to squaring the beta-to-SE ratio.

``` r
selected <- subset(gwas, passes_basic_qc & P < 5e-8)

selected$F_approx <- (selected$BETA / selected$SE)^2

selected[, c("SNP", "BETA", "SE", "P", "F_approx")]
```

    ##     SNP  BETA    SE     P F_approx
    ## 1 rs101  0.08 0.012 2e-11 44.44444
    ## 3 rs103 -0.11 0.020 4e-08 30.25000

An F statistic below 10 is often used as a warning for weak instruments,
but instrument weakness is continuous. The appropriate assessment for a
combined instrument depends on the available data and analysis design.

## Variance explained

The proportion of exposure variance explained is commonly written as R².
Its calculation depends on whether the exposure is standardized, allele
frequency, sample size and model assumptions.

Do not copy an R² formula without confirming that it matches the
reported scale. When the GWAS paper provides variance explained for the
instrument set, record how it was calculated.

# Genome-wide, cis and trans instruments

## Genome-wide instruments

These are selected across all chromosomes. They can improve power but
may act through diverse biological pathways, increasing pleiotropy
concerns.

## Cis instruments

Cis variants are selected near a gene encoding a protein, transcript or
drug target. They may provide greater biological specificity.

Cis-MR often requires special attention to:

- Correlated variants.
- Conditional signals.
- Tissue-specific molecular QTLs.
- Colocalization between molecular-trait and outcome signals.

## Trans instruments

Trans variants are located away from the gene or molecular feature. They
may be powerful but can have broader biological effects and less
specific interpretation.

The choice should follow the causal question. More SNPs do not
automatically create a better instrument.

# Missing variants and proxy SNPs

An exposure instrument may not appear in the outcome dataset because of
filtering, imputation, platform coverage or naming differences.

Before seeking a proxy, check:

1.  Whether the genome builds differ.
2.  Whether the variant is represented by chromosome and position rather
    than rsID.
3.  Whether the alleles were normalized differently.
4.  Whether the variant failed outcome-GWAS QC.

If a proxy is used, record:

- Target SNP.
- Proxy SNP.
- LD measure and value.
- Reference population.
- Allele phase used to orient the association.

A proxy with high correlation can replace some information, but it is
not literally the same variant.

# Palindromic variants

Palindromic allele pairs are:

- A/T
- T/A
- C/G
- G/C

Because the complementary strand has the same allele letters, strand
orientation can be ambiguous.

Effect-allele frequency can sometimes resolve orientation when the
allele frequency is far from 0.5 and populations are comparable. Near
0.5, orientation may remain uncertain, and removing the variant can be
safer.

Do not remove every palindromic SNP automatically or keep every one
automatically. State the rule and preserve a harmonization log.

# A transparent selection log

The final report should show how many variants remained after each step.

<div class="figure" style="text-align: center">

<img src="GWAS-Summary-Statistics-and-Genetic-Instruments_files/figure-gfm/selection-flow-figure-1.png" alt="Figure 3. Example instrument-selection log. Counts are illustrative. A transparent study reports the number of variants entering and leaving every step, together with exclusion reasons."  />
<p class="caption">

Figure 3. Example instrument-selection log. Counts are illustrative. A
transparent study reports the number of variants entering and leaving
every step, together with exclusion reasons.
</p>

</div>

## Recommended instrument table

For every final variant, retain:

| Field                       | Purpose                             |
|:----------------------------|:------------------------------------|
| SNP and genomic coordinates | Variant identity and build checking |
| Effect and other alleles    | Direction of the association        |
| Effect-allele frequency     | Frequency and harmonization checks  |
| SNP–exposure beta and SE    | Instrument association              |
| Exposure P value            | Selection evidence                  |
| Exposure sample size        | Strength and provenance             |
| Approximate F statistic     | Instrument-strength assessment      |
| SNP–outcome beta and SE     | Outcome association                 |
| Proxy information           | Transparent replacement tracking    |
| Harmonization action        | Flip, retain or remove decision     |
| Exclusion reason            | Complete audit trail                |

# End-to-end practical workflow

## Before opening the file

- Read the GWAS publication and supplement.
- Read the dataset README.
- Record genome build, phenotype, unit, ancestry and sample size.
- Confirm whether effects are beta, log odds or odds ratios.

## After loading the file

- Inspect column names and data types.
- Check duplicated variants.
- Validate allele coding.
- Confirm plausible frequency, P-value and SE ranges.
- Examine missingness.
- Compare reported and observed row counts.

## During instrument selection

- Apply the pre-specified exposure P threshold.
- Apply quality filters.
- Clump using an ancestry-matched LD reference.
- Calculate or obtain instrument-strength measures.
- Save the pre-clumping and post-clumping tables.

## Before MR analysis

- Retrieve the outcome associations.
- Resolve genome-build and identifier differences.
- Use proxies according to the protocol.
- Harmonize alleles.
- Review palindromic and ambiguous variants.
- Save the final harmonized dataset and exclusion log.

# Common mistakes

## “The smallest P value is the largest genetic effect”

No. P value depends on both effect size and precision.

## “A1 always means the minor or risk allele”

No. Column meaning depends on the source documentation.

## “An odds ratio can be entered as a beta”

No. Many MR tools expect log odds. Confirm the required scale.

## “Every genome-wide significant SNP is an independent instrument”

No. Nearby variants may represent the same LD signal.

## “PLINK defaults are standard MR settings”

No. Specify and justify the clumping threshold and window explicitly.

## “A missing SNP should immediately be replaced by a proxy”

No. First check build, identifiers, alleles and QC.

## “Instrument validity can be decided from the exposure P value”

No. P value supports relevance only. Independence and exclusion
restriction require additional evidence.

## “Selecting SNPs associated with both exposure and outcome is safer”

No. Outcome-based selection can distort causal estimation.

# Knowledge check

1.  What do GWAS summary statistics represent?
2.  What is the difference between an effect allele and a minor allele?
3.  How is a beta for an untransformed continuous trait interpreted?
4.  What are the null values for a log odds ratio and an odds ratio?
5.  Why is a small P value not necessarily a large effect?
6.  Name six fields needed for reliable two-sample MR harmonization and
    analysis.
7.  What does the conventional 5 × 10⁻⁸ threshold identify?
8.  Why is LD clumping required?
9.  Which clumping details should be reported?
10. How can an approximate single-SNP F statistic be calculated?
11. Why should the LD reference population match the GWAS ancestry?
12. What is the difference between cis and trans instruments?
13. Why can A/T and C/G variants be difficult to harmonize?
14. What should be recorded when a proxy SNP is used?
15. Why must instruments not be selected using their outcome
    association?

<details>

<summary>

<strong>Show suggested answers</strong>
</summary>

1.  They contain variant-level association estimates and supporting
    information from a GWAS.
2.  The effect allele is the allele used for the reported estimate; the
    minor allele is the less frequent allele in a specified population.
3.  It is the average trait difference per additional copy of the effect
    allele, in the reported trait unit.
4.  Zero for a log odds ratio and one for an odds ratio.
5.  P value also depends on the standard error and sample size.
6.  Examples include SNP ID, effect allele, other allele, beta, SE, P
    value, effect-allele frequency and sample size.
7.  Variants with strong statistical evidence of association with the
    exposure; it does not establish all MR assumptions.
8.  To avoid counting correlated variants carrying the same association
    signal as independent instruments.
9.  P thresholds, LD threshold, window, reference population, genome
    build, software and version.
10. Square the ratio of beta to SE.
11. LD patterns and allele frequencies differ across populations.
12. Cis variants lie near the relevant gene or molecular feature; trans
    variants lie elsewhere.
13. Their complementary strands contain the same allele pair, making
    strand orientation ambiguous.
14. Target and proxy IDs, LD value and measure, reference population and
    allele phase.
15. It makes instrument construction outcome-dependent and can bias the
    estimated association.

</details>

# Key points to remember

- Read the GWAS publication and data dictionary before analysing the
  file.
- The effect estimate always belongs to a specified effect allele and
  phenotype scale.
- Beta, odds ratio and log odds ratio are not interchangeable.
- P value measures statistical evidence, not effect magnitude or
  instrument validity.
- Select instruments using exposure associations, never outcome
  significance.
- Apply documented variant-level quality filters.
- LD clumping prevents correlated SNPs from being treated as independent
  evidence.
- Use an ancestry-matched LD reference and report all clumping
  parameters.
- Assess instrument strength; do not treat an F threshold as absolute
  proof.
- Cis, trans and genome-wide instruments answer different biological
  questions.
- Handle missing and palindromic variants using pre-specified rules.
- Preserve a complete selection and harmonization log.

# References

1.  Buniello, A., MacArthur, J. A. L., Cerezo, M., et al. (2019). The
    NHGRI-EBI GWAS Catalog of published genome-wide association studies,
    targeted arrays and summary statistics 2019. *Nucleic Acids
    Research, 47*(D1), D1005–D1012.
    <https://doi.org/10.1093/nar/gky1120>

2.  Hayhurst, J., Buniello, A., Harris, L. W., et al. (2023). A
    community-driven GWAS summary statistics standard. *bioRxiv*.
    <https://doi.org/10.1101/2022.07.15.500230>

3.  Swerdlow, D. I., Kuchenbaecker, K. B., Shah, S., et al. (2016).
    Selecting instruments for Mendelian randomization in the wake of
    genome-wide association studies. *International Journal of
    Epidemiology, 45*(5), 1600–1616.
    <https://doi.org/10.1093/ije/dyw088>

4.  Burgess, S., Davey Smith, G., Davies, N. M., et al. (2023).
    Guidelines for performing Mendelian randomization investigations:
    update for summer 2023. *Wellcome Open Research, 4*, 186.
    <https://doi.org/10.12688/wellcomeopenres.15555.3>

5.  Hartwig, F. P., Davies, N. M., Hemani, G., & Davey Smith, G. (2016).
    Two-sample Mendelian randomization: avoiding the downsides of a
    powerful, widely applicable but potentially fallible technique.
    *International Journal of Epidemiology, 45*(6), 1717–1726.
    <https://doi.org/10.1093/ije/dyx028>

6.  Hemani, G., Zheng, J., Elsworth, B., et al. (2018). The MR-Base
    platform supports systematic causal inference across the human
    phenome. *eLife, 7*, e34408. <https://doi.org/10.7554/eLife.34408>

7.  Purcell, S., Neale, B., Todd-Brown, K., et al. (2007). PLINK: A tool
    set for whole-genome association and population-based linkage
    analyses. *American Journal of Human Genetics, 81*(3), 559–575.
    <https://doi.org/10.1086/519795>

8.  Chang, C. C., Chow, C. C., Tellier, L. C. A. M., Vattikuti, S.,
    Purcell, S. M., & Lee, J. J. (2015). Second-generation PLINK: rising
    to the challenge of larger and richer datasets. *GigaScience, 4*, 7.
    <https://doi.org/10.1186/s13742-015-0047-8>

9.  Burgess, S., & Thompson, S. G. (2011). Avoiding bias from weak
    instruments in Mendelian randomization studies. *International
    Journal of Epidemiology, 40*(3), 755–764.
    <https://doi.org/10.1093/ije/dyr036>

10. Pierce, B. L., Ahsan, H., & VanderWeele, T. J. (2011). Power and
    instrument strength requirements for Mendelian randomization studies
    using multiple genetic variants. *International Journal of
    Epidemiology, 40*(3), 740–752. <https://doi.org/10.1093/ije/dyq151>

11. Davey Smith, G., & Hemani, G. (2014). Mendelian randomization:
    genetic anchors for causal inference in epidemiological studies.
    *Human Molecular Genetics, 23*(R1), R89–R98.
    <https://doi.org/10.1093/hmg/ddu328>

12. Sanderson, E., Glymour, M. M., Holmes, M. V., et al. (2022).
    Mendelian randomization. *Nature Reviews Methods Primers, 2*, 6.
    <https://doi.org/10.1038/s43586-021-00092-5>

13. Kerimov, N., Hayhurst, J. D., Peat, G., et al. (2025). The NHGRI-EBI
    GWAS Catalog: standards and tools for reporting and accessing GWAS
    summary data. *Nucleic Acids Research, 53*(D1), D998–D1005.
    <https://doi.org/10.1093/nar/gkae1070>

------------------------------------------------------------------------

**Previous chapter:** Designing an MR study  
**Next chapter:** Harmonizing exposure and outcome data
