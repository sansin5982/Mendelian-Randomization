Chapter 6: Designing an MR Study
================

# Why design must come before analysis

An MR analysis should not begin by searching a database for interesting
significant results. It should begin with a clear causal question and a
written plan.

Without a protocol, researchers can make many choices after seeing the
data: change the exposure, select different variants, remove
inconvenient SNPs, try several outcomes or emphasize only favourable
methods. Even when unintentional, this flexibility can produce
overconfident conclusions.

A good protocol states:

- What causal effect is being investigated.
- Why the question matters.
- Which data will be used.
- How instruments will be selected.
- Which result will be primary.
- Which analyses will challenge the primary result.
- How limitations will be interpreted.

This chapter turns those decisions into a practical workflow.

# Begin with the causal question

A weak question is:

> Is LDL related to heart disease?

A better MR question is:

> What is the effect of a genetically predicted 1 mmol/L increase in LDL
> cholesterol on the odds of coronary heart disease among adults
> represented by European-ancestry GWAS datasets?

The second question identifies:

- **Exposure:** LDL cholesterol.
- **Outcome:** coronary heart disease.
- **Exposure scale:** 1 mmol/L higher LDL-C.
- **Outcome scale:** odds of coronary heart disease.
- **Population:** the population represented by the chosen GWAS
  datasets.
- **Design:** genetically proxied exposure using MR.

This does not solve every interpretation problem, but it makes the
intended analysis transparent.

# Define the target estimand

An **estimand** is the causal quantity that the study aims to estimate.

In simple language, it answers:

> Exactly what effect are we trying to measure?

For MR, specify the following.

## Exposure definition

State precisely what is being instrumented.

Examples:

- LDL-C measured in mmol/L.
- Systolic blood pressure measured in mmHg.
- Body mass index measured in kg/m².
- Liability to smoking initiation.
- Circulating concentration of a specific protein.

Closely related traits are not interchangeable. LDL-C is not identical
to apolipoprotein B, and measured vitamin D concentration is not
identical to supplement use.

## Outcome definition

State whether the outcome is:

- Continuous, such as systolic blood pressure.
- Binary, such as coronary disease case versus control.
- Time-to-event, such as age at first myocardial infarction.
- A disease subtype rather than a broad diagnosis.

Record the diagnostic codes, case definition and control definition used
by the GWAS.

## Population

Describe ancestry, age range, sex, recruitment setting and relevant
exclusions. The MR result applies most directly to populations
represented by the data.

## Exposure contrast

Specify the unit used for the MR estimate. Common choices include:

- One natural unit, such as 1 mmol/L LDL-C.
- One standard-deviation increase.
- A doubling in concentration when the exposure is analysed on a log
  scale.
- Genetic liability to a binary exposure.

## Time and life-course interpretation

Standard MR often reflects a long-term genetic tendency toward a
different exposure level. It usually does not estimate the effect of
changing the exposure for a short, precisely defined period.

## Total or direct effect

Univariable MR usually targets the total effect of the exposure through
its downstream consequences. Multivariable MR may target a direct effect
conditional on other included exposures. These are different questions.

# Draw the causal model before selecting SNPs

A simple causal diagram helps identify the intended pathway and major
threats.

<div class="figure" style="text-align: center">

<img src="Designing-an-MR-Study_files/figure-gfm/planning-dag-figure-1.png" alt="Figure 1. A planning diagram for an MR study. The proposed genetic instrument G affects exposure X, which affects outcome Y. The protocol should identify potential confounders U, alternative genetic pathways P and selection processes S before analysis."  />
<p class="caption">

Figure 1. A planning diagram for an MR study. The proposed genetic
instrument G affects exposure X, which affects outcome Y. The protocol
should identify potential confounders U, alternative genetic pathways P
and selection processes S before analysis.
</p>

</div>

The diagram is not required to contain every known biological variable.
Its purpose is to clarify:

- The pathway being estimated.
- Which variables could confound the exposure–outcome relationship.
- Which horizontal pleiotropic pathways are plausible.
- Whether study selection could create bias.
- Whether a mediator is part of the causal pathway or a competing
  exposure.

# Decide whether MR is appropriate

MR is useful when:

- The exposure has credible genetic predictors.
- The exposure cannot be ethically or practically randomized.
- Long-term exposure effects are scientifically important.
- Conventional observational evidence may be confounded or affected by
  reverse causation.
- Suitable exposure and outcome data exist.

MR may be inappropriate or uninformative when:

- No genetic instruments predict the exposure adequately.
- The exposure is poorly defined or changes meaning across datasets.
- Instruments clearly affect many competing pathways that cannot be
  separated.
- Available samples are too small for a meaningful estimate.
- The intended question concerns a short-term intervention that genetic
  liability cannot represent.
- Outcome ascertainment or population structure makes the datasets
  incomparable.

A non-significant, underpowered MR analysis is not evidence that an
exposure has no causal effect.

# Choose the MR design

## One-sample MR

Genotype, exposure, outcome and usually covariates are measured in the
same participants.

Advantages include:

- Direct control over phenotype definitions and covariates.
- Ability to examine participant-level relationships.
- Flexible analyses of non-linearity and interactions when sample size
  permits.

Limitations include:

- Large individual-level datasets may be difficult to obtain.
- Weak-instrument bias tends toward the confounded observational
  association.
- Participant-level consent and governance requirements may be
  substantial.

## Two-sample MR

SNP–exposure associations come from one GWAS and SNP–outcome
associations from another GWAS.

Advantages include:

- Efficient use of large published GWAS summary statistics.
- Often greater statistical power.
- No need to measure exposure and outcome in the same individuals.

Limitations include:

- Phenotype definitions and analytical decisions were made by other
  investigators.
- Effect alleles and scales must be harmonized.
- Sample overlap may be unclear.
- Ancestry, age and sex distributions may differ.
- Individual-level diagnostics are usually unavailable.

<div class="figure" style="text-align: center">

<img src="Designing-an-MR-Study_files/figure-gfm/sample-design-figure-1.png" alt="Figure 2. One-sample and two-sample MR. One-sample MR estimates both genetic associations in the same participants. Two-sample MR combines SNP–exposure estimates from one GWAS with SNP–outcome estimates from another."  />
<p class="caption">

Figure 2. One-sample and two-sample MR. One-sample MR estimates both
genetic associations in the same participants. Two-sample MR combines
SNP–exposure estimates from one GWAS with SNP–outcome estimates from
another.
</p>

</div>

## Other design choices

- **Bidirectional MR:** evaluates X to Y and Y to X using separate
  instrument sets.
- **Multivariable MR:** estimates direct effects of related exposures
  included in the same model.
- **Drug-target MR:** uses variants near or within a gene encoding a
  potential therapeutic target.
- **Within-family MR:** compares relatives to reduce population and
  family-level biases.
- **Non-linear MR:** investigates whether the effect changes across the
  exposure distribution.

These designs require additional assumptions and should be chosen
because the causal question demands them—not merely because software
makes them available.

# Evaluate candidate GWAS datasets

Do not choose a GWAS only because it has the largest sample size. Review
its scientific and technical suitability.

## Dataset checklist

| Feature | Questions to ask |
|:---|:---|
| Phenotype | Does the GWAS measure the exposure or outcome intended by the protocol? |
| Units | Are effects reported per natural unit, standardized unit or transformed value? |
| Population | What ancestry, age, sex and recruitment setting are represented? |
| Sample size | How many participants, cases and controls were analysed? |
| Model | Which covariates and genetic model were used? |
| Quality control | Were imputation quality, allele frequency and variant-level QC adequate? |
| Availability | Are beta, standard error, effect allele and other allele available? |
| Frequency | Is effect-allele frequency provided for harmonization? |
| Sample overlap | Do exposure and outcome GWAS share cohorts or participants? |
| Access and version | Is the dataset accessible, citable and versioned? |

## Phenotype compatibility

Check whether the same label hides different measurements. For example,
“blood pressure” may refer to systolic pressure, diastolic pressure,
pulse pressure, medication-adjusted measurements or physician-diagnosed
hypertension.

## Population compatibility

Exposure and outcome GWAS should ideally represent comparable ancestry
groups because:

- Allele frequencies differ across populations.
- Linkage-disequilibrium patterns differ.
- Variant–exposure associations may differ.
- Environmental and social contexts can modify effects.

Matching ancestry does not prove transportability, but serious mismatch
can invalidate LD clumping, proxy selection and causal interpretation.

## Sample overlap

Two-sample MR ideally uses non-overlapping participants. With overlap,
weak-instrument bias can move toward the confounded observational
association and type I error may increase.

Record:

- Cohorts included in each consortium.
- Known or possible overlap.
- Estimated proportion of overlap, if available.
- Whether a non-overlapping sensitivity dataset exists.

Do not describe samples as independent unless this has been checked.

# Pre-specify instrument selection

Instrument-selection rules should be written before examining
SNP–outcome results.

## Association threshold

A common primary rule selects exposure-associated variants at
genome-wide significance. If a relaxed threshold is necessary for a
molecular exposure with few instruments, justify it and plan stronger
weak-instrument and pleiotropy assessments.

## Linkage-disequilibrium clumping

Specify:

- LD threshold.
- Clumping window.
- Reference population.
- Software and version.

The goal is to avoid treating highly correlated variants as independent
evidence.

## Variant quality

Pre-specify filters for:

- Imputation quality.
- Minor allele frequency.
- Multi-allelic variants.
- Duplicated identifiers.
- Ambiguous or palindromic variants.
- Missing standard errors or alleles.

## Region-wide or cis instruments

For drug-target and molecular-trait MR, decide whether instruments will
be:

- **Cis:** near the gene encoding the target or molecular feature.
- **Trans:** elsewhere in the genome.
- **Genome-wide:** all eligible independent variants.

Cis instruments may have clearer biological interpretation but can be
correlated and require LD-aware analysis and colocalization.

## Proxy variants

If an exposure SNP is absent from the outcome GWAS, state whether an LD
proxy will be allowed, the minimum LD required and which
ancestry-matched reference panel will be used.

## Winner’s curse

SNP effects may be exaggerated in the discovery GWAS used to select
them. Where possible, use independent replication estimates or
acknowledge this source of bias.

# Plan data harmonization

Harmonization ensures that exposure and outcome effects refer to the
same allele.

The protocol should specify how to:

1.  Match variants by reliable identifiers and genomic build.
2.  Confirm effect and other alleles.
3.  Reverse the outcome effect when alleles are swapped.
4.  Resolve strand differences.
5.  Use allele frequencies to handle palindromic SNPs where possible.
6.  Remove ambiguous variants when orientation cannot be established.
7.  Check that exposure and outcome scales are understood.
8.  Record every removed or replaced SNP and the reason.

Harmonization is not a minor software step. A strand or allele error can
reverse an estimated effect.

# Plan power before interpreting significance

MR power depends mainly on:

- Outcome sample size.
- Number of cases for a binary outcome.
- Proportion of exposure variance explained by the instruments.
- Magnitude of the true causal effect.
- Instrument strength.
- Statistical significance level, including multiple-testing correction.

A large GWAS does not guarantee adequate power if instruments explain
almost none of the exposure.

<div class="figure" style="text-align: center">

<img src="Designing-an-MR-Study_files/figure-gfm/power-concept-figure-1.png" alt="Figure 3. Conceptual determinants of MR precision. Larger outcome samples and stronger instruments generally reduce uncertainty. Values are illustrative and are intended to show the relationship, not provide a study-specific power calculation."  />
<p class="caption">

Figure 3. Conceptual determinants of MR precision. Larger outcome
samples and stronger instruments generally reduce uncertainty. Values
are illustrative and are intended to show the relationship, not provide
a study-specific power calculation.
</p>

</div>

Before analysis, report either:

- Expected power for a scientifically meaningful effect, or
- The minimum detectable effect at a chosen power level.

For an exploratory study with limited power, say so in advance. Absence
of statistical significance should then be interpreted as inconclusive
rather than evidence of no effect.

# Define the analysis hierarchy

## Primary analysis

Choose one method as the primary analysis based on the proposed
instrument set and assumptions.

For multiple approximately independent variants, inverse-variance
weighted MR is frequently used as the primary method. It assumes that
all instruments are valid or that any pleiotropic effects satisfy the
method’s model.

## Sensitivity analyses

Pre-specify methods that challenge different assumptions, such as:

- Weighted-median MR.
- Weighted-mode MR.
- MR-Egger regression.
- Heterogeneity statistics.
- Leave-one-out analysis.
- Radial or outlier assessment.
- Directionality assessment.
- Colocalization for regional or cis analyses.
- A non-overlapping dataset, when sample overlap is possible.

Do not list every available method automatically. Explain what threat
each analysis addresses and what its limitations are.

## Exploratory analyses

Label additional outcomes, subgroups, alternative thresholds and
post-hoc analyses as exploratory. They can generate valuable hypotheses,
but should not be presented as if they were the pre-specified primary
test.

## Multiple testing

If many exposures or outcomes will be evaluated, specify:

- The family of hypotheses.
- The correction method.
- The primary significance threshold.
- How suggestive findings will be described.

# Pre-specify how results will be interpreted

Before seeing the estimates, define what patterns would strengthen or
weaken the conclusion.

Evidence is more convincing when:

- Instruments are strong.
- Primary and suitable sensitivity estimates have compatible directions
  and magnitudes.
- No single variant drives the result.
- Heterogeneity and pleiotropy are limited or explainable.
- Directionality supports exposure to outcome.
- Regional signals colocalize when colocalization is scientifically
  required.
- Findings replicate using another suitable dataset or instrument
  definition.
- The result fits independent biological and clinical evidence.

Evidence is weaker when:

- Instruments are weak.
- Results depend on one variant.
- Methods disagree substantially.
- Effect direction changes under reasonable decisions.
- Exposure and outcome datasets are poorly matched.
- Pleiotropic pathways are biologically plausible.
- The study is underpowered.

Statistical significance is only one part of this assessment.

# A complete protocol example

The following example can be adapted for a real project.

## Study title

**Genetically predicted LDL cholesterol and risk of coronary heart
disease: a two-sample Mendelian randomization study**

## Rationale

Observational studies associate higher LDL-C with coronary disease, but
conventional associations may be influenced by confounding. Genetic and
randomized evidence already support causality; this teaching analysis
will demonstrate a transparent two-sample MR workflow.

## Primary question

What is the effect of a genetically predicted 1 mmol/L increase in LDL-C
on the odds of coronary heart disease?

## Exposure data

- Select a large LDL-C GWAS with clearly reported units.
- Record ancestry, sample size, cohort composition, covariates and
  publication.
- Confirm that effect estimates represent change in LDL-C per effect
  allele.

## Outcome data

- Select a coronary heart disease GWAS with a documented case
  definition.
- Record case and control counts, ancestry, cohort composition and
  covariates.
- Identify possible overlap with the exposure GWAS.

## Instrument selection

- Select genome-wide significant LDL-C variants.
- Apply pre-specified ancestry-matched LD clumping.
- Apply variant-quality and frequency filters.
- Exclude unresolved ambiguous variants.
- Document missing SNPs and any proxies.

## Primary analysis

- Harmonize all effects to the LDL-C-increasing allele.
- Use inverse-variance weighted MR as the primary multiple-variant
  estimate.
- Report the effect per 1 mmol/L genetically predicted higher LDL-C.
- Present the odds ratio, confidence interval and exact P value.

## Sensitivity analyses

- Weighted-median estimate.
- MR-Egger estimate and intercept, interpreted cautiously.
- Weighted-mode estimate.
- Cochran’s Q heterogeneity assessment.
- Leave-one-out analysis.
- Review associations of instruments with other lipid traits.
- Consider multivariable MR for related lipid measures if scientifically
  justified.

## Interpretation

The result will be interpreted as evidence concerning long-term
genetically proxied LDL-C differences, not as the exact effect of
prescribing a particular drug for a fixed duration.

## Reproducibility

- Save the protocol before extracting outcome associations.
- Record GWAS identifiers and access dates.
- Save software and package versions.
- Keep raw data unchanged.
- Use scripts for every transformation.
- Export a table listing every variant and exclusion reason.

# Suggested GitHub repository structure

``` text
MR-project/
├── README.md
├── protocol/
│   └── protocol.md
├── data-raw/
│   └── README.md
├── data-processed/
├── R/
│   ├── 01_select_instruments.R
│   ├── 02_harmonize_data.R
│   ├── 03_primary_analysis.R
│   └── 04_sensitivity_analysis.R
├── results/
│   ├── tables/
│   └── figures/
├── docs/
├── references/
├── renv.lock
└── LICENSE
```

Do not upload restricted individual-level data or access tokens. For
data that cannot be shared, provide instructions, source identifiers and
a reproducible description of how authorized users can obtain them.

# Minimum protocol checklist

Before running the outcome analysis, confirm that the protocol contains:

- [ ] Scientific rationale.
- [ ] Primary causal question.
- [ ] Exposure and outcome definitions.
- [ ] Population and ancestry.
- [ ] Exposure and outcome scales.
- [ ] Causal diagram or assumption map.
- [ ] One-sample or two-sample design.
- [ ] Named GWAS datasets and versions.
- [ ] Sample-overlap assessment.
- [ ] Instrument-selection threshold.
- [ ] LD-clumping parameters and reference population.
- [ ] Variant-quality filters.
- [ ] Proxy-SNP rule.
- [ ] Harmonization rules.
- [ ] Instrument-strength and power plan.
- [ ] Primary MR method.
- [ ] Sensitivity analyses and their purpose.
- [ ] Multiple-testing strategy.
- [ ] Planned tables and figures.
- [ ] Interpretation rules.
- [ ] Software versions and reproducibility plan.
- [ ] Data-access and ethical considerations.

# Reporting the completed study

STROBE-MR provides a reporting checklist for MR studies. It addresses
the title, abstract, introduction, methods, results, discussion and
other information.

Use STROBE-MR when writing the final report, but remember:

> A reporting guideline helps authors describe what was done; it does
> not repair a poorly designed analysis.

The protocol should exist before results are known, while the reporting
checklist helps ensure that the completed study is transparent.

# Common planning mistakes

## “I will choose the largest GWAS”

Sample size matters, but phenotype definition, ancestry, quality,
overlap and measurement scale may matter more.

## “I will select significant SNPs from both datasets”

Instruments should be selected based on their association with the
exposure, not because they are also significant for the outcome.

## “The software default is my protocol”

Defaults may be reasonable, but every important parameter should be
understood, justified and recorded.

## “More sensitivity methods always mean stronger evidence”

Not necessarily. Each method requires assumptions. A smaller set of
purposeful analyses is better than an unexplained list of software
outputs.

## “I can decide exclusions after viewing the forest plot”

Post-hoc exclusions can introduce bias. Pre-specify objective removal
rules and report all changes transparently.

## “Same ancestry means identical populations”

No. Age, sex, geography, recruitment, phenotype definition and selection
can still differ.

## “A protocol prevents all bias”

No. It reduces undisclosed flexibility and improves transparency, but
scientific assumptions can still fail.

# Knowledge check

1.  What is an estimand?
2.  Why should an MR protocol be written before viewing outcome results?
3.  Name five elements that make an MR question precise.
4.  What is the difference between one-sample and two-sample MR?
5.  Why is the largest available GWAS not automatically the best choice?
6.  How can participant overlap affect two-sample MR?
7.  Why should exposure and outcome GWAS have compatible ancestry?
8.  What is the purpose of LD clumping?
9.  Why must proxy-SNP rules be specified in advance?
10. What information is needed to harmonize alleles?
11. Which factors determine MR power?
12. What is the difference between a primary and exploratory analysis?
13. Why might colocalization be important for cis-MR?
14. What is the purpose of STROBE-MR?

<details>

<summary>

<strong>Show suggested answers</strong>
</summary>

1.  The specific causal quantity that the study aims to estimate.
2.  It limits outcome-driven analytical choices and makes planned and
    exploratory analyses distinguishable.
3.  Exposure, outcome, population, exposure unit, outcome scale, time
    interpretation and causal contrast are examples.
4.  One-sample MR estimates genetic associations in the same
    participants; two-sample MR combines estimates from separate GWAS
    datasets.
5.  Phenotype quality, population compatibility, measurement scale,
    overlap and available variables also determine suitability.
6.  It can combine with weak instruments to bias results toward the
    confounded observational association and inflate false-positive
    evidence.
7.  Allele frequencies, LD patterns and genetic effects may differ
    across populations.
8.  It removes highly correlated variants so they are not treated as
    independent evidence.
9.  Choosing proxies after seeing results can introduce inconsistency or
    outcome-driven decisions.
10. Variant identifier, effect allele, other allele, effect estimate and
    preferably effect-allele frequency are needed.
11. Sample size, case count, instrument-explained exposure variance,
    causal-effect size and significance threshold are major factors.
12. The primary analysis is pre-specified as the main test; exploratory
    analyses generate or investigate additional hypotheses.
13. Exposure and outcome associations in the same region may be caused
    by different variants in LD.
14. It improves transparent and complete reporting of completed MR
    studies.

</details>

# Key points to remember

- Design the causal question before searching for a significant result.
- Define the exposure, outcome, population, scale, time frame and
  intended estimand.
- Draw a causal model before selecting instruments.
- Choose one-sample or two-sample MR according to the question and
  available data.
- Evaluate GWAS suitability, not just sample size.
- Investigate sample overlap and population compatibility.
- Write instrument selection, LD clumping, proxy and harmonization rules
  in advance.
- Plan statistical power using instrument-explained variance and outcome
  sample size.
- Separate primary, sensitivity and exploratory analyses.
- Use sensitivity methods to challenge assumptions, not to decorate the
  results section.
- Preserve raw data, script every transformation and record software
  versions.
- Use STROBE-MR to report the completed study transparently.

# References

1.  Burgess, S., Davey Smith, G., Davies, N. M., et al. (2023).
    Guidelines for performing Mendelian randomization investigations:
    update for summer 2023. *Wellcome Open Research, 4*, 186.
    <https://doi.org/10.12688/wellcomeopenres.15555.3>

2.  Skrivankova, V. W., Richmond, R. C., Woolf, B. A. R., et al. (2021).
    Strengthening the Reporting of Observational Studies in Epidemiology
    Using Mendelian Randomization: The STROBE-MR Statement. *JAMA,
    326*(16), 1614–1621. <https://doi.org/10.1001/jama.2021.18236>

3.  Skrivankova, V. W., Richmond, R. C., Woolf, B. A. R., et al. (2021).
    Strengthening the reporting of observational studies in epidemiology
    using Mendelian randomisation (STROBE-MR): explanation and
    elaboration. *BMJ, 375*, n2233. <https://doi.org/10.1136/bmj.n2233>

4.  Sanderson, E., Glymour, M. M., Holmes, M. V., et al. (2022).
    Mendelian randomization. *Nature Reviews Methods Primers, 2*, 6.
    <https://doi.org/10.1038/s43586-021-00092-5>

5.  Davies, N. M., Holmes, M. V., & Davey Smith, G. (2018). Reading
    Mendelian randomisation studies: A guide, glossary, and checklist
    for clinicians. *BMJ, 362*, k601. <https://doi.org/10.1136/bmj.k601>

6.  Hartwig, F. P., Davies, N. M., Hemani, G., & Davey Smith, G. (2016).
    Two-sample Mendelian randomization: avoiding the downsides of a
    powerful, widely applicable but potentially fallible technique.
    *International Journal of Epidemiology, 45*(6), 1717–1726.
    <https://doi.org/10.1093/ije/dyx028>

7.  Lawlor, D. A. (2016). Commentary: Two-sample Mendelian
    randomization: opportunities and challenges. *International Journal
    of Epidemiology, 45*(3), 908–915.
    <https://doi.org/10.1093/ije/dyw127>

8.  Burgess, S., Davies, N. M., & Thompson, S. G. (2016). Bias due to
    participant overlap in two-sample Mendelian randomization. *Genetic
    Epidemiology, 40*(7), 597–608. <https://doi.org/10.1002/gepi.21998>

9.  Brion, M.-J. A., Shakhbazov, K., & Visscher, P. M. (2013).
    Calculating statistical power in Mendelian randomization studies.
    *International Journal of Epidemiology, 42*(5), 1497–1501.
    <https://doi.org/10.1093/ije/dyt179>

10. Swerdlow, D. I., Kuchenbaecker, K. B., Shah, S., et al. (2016).
    Selecting instruments for Mendelian randomization in the wake of
    genome-wide association studies. *International Journal of
    Epidemiology, 45*(5), 1600–1616.
    <https://doi.org/10.1093/ije/dyw088>

11. Hemani, G., Zheng, J., Elsworth, B., et al. (2018). The MR-Base
    platform supports systematic causal inference across the human
    phenome. *eLife, 7*, e34408. <https://doi.org/10.7554/eLife.34408>

12. Textor, J., van der Zander, B., Gilthorpe, M. S., Liśkiewicz, M., &
    Ellison, G. T. H. (2016). Robust causal inference using directed
    acyclic graphs: the R package DAGitty. *International Journal of
    Epidemiology, 45*(6), 1887–1894.
    <https://doi.org/10.1093/ije/dyw341>

13. Zuber, V., Colijn, J. M., Klaver, C., & Burgess, S. (2022).
    Selecting likely causal risk factors from high-throughput
    experiments using multivariable Mendelian randomization. *Nature
    Communications, 13*, 1468.
    <https://doi.org/10.1038/s41467-022-28902-6>

------------------------------------------------------------------------

**Previous chapter:** The three MR assumptions  
**Next chapter:** GWAS summary statistics and selecting genetic
instruments
