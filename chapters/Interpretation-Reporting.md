Chapter 15: Interpretation and Reporting
================

# The final skill: scientific judgment

Running an MR model is not the end of an analysis. The difficult part is
deciding what the results mean, how strongly they support a causal
explanation and how to report them without hiding uncertainty.

An MR estimate can be statistically significant and still be unreliable.
A non-significant estimate can still be informative. Several methods can
agree because they share the same bias. A biologically attractive result
can fail because the exposure was poorly defined.

The final question is therefore not:

``` text
Was the p-value below 0.05?
```

It is:

``` text
How much causal evidence does the complete pattern provide,
under which assumptions, for which population and intervention?
```

This chapter provides a framework for answering that question and ends
with a complete capstone project.

# Part I: Interpret the estimate before the p-value

# The five parts of an MR estimate

Every effect estimate needs five pieces of information:

1.  **Direction:** does higher exposure correspond to a higher or lower
    outcome?
2.  **Magnitude:** how large is the estimated effect?
3.  **Unit:** per one SD, one kg/m2, one mmol/L, doubling or another
    contrast?
4.  **Outcome scale:** mean difference, log odds ratio, odds ratio,
    hazard ratio or another scale?
5.  **Uncertainty:** what range is compatible with the data under the
    model?

Consider:

``` text
OR = 1.52, 95% CI 1.32 to 1.76,
per 1-SD higher genetically predicted exposure
```

A complete interpretation is:

> A one-standard-deviation genetically predicted increase in the
> exposure was associated with 52% higher odds of the outcome; the 95%
> confidence interval was compatible with approximately 32% to 76%
> higher odds, under the model assumptions.

Do not omit “genetically predicted,” the exposure unit or the word
“odds.”

<div class="figure" style="text-align: center">

<img src="Interpretation-Reporting_files/figure-gfm/estimate-anatomy-figure-1.png" alt="Figure 1. The anatomy of an MR estimate. A numerical result is interpretable only when its direction, magnitude, unit, outcome scale and uncertainty are stated together."  />
<p class="caption">

Figure 1. The anatomy of an MR estimate. A numerical result is
interpretable only when its direction, magnitude, unit, outcome scale
and uncertainty are stated together.
</p>

</div>

# Confidence intervals: three different conclusions

A confidence interval measures statistical uncertainty under the
analysis model. It does not incorporate every possible bias from
pleiotropy, selection, measurement error or population structure.

The fictional examples below all concern an odds ratio.

``` r
ci_examples <- data.frame(
  Result = c(
    "Positive and precise",
    "Null and reasonably precise",
    "Inconclusive"
  ),
  OR = c(1.50, 1.01, 1.25),
  Lower = c(1.32, 0.94, 0.70),
  Upper = c(1.70, 1.08, 2.23)
)

ci_examples
```

    ##                        Result   OR Lower Upper
    ## 1        Positive and precise 1.50  1.32  1.70
    ## 2 Null and reasonably precise 1.01  0.94  1.08
    ## 3                Inconclusive 1.25  0.70  2.23

<div class="figure" style="text-align: center">

<img src="Interpretation-Reporting_files/figure-gfm/confidence-interval-figure-1.png" alt="Figure 2. Three confidence-interval patterns. A confidence interval crossing the null may indicate a precise null-compatible result or a highly uncertain result; these should not be described in the same way."  />
<p class="caption">

Figure 2. Three confidence-interval patterns. A confidence interval
crossing the null may indicate a precise null-compatible result or a
highly uncertain result; these should not be described in the same way.
</p>

</div>

## Positive and reasonably precise

``` text
OR 1.50, 95% CI 1.32 to 1.70
```

The data are incompatible with the null value under the model, and the
estimated direction is clear. Causal credibility still depends on
instrument validity and study design.

## Null and reasonably precise

``` text
OR 1.01, 95% CI 0.94 to 1.08
```

The result is compatible with little or no effect and excludes large
effects on this scale. This can be scientifically informative.

## Inconclusive

``` text
OR 1.25, 95% CI 0.70 to 2.23
```

The interval includes meaningful benefit, no effect and meaningful harm.
“No association” is not appropriate. The correct conclusion is that the
analysis is too imprecise to distinguish among important possibilities.

# Statistical significance is not importance

A large GWAS can produce a very small p-value for a small effect. A
smaller study can estimate a clinically important effect imprecisely.

Always ask:

- Is the effect large enough to matter biologically or clinically?
- Is the confidence interval narrow enough to exclude important
  alternatives?
- Is the exposure contrast realistic?
- Does a lifelong genetic contrast translate to a feasible intervention?
- What is the baseline risk in the intended population?

# From odds ratio to illustrative absolute risk

Patients and policymakers often understand absolute risk more easily
than odds. An odds ratio alone cannot supply absolute risk; a relevant
baseline risk is required.

If the baseline probability is `p0` and the odds ratio is `OR`, an
illustrative probability is:

``` text
Probability after the contrast =
(OR * p0) / (1 - p0 + OR * p0)
```

``` r
odds_ratio <- 1.52
baseline_risk <- 0.10

illustrative_risk <- (
  odds_ratio * baseline_risk
) / (
  1 - baseline_risk + odds_ratio * baseline_risk
)

risk_difference <- illustrative_risk - baseline_risk

data.frame(
  baseline_risk = baseline_risk,
  illustrative_risk = illustrative_risk,
  illustrative_risk_difference = risk_difference
)
```

    ##   baseline_risk illustrative_risk illustrative_risk_difference
    ## 1           0.1         0.1444867                   0.04448669

With a 10% baseline risk, OR 1.52 corresponds mathematically to an
illustrative probability of about 14.5%, a difference of about 4.5
percentage points.

This is not automatically the observed or causal risk difference from an
intervention. It assumes the odds ratio transports to the selected
baseline-risk population and ignores competing risks, time horizon,
treatment timing and effect heterogeneity.

<div class="figure" style="text-align: center">

<img src="Interpretation-Reporting_files/figure-gfm/absolute-risk-figure-1.png" alt="Figure 3. The same odds ratio produces different absolute risk differences at different baseline risks. The curve is a mathematical translation, not a treatment-effect prediction."  />
<p class="caption">

Figure 3. The same odds ratio produces different absolute risk
differences at different baseline risks. The curve is a mathematical
translation, not a treatment-effect prediction.
</p>

</div>

# Part II: Interpret the complete evidence pattern

# Do not count methods as votes

Suppose IVW, weighted median, weighted mode and MR-Egger all point in
the same direction. It is tempting to say “four methods agree.” However,
they use the same SNPs and outcome data and may share biases.

Each method asks a different robustness question:

| Method | Useful when | Key requirement or weakness |
|:---|:---|:---|
| IVW | Instruments are valid or pleiotropy is balanced | Sensitive to directional pleiotropy |
| Weighted median | Most weight comes from valid instruments | Can be inefficient and depends on weight structure |
| Weighted mode | The largest similar-effect cluster is valid | Depends on the zero-modal-pleiotropy assumption and bandwidth |
| MR-Egger | Direct effects satisfy InSIDE | Low precision; InSIDE is untestable |
| MR-PRESSO | Some variants behave as detectable outliers | Does not solve shared or balanced invalidity |

Agreement is **coherence**, not independent replication.

# Build an assumption-by-assumption evidence profile

A defensible interpretation evaluates each domain separately.

## Domain 1: Relevance

Ask:

- Were SNPs strongly associated with the exposure?
- Were instruments selected from an independent discovery dataset when
  possible?
- Are F statistics and variance explained adequate?
- In MVMR, are conditional F statistics adequate for every exposure?

## Domain 2: Independence

Ask:

- Was population structure handled appropriately?
- Are exposure and outcome ancestries compatible?
- Could assortative mating, dynastic effects or geographic structure
  matter?
- Could selection into the GWAS induce associations?
- Are within-family estimates available for triangulation?

## Domain 3: Exclusion restriction

Ask:

- Do variants associate with plausible alternative pathways?
- Is heterogeneity present?
- Are robust estimators consistent?
- Does one locus dominate?
- Is a cis instrument supported by colocalization?
- Would multivariable MR address a specific measured pathway?

## Domain 4: Direction and timing

Ask:

- Do Steiger results support exposure to outcome?
- Does bidirectional MR suggest feedback or reverse direction?
- Is the exposure measured before the biological outcome develops?
- Could measurement error reverse the apparent direction?

## Domain 5: Data compatibility

Ask:

- Are alleles correctly harmonized?
- Do samples overlap?
- Are ancestry, age, sex and phenotype definitions compatible?
- Were GWAS models adjusted for heritable covariates?
- Are units consistent?
- Is the same genome build used?

# A traffic-light evidence profile

Traffic-light summaries are useful for communication if they preserve
reasons and uncertainty. They should not be converted into a single
numeric quality score.

``` r
evidence_profile <- data.frame(
  Domain = c(
    "Relevance",
    "Independence",
    "Exclusion restriction",
    "Direction",
    "Data compatibility",
    "Precision",
    "Replication",
    "Reporting"
  ),
  Rating = c(
    "Strong", "Some concern", "Some concern", "Strong",
    "Some concern", "Strong", "Not assessed", "Strong"
  ),
  Reason = c(
    "Strong F statistics",
    "Population structure cannot be excluded fully",
    "Pleiotropy tests have limited power",
    "Steiger direction supported",
    "Some sample overlap is possible",
    "Confidence interval excludes small effects",
    "No independent outcome GWAS",
    "Protocol, exclusions and code reported"
  )
)

evidence_profile
```

    ##                  Domain       Rating
    ## 1             Relevance       Strong
    ## 2          Independence Some concern
    ## 3 Exclusion restriction Some concern
    ## 4             Direction       Strong
    ## 5    Data compatibility Some concern
    ## 6             Precision       Strong
    ## 7           Replication Not assessed
    ## 8             Reporting       Strong
    ##                                          Reason
    ## 1                           Strong F statistics
    ## 2 Population structure cannot be excluded fully
    ## 3           Pleiotropy tests have limited power
    ## 4                   Steiger direction supported
    ## 5               Some sample overlap is possible
    ## 6    Confidence interval excludes small effects
    ## 7                   No independent outcome GWAS
    ## 8        Protocol, exclusions and code reported

<div class="figure" style="text-align: center">

<img src="Interpretation-Reporting_files/figure-gfm/evidence-profile-figure-1.png" alt="Figure 4. Example evidence profile. Green does not mean an assumption has been proved, amber identifies a limitation requiring interpretation, and grey identifies missing evidence."  />
<p class="caption">

Figure 4. Example evidence profile. Green does not mean an assumption
has been proved, amber identifies a limitation requiring interpretation,
and grey identifies missing evidence.
</p>

</div>

# What different diagnostic patterns mean

## Pattern A: Broadly coherent evidence

- IVW estimate is precise.
- Robust estimators have similar directions and magnitudes.
- No single SNP dominates.
- Heterogeneity is explainable or limited.
- Directionality supports exposure to outcome.
- Data sources are compatible.

Interpretation: evidence is consistent with a causal effect, while
acknowledging remaining untestable assumptions.

## Pattern B: Precise IVW but sensitivity disagreement

- IVW is significant.
- Weighted median or mode is substantially different.
- MR-Egger intercept or outlier analysis raises concern.

Interpretation: the association may be driven by invalid instruments or
model assumptions. The small IVW p-value does not resolve the conflict.

## Pattern C: Similar methods but one biological locus dominates

Interpretation: statistical methods may agree because the same locus
dominates every estimator. Investigate that region, LD, molecular
mechanism and colocalization.

## Pattern D: Null estimate with narrow confidence interval

Interpretation: the analysis provides evidence against effects larger
than the interval bounds for the studied genetic contrast and
population. It does not prove an exactly zero effect.

## Pattern E: Null estimate with wide confidence interval

Interpretation: the analysis is underpowered or weakly informative.
Report the important effects that remain compatible with the data.

## Pattern F: Strong heterogeneity but stable leave-one-out results

Interpretation: many small differences across instruments may exist
rather than one obvious outlier. A shared biological mixture or
distributed pleiotropy should be considered.

# Negative controls, replication and triangulation

MR becomes more convincing when combined with evidence that has
different sources of bias.

Possible supporting designs include:

- randomized controlled trials;
- conventional prospective cohorts;
- natural experiments;
- within-family MR;
- different ancestry groups;
- independent exposure or outcome GWAS;
- molecular colocalization;
- animal or cellular experiments;
- pharmacologic target evidence;
- negative-control outcomes.

Triangulation is strongest when the methods do **not** share the same
major bias. Repeating MR with two GWAS drawn from the same biobank is
not fully independent replication.

# Part III: Multiple testing and analytical flexibility

# One primary question is different from a phenome-wide scan

If one prespecified exposure is tested against one outcome, the
inferential setting differs from testing 500 exposures against 1,000
outcomes.

For multiple analyses, define the family of tests and report:

- total number of exposure–outcome tests;
- primary versus secondary outcomes;
- whether analyses were hypothesis-driven or exploratory;
- correction method;
- corrected and uncorrected results where appropriate;
- replication strategy.

## Bonferroni correction

For `m` independent or conservatively treated tests:

``` text
Bonferroni threshold = alpha / m
```

``` r
alpha <- 0.05
number_of_tests <- 100
bonferroni_threshold <- alpha / number_of_tests

bonferroni_threshold
```

    ## [1] 5e-04

For 100 tests, the threshold is 0.0005.

## False discovery rate

False-discovery-rate control can be appropriate for exploratory screens
where identifying a set of promising results is the aim.

``` r
example_p_values <- c(
  0.00001, 0.0004, 0.003, 0.012, 0.031,
  0.08, 0.15, 0.28, 0.52, 0.91
)

data.frame(
  raw_p = example_p_values,
  FDR_q = p.adjust(example_p_values, method = "BH"),
  Bonferroni_p = p.adjust(example_p_values, method = "bonferroni")
)
```

    ##      raw_p     FDR_q Bonferroni_p
    ## 1  0.00001 0.0001000       0.0001
    ## 2  0.00040 0.0020000       0.0040
    ## 3  0.00300 0.0100000       0.0300
    ## 4  0.01200 0.0300000       0.1200
    ## 5  0.03100 0.0620000       0.3100
    ## 6  0.08000 0.1333333       0.8000
    ## 7  0.15000 0.2142857       1.0000
    ## 8  0.28000 0.3500000       1.0000
    ## 9  0.52000 0.5777778       1.0000
    ## 10 0.91000 0.9100000       1.0000

Multiple-testing correction does not fix pleiotropy, selection bias or
poorly defined hypotheses. It addresses only one source of
false-positive findings.

# Separate exploration from confirmation

An exploratory result can be valuable, but it should be labelled
correctly.

| Stage | Purpose | Recommended language |
|:---|:---|:---|
| Discovery | Find possible causal relationships | “Prioritized for follow-up” |
| Internal sensitivity | Test robustness in the same data | “Robust to the examined assumptions” |
| External replication | Test in independent data | “Replicated in an independent dataset” |
| Triangulation | Compare methods with different biases | “Supported by converging evidence” |
| Intervention trial | Estimate intervention effect | “Treatment changed the outcome” |

# Researcher degrees of freedom

MR results can change with:

- GWAS selection;
- p-value threshold;
- LD threshold and reference panel;
- proxy rules;
- harmonization strictness;
- removal of palindromic variants;
- estimator choice;
- outlier-removal method;
- covariate-adjusted versus unadjusted GWAS;
- ancestry restriction;
- outcome definition.

Prespecification, complete sensitivity reporting and an audit trail
reduce the risk of selecting the most attractive result.

# Part IV: Match causal language to the evidence

# A causal-language ladder

Use language that reflects the full evidence pattern.

<div class="figure" style="text-align: center">

<img src="Interpretation-Reporting_files/figure-gfm/causal-language-figure-1.png" alt="Figure 5. Causal-language ladder. Stronger wording requires stronger design, diagnostics, replication and triangulation—not merely a smaller p-value."  />
<p class="caption">

Figure 5. Causal-language ladder. Stronger wording requires stronger
design, diagnostics, replication and triangulation—not merely a smaller
p-value.
</p>

</div>

## Recommended phrases

- “Genetically predicted X was associated with Y.”
- “The findings were consistent with a causal effect under the MR
  assumptions.”
- “The direction was similar across sensitivity estimators.”
- “The analysis did not detect directional pleiotropy, although the test
  had limited power.”
- “The confidence interval excluded effects larger than…”
- “The estimate was imprecise and remained compatible with meaningful
  benefit and harm.”
- “The genetic contrast should not be interpreted directly as the effect
  of a specific intervention.”

## Phrases to avoid

- “MR proves causality.”
- “No pleiotropy was present.”
- “The exposure has no effect” when the interval is wide.
- “All methods independently confirmed the result.”
- “The drug will reduce disease by the MR estimate.”
- “The result applies to everyone.”

# Part V: Report the study transparently

# What STROBE-MR is

STROBE-MR is a reporting guideline for MR studies. Its 20 items are
organized across:

- title and abstract;
- introduction;
- methods;
- results;
- discussion;
- other information.

It helps authors report what they did clearly. It is not a scoring tool
that proves methodological quality.

# Title and abstract

## Title

Identify the work as an MR study and name the main exposure and outcome.

Example:

> Genetically predicted body mass index and coronary heart disease: a
> two-sample Mendelian randomization study

## Structured abstract template

``` text
Background:
State why the causal question matters.

Methods:
Name the exposure and outcome GWAS, population, instrument rule,
primary estimator and major sensitivity analyses.

Results:
Report SNP count, effect estimate, 95% CI, p-value and key diagnostics.

Conclusions:
State what the evidence supports, its assumptions and its main limitation.
```

Do not put a causal claim in the abstract that is more certain than the
discussion.

# Introduction

The introduction should answer:

1.  What is already known?
2.  Why can conventional observational evidence be misleading?
3.  Why is MR suitable for this question?
4.  What is the exact objective and estimand?

Avoid a long genetics tutorial. Explain only the concepts needed to
understand the question.

# Methods

The methods should allow another analyst to reproduce the study.

## Data sources

Report for every GWAS:

- consortium or biobank;
- citation and dataset identifier;
- sample size;
- case and control counts;
- ancestry;
- age and sex composition;
- phenotype definition;
- genome build;
- covariate adjustment;
- sample overlap;
- access date and version.

## Instrument selection

Report:

- genome-wide or cis selection;
- p-value threshold;
- LD threshold and window;
- LD reference panel;
- ancestry;
- proxy rules;
- strength measures;
- excluded variants and reasons.

## Harmonization

Report:

- effect-allele alignment;
- strand handling;
- palindromic-variant rule;
- allele-frequency checks;
- treatment of incompatible alleles and indels.

## Statistical analysis

Report:

- causal estimand and scale;
- primary estimator and justification;
- sensitivity estimators;
- heterogeneity and pleiotropy diagnostics;
- directionality analysis;
- multiple-testing correction;
- software and versions;
- prespecified deviations.

# Results

Report the flow of variants:

``` text
Variants selected
    -> variants after LD clumping
    -> variants found in outcome
    -> variants removed during harmonization
    -> variants in the final analysis
```

Then report:

- instrument strength;
- primary estimate with confidence interval;
- sensitivity estimates;
- heterogeneity;
- MR-Egger intercept;
- leave-one-out and outlier findings;
- directionality;
- colocalization when relevant;
- corrected results for multiple testing.

Show numerical results even when they are non-significant.

# Discussion

A useful discussion has five parts.

## 1. Principal finding

State the result in one sentence with the exposure unit and outcome
scale.

## 2. Comparison with prior evidence

Compare the result with observational studies, trials, previous MR and
biological evidence. Explain differences in populations, measurements
and intervention timing.

## 3. Strengths

Mention design features that genuinely reduce uncertainty, such as
strong instruments, independent samples, prespecification, replication
or converging sensitivity analyses.

## 4. Limitations

Discuss limitations specifically, not as a generic list:

- residual horizontal pleiotropy;
- weak instruments;
- sample overlap;
- population restriction;
- selection or survival bias;
- phenotype measurement;
- nonlinear or time-varying effects;
- inability to translate directly to intervention dose;
- low power for sensitivity tests.

## 5. Balanced conclusion

State what the evidence supports and what remains uncertain. Avoid
clinical recommendations that require trials or absolute-benefit
evidence.

# Data, code and provenance

A reproducible report should provide:

- source GWAS citations and IDs;
- data-access instructions;
- analysis code;
- package versions;
- harmonized analysis table where licensing permits;
- excluded-variant log;
- result tables and figures;
- random seeds when simulation or resampling is used;
- limitations on data sharing;
- conflicts of interest and funding.

# Part VI: The capstone project

# Capstone question

The suggested beginner capstone is:

> Does genetically predicted higher body mass index increase the odds of
> coronary heart disease?

The current `TwoSampleMR` documentation uses these OpenGWAS teaching
IDs:

``` text
Exposure: ieu-a-2 — body mass index
Outcome:  ieu-a-7 — coronary heart disease
```

Database content and metadata can change. Verify both records on the day
of analysis. Do not proceed merely because the IDs run successfully.

# Why this is a useful capstone

- The question is understandable to a non-specialist.
- BMI is a continuous exposure.
- Coronary heart disease is a binary outcome.
- Multiple genetic instruments are available.
- The example permits IVW, robust estimators and diagnostics.
- Observational, biological and trial evidence can be used for
  triangulation.
- Interpretation still requires care because BMI represents a complex
  lifelong phenotype rather than a single intervention.

<div class="figure" style="text-align: center">

<img src="Interpretation-Reporting_files/figure-gfm/capstone-workflow-figure-1.png" alt="Figure 6. Capstone milestones. Each stage produces a saved deliverable, so the final conclusion can be traced back to the protocol, source data and variant decisions."  />
<p class="caption">

Figure 6. Capstone milestones. Each stage produces a saved deliverable,
so the final conclusion can be traced back to the protocol, source data
and variant decisions.
</p>

</div>

# Milestone 1: Write the protocol

Create `protocol.md` containing:

``` text
Primary question:
Does a 1-SD genetically predicted increase in BMI affect CHD odds?

Primary estimator:
Multiplicative random-effects IVW.

Sensitivity estimators:
Weighted median, weighted mode and MR-Egger.

Diagnostics:
F statistics, Cochran's Q, MR-Egger intercept,
single-SNP, leave-one-out, funnel plot and Steiger directionality.

Instrument rule:
P < 5 x 10^-8; LD r-squared < 0.001 within 10,000 kb;
ancestry-matched reference panel.

Harmonization:
TwoSampleMR action 2, with every excluded SNP recorded.

Primary effect scale:
Odds ratio for CHD per 1-SD higher genetically predicted BMI.
```

Add decisions about proxy SNPs, sample overlap, multiple testing and
replication before looking at results.

# Milestone 2: Verify GWAS metadata

``` r
library(ieugwasr)

study_ids <- c("ieu-a-2", "ieu-a-7")
metadata <- gwasinfo(id = study_ids)

dir.create("results", showWarnings = FALSE)

metadata[, intersect(c(
  "id", "trait", "year", "author", "population",
  "sample_size", "ncase", "ncontrol", "unit", "build"
), names(metadata))]

write.csv(
  metadata,
  "results/capstone_gwas_metadata.csv",
  row.names = FALSE
)
```

Check the original publications, not only the database labels. Resolve:

- Is BMI measured in SD units or natural units?
- Is the CHD beta on the log-odds scale?
- Are ancestries compatible?
- Are participants duplicated across studies?
- Were important heritable covariates included in the GWAS models?
- Is the outcome incident, prevalent or mixed?
- Are both datasets on the same genome build?

If a serious mismatch is found, select better datasets and document why.

# Milestone 3: Extract instruments and outcome associations

``` r
library(TwoSampleMR)

bmi_instruments <- extract_instruments(
  outcomes = "ieu-a-2",
  p1 = 5e-8,
  clump = TRUE,
  r2 = 0.001,
  kb = 10000
)

chd_associations <- extract_outcome_data(
  snps = bmi_instruments$SNP,
  outcomes = "ieu-a-7",
  proxies = TRUE,
  rsq = 0.8
)

write.csv(
  bmi_instruments,
  "results/capstone_bmi_instruments.csv",
  row.names = FALSE
)

write.csv(
  chd_associations,
  "results/capstone_chd_associations.csv",
  row.names = FALSE
)
```

Record which requested SNPs were replaced by proxies. Confirm proxy
alleles and ancestry of the LD reference.

# Milestone 4: Harmonize and audit

``` r
capstone_dat_all <- harmonise_data(
  exposure_dat = bmi_instruments,
  outcome_dat = chd_associations,
  action = 2
)

capstone_excluded <- subset(
  capstone_dat_all,
  !mr_keep
)

capstone_dat <- subset(
  capstone_dat_all,
  mr_keep
)

write.csv(
  capstone_dat,
  "results/capstone_harmonized_data.csv",
  row.names = FALSE
)

write.csv(
  capstone_excluded,
  "results/capstone_excluded_variants.csv",
  row.names = FALSE
)

table(capstone_dat_all$palindromic)
table(capstone_dat_all$ambiguous)
table(capstone_dat_all$mr_keep)
```

Create a simple flow table showing SNP counts at selection, outcome
lookup, harmonization and final analysis.

# Milestone 5: Estimate the causal effect

``` r
capstone_methods <- c(
  "mr_ivw_mre",
  "mr_ivw_fe",
  "mr_weighted_median",
  "mr_weighted_mode",
  "mr_egger_regression"
)

capstone_results <- mr(
  capstone_dat,
  method_list = capstone_methods
)

capstone_or_results <- generate_odds_ratios(
  capstone_results
)

write.csv(
  capstone_results,
  "results/capstone_mr_results_log_odds.csv",
  row.names = FALSE
)

write.csv(
  capstone_or_results,
  "results/capstone_mr_results_odds_ratios.csv",
  row.names = FALSE
)
```

Confirm that exponentiation is appropriate before interpreting odds
ratios.

# Milestone 6: Diagnose and challenge the result

``` r
capstone_heterogeneity <- mr_heterogeneity(
  capstone_dat
)

capstone_egger_intercept <- mr_pleiotropy_test(
  capstone_dat
)

capstone_single_snp <- mr_singlesnp(
  capstone_dat
)

capstone_leave_one_out <- mr_leaveoneout(
  capstone_dat
)

capstone_direction <- directionality_test(
  capstone_dat
)

capstone_scatter <- mr_scatter_plot(
  capstone_results,
  capstone_dat
)

capstone_forest <- mr_forest_plot(
  capstone_single_snp
)

capstone_funnel <- mr_funnel_plot(
  capstone_single_snp
)

capstone_loo_plot <- mr_leaveoneout_plot(
  capstone_leave_one_out
)
```

Steiger directionality for a binary outcome requires correct trait
information and assumptions. Check the calculated variance explained
rather than reporting the automated label alone.

Create the evidence-profile table from Part II using your actual
findings and reasons.

# Milestone 7: Write the report

The final capstone report should contain:

1.  Title.
2.  Structured abstract.
3.  Background and objective.
4.  Causal diagram.
5.  Data-source table.
6.  Prespecified protocol.
7.  Instrument-selection and harmonization flow.
8.  Primary and sensitivity results.
9.  Scatter, forest, funnel and leave-one-out figures.
10. Assumption-by-assumption evidence profile.
11. Comparison with prior research.
12. Strengths and limitations.
13. Balanced conclusion.
14. Data and code availability.
15. References.

# Capstone repository structure

``` text
MR-BMI-CHD-Capstone/
|-- README.md
|-- protocol.md
|-- data/
|   `-- README.md
|-- R/
|   |-- 01_metadata.R
|   |-- 02_extract_and_harmonize.R
|   |-- 03_primary_analysis.R
|   |-- 04_sensitivity_analysis.R
|   `-- 05_figures_and_tables.R
|-- results/
|   |-- capstone_gwas_metadata.csv
|   |-- capstone_bmi_instruments.csv
|   |-- capstone_harmonized_data.csv
|   |-- capstone_excluded_variants.csv
|   |-- capstone_mr_results_odds_ratios.csv
|   `-- session_info.txt
|-- figures/
|   |-- mr_scatter.png
|   |-- mr_forest.png
|   |-- mr_funnel.png
|   `-- mr_leave_one_out.png
|-- report/
|   |-- capstone_report.Rmd
|   `-- capstone_report.md
|-- renv.lock
|-- .gitignore
`-- LICENSE
```

The `data/README.md` file should explain how data were accessed and
identify any licensing restrictions. Do not upload JWTs, restricted data
or participant-level information.

# Capstone assessment rubric

Use the rubric below for self-assessment or teaching.

| Domain | Excellent | Adequate | Needs revision |
|:---|:---|:---|:---|
| Question | Precise estimand, population and causal diagram | General question stated | Exposure or outcome unclear |
| Metadata | Original studies and database records verified | Database labels reported | IDs used without verification |
| Instruments | Selection, LD, proxies and strength fully documented | Main criteria stated | Instrument construction unclear |
| Harmonization | Alleles audited and exclusions saved | Standard harmonization performed | No audit trail |
| Primary analysis | Prespecified estimator with correct scale | Main estimate reported | Method chosen after results |
| Sensitivity | Multiple justified diagnostics interpreted | Several tests run | Tests listed without interpretation |
| Assumptions | Each assumption evaluated with evidence | Main limitations discussed | Causality assumed from significance |
| Reporting | STROBE-MR-informed and reproducible | Most elements present | Key data or methods omitted |
| Interpretation | Balanced, unit-specific and clinically cautious | Mostly correct | Overclaiming or odds/risk confusion |
| Reproducibility | Code, outputs, versions and exclusions available | Code available | Results cannot be reproduced |

Do not add the domains into one scientific “certainty score.” The rubric
identifies where work needs improvement; it does not calculate whether
causation is true.

# Final capstone questions

Your report should answer these questions explicitly:

1.  What exact causal effect was estimated?
2.  Which population does the evidence represent?
3.  How strong were the instruments?
4.  How many variants were removed, and why?
5.  Did the primary and robust estimators agree in direction and
    magnitude?
6.  Was heterogeneity present?
7.  Did the MR-Egger intercept detect directional pleiotropy?
8.  Did any single SNP dominate the result?
9.  Did directionality support BMI to CHD?
10. Could population structure, sample overlap or selection matter?
11. What important alternative biological pathways remain?
12. Is the estimate compatible with existing observational or trial
    evidence?
13. What intervention does the genetic contrast approximate poorly?
14. Which additional study would most reduce uncertainty?
15. What is the strongest conclusion justified by the complete evidence?

# A reusable conclusion template

``` text
Genetically predicted [higher/lower EXPOSURE] was associated with
[higher/lower/no clearly different] [OUTCOME]. The primary [METHOD]
estimate was [EFFECT] per [EXPOSURE UNIT] (95% CI [LOWER] to [UPPER]).

The direction and magnitude were [similar/different] across [METHODS].
[HETEROGENEITY RESULT], [PLEIOTROPY RESULT], and [INFLUENCE RESULT].
[DIRECTIONALITY OR COLOCALIZATION RESULT, IF RELEVANT].

Together, the findings [were/were not] consistent with a causal effect
under the MR assumptions. Interpretation is limited by [MAIN SPECIFIC
LIMITATIONS]. The genetic estimate represents [TIME/POPULATION/PROXY]
and should not be interpreted directly as the effect of [SPECIFIC
INTERVENTION OR DOSE].
```

# Common reporting failures

## Failure 1: Beginning with the p-value

Lead with the effect size, unit and confidence interval.

## Failure 2: Calling an odds ratio a risk ratio

Odds and probability are different. Use accurate language.

## Failure 3: Treating non-significance as no effect

Examine the confidence interval and statistical power.

## Failure 4: Claiming no pleiotropy

Sensitivity analyses can detect certain patterns; they cannot prove
universal instrument validity.

## Failure 5: Hiding contradictory methods

Report and explain disagreements rather than selecting the preferred
estimator.

## Failure 6: Overstating replication

Analyses using overlapping cohorts, instruments or outcome datasets are
not independent replications.

## Failure 7: Translating genetics directly into treatment

Genetic effects often represent lifelong modest differences, not a
specific drug, dose or duration.

## Failure 8: Omitting ancestry and sample overlap

These are central design features, not minor metadata.

## Failure 9: Reporting software without versions

Package defaults and database contents change. Record versions and
access dates.

## Failure 10: Uploading only the final figure

An auditable study needs the protocol, harmonized data, exclusion log,
numerical results and code.

# Knowledge check

## Question 1

An MR analysis reports OR 1.02 with a 95% CI of 0.99 to 1.05. What is a
reasonable interpretation?

<details>

<summary>

Answer
</summary>

The result is compatible with little or no effect on the odds-ratio
scale and excludes large effects for the studied genetic contrast. It
does not prove that the exact effect is zero or that every possible
intervention has no effect.

</details>

## Question 2

An analysis reports OR 1.20 with a 95% CI of 0.55 to 2.60. Should it be
called “no association”?

<details>

<summary>

Answer
</summary>

No. The estimate is highly imprecise and remains compatible with
substantial benefit, no effect and substantial harm. The appropriate
conclusion is inconclusive evidence.

</details>

## Question 3

Five MR estimators are statistically significant. Does this represent
five independent confirmations?

<details>

<summary>

Answer
</summary>

No. They use the same genetic and outcome data and may share biases.
Their agreement provides methodological coherence under different
assumptions, not five independent replications.

</details>

## Question 4

Why should an evidence profile not be reduced to one number?

<details>

<summary>

Answer
</summary>

A total score can hide a major failure in one essential assumption.
Strong instrument relevance cannot compensate mathematically for clear
exclusion-restriction violation or wrong allele alignment.

</details>

## Question 5

What is the purpose of STROBE-MR?

<details>

<summary>

Answer
</summary>

It guides clear and transparent reporting of MR studies. It is not a
guarantee of study quality and does not prove the causal conclusion.

</details>

## Question 6

Why must OpenGWAS metadata be rechecked even when a published tutorial
supplies the dataset IDs?

<details>

<summary>

Answer
</summary>

Database records, package behavior and available datasets can change.
The analyst must confirm phenotype definition, population, units, sample
size, genome build and original publication for the actual analysis
date.

</details>

## Question 7

What is the strongest generally appropriate conclusion from one
well-conducted MR study?

<details>

<summary>

Answer
</summary>

Usually that the findings are consistent with, support or do not support
a causal effect under stated assumptions. Claims of proof or direct
treatment efficacy normally require stronger triangulated or
experimental evidence.

</details>

# Final course summary

You can now move through the full MR reasoning chain:

1.  Distinguish association from causation.
2.  Understand how Mendelian inheritance provides genetic instruments.
3.  Compare MR with randomized trials and natural experiments.
4.  State the three core assumptions.
5.  Design a causal question and protocol.
6.  Select and evaluate GWAS instruments.
7.  Harmonize exposure and outcome associations.
8.  Estimate causal effects with Wald ratios and IVW.
9.  Apply robust sensitivity estimators.
10. Diagnose heterogeneity and influential variants.
11. Test directionality and regional colocalization.
12. Extend the design with MVMR, mediation, nonlinear and target MR.
13. Run a complete analysis in R.
14. Interpret the evidence without overclaiming.
15. Report the study transparently and reproducibly.

MR is most useful when treated as a scientific design rather than a
software command. Its value comes from a clear question, compatible
data, explicit assumptions, skeptical diagnostics and honest
interpretation.

# References

1.  Davey Smith G, Ebrahim S. “Mendelian randomization”: can genetic
    epidemiology contribute to understanding environmental determinants
    of disease? *International Journal of Epidemiology*.
    2003;32(1):1–22.
    [doi:10.1093/ije/dyg070](https://doi.org/10.1093/ije/dyg070)

2.  Davey Smith G, Hemani G. Mendelian randomization: genetic anchors
    for causal inference in epidemiological studies. *Human Molecular
    Genetics*. 2014;23(R1):R89–R98.
    [doi:10.1093/hmg/ddu328](https://doi.org/10.1093/hmg/ddu328)

3.  Davies NM, Holmes MV, Davey Smith G. Reading Mendelian randomisation
    studies: a guide, glossary, and checklist for clinicians. *BMJ*.
    2018;362:k601.
    [doi:10.1136/bmj.k601](https://doi.org/10.1136/bmj.k601)

4.  Sanderson E, Glymour MM, Holmes MV, et al. Mendelian randomization.
    *Nature Reviews Methods Primers*. 2022;2:6.
    [doi:10.1038/s43586-021-00092-5](https://doi.org/10.1038/s43586-021-00092-5)

5.  Burgess S, Davey Smith G, Davies NM, et al. Guidelines for
    performing Mendelian randomization investigations: update for
    summer 2023. *Wellcome Open Research*. 2023;4:186.
    [doi:10.12688/wellcomeopenres.15555.3](https://doi.org/10.12688/wellcomeopenres.15555.3)

6.  Skrivankova VW, Richmond RC, Woolf BAR, et al. Strengthening the
    reporting of observational studies in epidemiology using Mendelian
    randomization: the STROBE-MR statement. *JAMA*.
    2021;326(16):1614–1621.
    [doi:10.1001/jama.2021.18236](https://doi.org/10.1001/jama.2021.18236)

7.  Skrivankova VW, Richmond RC, Woolf BAR, et al. Strengthening the
    reporting of observational studies in epidemiology using Mendelian
    randomisation: explanation and elaboration. *BMJ*. 2021;375:n2233.
    [doi:10.1136/bmj.n2233](https://doi.org/10.1136/bmj.n2233)

8.  Bowden J, Davey Smith G, Burgess S. Mendelian randomization with
    invalid instruments: effect estimation and bias detection through
    Egger regression. *International Journal of Epidemiology*.
    2015;44(2):512–525.
    [doi:10.1093/ije/dyv080](https://doi.org/10.1093/ije/dyv080)

9.  Bowden J, Davey Smith G, Haycock PC, Burgess S. Consistent
    estimation in Mendelian randomization with some invalid instruments
    using a weighted median estimator. *Genetic Epidemiology*.
    2016;40(4):304–314.
    [doi:10.1002/gepi.21965](https://doi.org/10.1002/gepi.21965)

10. Hartwig FP, Davey Smith G, Bowden J. Robust inference in summary
    data Mendelian randomization via the zero modal pleiotropy
    assumption. *International Journal of Epidemiology*.
    2017;46(6):1985–1998.
    [doi:10.1093/ije/dyx102](https://doi.org/10.1093/ije/dyx102)

11. Hemani G, Tilling K, Davey Smith G. Orienting the causal
    relationship between imprecisely measured traits using GWAS summary
    data. *PLoS Genetics*. 2017;13(11):e1007081.
    [doi:10.1371/journal.pgen.1007081](https://doi.org/10.1371/journal.pgen.1007081)

12. Verbanck M, Chen CY, Neale B, Do R. Detection of widespread
    horizontal pleiotropy in causal relationships inferred from
    Mendelian randomization between complex traits and diseases. *Nature
    Genetics*. 2018;50(5):693–698.
    [doi:10.1038/s41588-018-0099-7](https://doi.org/10.1038/s41588-018-0099-7)

13. Lawlor DA, Tilling K, Davey Smith G. Triangulation in aetiological
    epidemiology. *International Journal of Epidemiology*.
    2016;45(6):1866–1886.
    [doi:10.1093/ije/dyw314](https://doi.org/10.1093/ije/dyw314)

14. Brion MJA, Shakhbazov K, Visscher PM. Calculating statistical power
    in Mendelian randomization studies. *International Journal of
    Epidemiology*. 2013;42(5):1497–1501.
    [doi:10.1093/ije/dyt179](https://doi.org/10.1093/ije/dyt179)

15. Burgess S, Davies NM, Thompson SG. Bias due to participant overlap
    in two-sample Mendelian randomization. *Genetic Epidemiology*.
    2016;40(7):597–608.
    [doi:10.1002/gepi.21998](https://doi.org/10.1002/gepi.21998)

16. Hemani G, Zheng J, Elsworth B, et al. The MR-Base platform supports
    systematic causal inference across the human phenome. *eLife*.
    2018;7:e34408.
    [doi:10.7554/eLife.34408](https://doi.org/10.7554/eLife.34408)

17. MRC Integrative Epidemiology Unit. *TwoSampleMR 0.7.9: performing
    Mendelian randomization*. Accessed 3 September 2026. [Analysis
    guide](https://mrcieu.github.io/TwoSampleMR/articles/perform_mr.html)

18. MRC Integrative Epidemiology Unit. *IEU OpenGWAS record: body mass
    index, ieu-a-2*. Accessed 3 September 2026. [Dataset
    record](https://opengwas.io/datasets/ieu-a-2)

19. MRC Integrative Epidemiology Unit. *IEU OpenGWAS record: coronary
    heart disease, ieu-a-7*. Accessed 3 September 2026. [Dataset
    record](https://opengwas.io/datasets/ieu-a-7)

20. MRC Integrative Epidemiology Unit. *ieugwasr authentication and API
    guide*. Accessed 3 September 2026. [OpenGWAS access
    guide](https://mrcieu.github.io/ieugwasr/articles/guide.html)

------------------------------------------------------------------------

**Previous chapter:** [Complete MR Analysis in
R](14-Complete-MR-Analysis-in-R.md)  
**Course home:** [Mendelian Randomization](../index.md)
