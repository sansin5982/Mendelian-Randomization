Chapter 14: Complete MR Analysis in R
================

# The purpose of this chapter

Previous chapters explained the pieces of Mendelian randomization. This
chapter shows how to run a complete MR analysis on **your own GWAS
files**, with the `TwoSampleMR` package, from the causal question to a
saved, reproducible record.

The complete sequence is:

``` text
Causal question
    -> data audit
    -> instrument checks
    -> harmonization
    -> primary MR estimate
    -> sensitivity analyses
    -> figures
    -> interpretation
    -> reproducible output
```

## Where to find the worked example

The calculations behind each step (instrument strength, Wald ratios,
IVW, heterogeneity, MR-Egger, weighted median, leave-one-out and funnel
plots) are worked through by hand, on **real published data**, in the
hands-on chapters at the end of this book. They use 28 lipid variants
from Waterworth et al. (2010) to ask whether LDL and HDL cholesterol
cause coronary heart disease.

| Step | Where it is worked through with real data |
|:---|:---|
| Understand the data and check instrument strength | [Chapter 16: The Data and Instrument Strength](MR-in-R-Data-and-Instruments) |
| SNP-specific Wald ratios | [Chapter 17: One Variant, One Causal Estimate](MR-in-R-Wald-Ratio) |
| IVW, odds ratios, Cochran’s Q and I² | [Chapter 18: Combining Variants with IVW, and Heterogeneity](MR-in-R-IVW-and-Heterogeneity) |
| MR-Egger, weighted median, leave-one-out, funnel plot | [Chapter 19: Sensitivity Analyses](MR-in-R-Sensitivity-Analyses) |
| Writing up the results | [Chapter 20: Reporting the Results, with AI as a Checker](MR-in-R-Reporting-and-AI) |

A good way to use this book: learn what each step does in Chapters
16–20, then come back here to run the same steps on your own data with
`TwoSampleMR`.

# Part I: Write the protocol before running R

# Step 1: Define the causal question

We use the question from the hands-on chapters as the example:

> Does genetically predicted higher LDL cholesterol increase the odds of
> coronary heart disease (CHD)?

In the Waterworth et al. (2010) data, lipid levels were log-transformed,
so the target estimand is:

``` text
Change in log odds of CHD per unit higher genetically predicted log LDL
```

For readability we rescale it to a clinically sensible contrast and
exponentiate it:

``` text
Odds ratio for CHD per 10% higher genetically predicted LDL
```

Before analysis, record:

- exposure definition and unit;
- outcome definition;
- population and ancestry;
- age and sex composition;
- exposure and outcome sample sizes;
- participant overlap;
- instrument-selection threshold;
- LD-clumping rule;
- primary estimator;
- sensitivity analyses;
- exclusion rules;
- directionality and colocalization plans when relevant.

## The three assumptions in this example

The proposed instruments must satisfy:

1.  **Relevance:** the SNPs predict LDL cholesterol.
2.  **Independence:** the SNPs are not associated with confounders of
    LDL and CHD.
3.  **Exclusion restriction:** the SNPs affect CHD only through LDL,
    not through another pathway (for example, through HDL or
    triglycerides).

The first assumption can be investigated statistically. The other two
require study design, biological reasoning and sensitivity analyses;
they cannot be proved from one p-value.


<div class="figure" style="text-align: center">

<img src="Complete-MR-Analysis-in-R_files/figure-gfm/workflow-figure-1.png" alt="Figure 1. The complete MR workflow. Analysis begins with the causal question and ends with an interpretation that integrates the primary estimate, diagnostics and assumptions."  />
<p class="caption">

Figure 1. The complete MR workflow. Analysis begins with the causal
question and ends with an interpretation that integrates the primary
estimate, diagnostics and assumptions.
</p>

</div>

# Part II: Run the workflow with TwoSampleMR

# Install and record the software

`TwoSampleMR` interfaces and defaults can change. At the time this
chapter was prepared, the official documentation described version
0.7.9.

``` r
install.packages("remotes")
remotes::install_github("MRCIEU/TwoSampleMR")

library(TwoSampleMR)
packageVersion("TwoSampleMR")
```

Do not reinstall packages every time the analysis runs. Use a
project-specific package environment such as `renv` when reproducibility
matters.

# Import local exposure data

Assume the exposure file is:

``` text
data/exposure_gwas.tsv
```

and contains columns named:

``` text
SNP, beta, se, effect_allele, other_allele,
eaf, pval, samplesize, units, chr, pos
```

``` r
library(TwoSampleMR)

exposure_dat <- read_exposure_data(
  filename = "data/exposure_gwas.tsv",
  sep = "\t",
  snp_col = "SNP",
  beta_col = "beta",
  se_col = "se",
  effect_allele_col = "effect_allele",
  other_allele_col = "other_allele",
  eaf_col = "eaf",
  pval_col = "pval",
  samplesize_col = "samplesize",
  units_col = "units",
  chr_col = "chr",
  pos_col = "pos",
  phenotype_col = "Phenotype",
  clump = FALSE
)

exposure_dat <- subset(
  exposure_dat,
  pval.exposure < 5e-8
)
```

Do not select instruments from a file containing only rounded top
results if the full information required for clumping and lookup is
unavailable.

# Perform LD clumping

``` r
exposure_dat <- clump_data(
  exposure_dat,
  clump_kb = 10000,
  clump_r2 = 0.001,
  clump_p1 = 5e-8,
  pop = "EUR"
)
```

The ancestry argument must match the study population. The current
online reference contains common biallelic SNPs from 1000 Genomes
super-populations and may omit variants. For large or reproducible
analyses, local PLINK clumping with a suitable ancestry-matched
reference panel is often preferable.

Record the exact threshold, window, reference panel and excluded
variants.

# Import local outcome data

``` r
outcome_dat <- read_outcome_data(
  filename = "data/outcome_gwas.tsv",
  snps = exposure_dat$SNP,
  sep = "\t",
  snp_col = "SNP",
  beta_col = "beta",
  se_col = "se",
  effect_allele_col = "effect_allele",
  other_allele_col = "other_allele",
  eaf_col = "eaf",
  pval_col = "pval",
  samplesize_col = "samplesize",
  ncase_col = "ncase",
  ncontrol_col = "ncontrol",
  units_col = "units",
  chr_col = "chr",
  pos_col = "pos",
  phenotype_col = "Phenotype"
)
```

If an exposure SNP is missing from the outcome file, decide in advance
whether proxies are allowed and how they will be selected and aligned.
Preserve a lookup log.

# Harmonize exposure and outcome

``` r
harmonized_dat <- harmonise_data(
  exposure_dat = exposure_dat,
  outcome_dat = outcome_dat,
  action = 2
)

table(harmonized_dat$mr_keep)
table(harmonized_dat$remove)
table(harmonized_dat$palindromic)
table(harmonized_dat$ambiguous)

excluded_variants <- subset(
  harmonized_dat,
  !mr_keep
)

analysis_dat <- subset(
  harmonized_dat,
  mr_keep
)
```

`action = 2` uses allele frequencies to try to orient palindromic
variants where possible. Inspect the resulting flags rather than
assuming harmonization succeeded merely because the function returned an
object.

Never delete excluded rows before saving the audit trail.

# Run the primary and sensitivity estimators

``` r
method_list <- c(
  "mr_ivw_mre",
  "mr_ivw_fe",
  "mr_weighted_median",
  "mr_egger_regression",
  "mr_weighted_mode"
)

mr_results <- mr(
  analysis_dat,
  method_list = method_list
)

mr_results
```

Choose and document the primary method before seeing the preferred
result. With several independent variants, multiplicative random-effects
IVW is commonly used as a primary analysis, but the decision should
match the design and prespecified protocol.

# Convert results for a binary outcome

``` r
odds_ratio_results <- generate_odds_ratios(mr_results)
odds_ratio_results
```

Exponentiate only when the MR beta is on a log-odds or other log scale
for which exponentiation is meaningful. Do not exponentiate a
continuous-outcome difference.

# Run diagnostic analyses

``` r
heterogeneity_results <- mr_heterogeneity(
  analysis_dat,
  method_list = c("mr_ivw", "mr_egger_regression")
)

egger_intercept_results <- mr_pleiotropy_test(
  analysis_dat
)

single_snp_results <- mr_singlesnp(
  analysis_dat
)

leave_one_out_results <- mr_leaveoneout(
  analysis_dat
)

direction_results <- directionality_test(
  analysis_dat
)
```

Directionality testing requires correctly specified units and sufficient
sample information. Binary traits need suitable conversion to
correlations or variance explained. Do not accept automatically inferred
values without checking the assumptions.

# Produce standard figures

``` r
scatter_plots <- mr_scatter_plot(
  mr_results,
  analysis_dat
)

forest_plots <- mr_forest_plot(
  single_snp_results
)

funnel_plots <- mr_funnel_plot(
  single_snp_results
)

leave_one_out_plots <- mr_leaveoneout_plot(
  leave_one_out_results
)

scatter_plots[[1]]
forest_plots[[1]]
funnel_plots[[1]]
leave_one_out_plots[[1]]
```

# Optional OpenGWAS workflow

If exposure and outcome GWAS are available in IEU OpenGWAS:

``` r
library(TwoSampleMR)

exposure_id <- "replace_with_exposure_id"
outcome_id <- "replace_with_outcome_id"

exposure_dat <- extract_instruments(
  outcomes = exposure_id,
  p1 = 5e-8,
  clump = TRUE,
  r2 = 0.001,
  kb = 10000
)

outcome_dat <- extract_outcome_data(
  snps = exposure_dat$SNP,
  outcomes = outcome_id,
  proxies = TRUE,
  rsq = 0.8
)

analysis_dat <- harmonise_data(
  exposure_dat,
  outcome_dat,
  action = 2
)

analysis_dat <- subset(analysis_dat, mr_keep)
mr_results <- mr(analysis_dat)
```

Online access may require an OpenGWAS account and JWT. API allowances,
dataset availability and package interfaces can change. Record GWAS IDs,
metadata retrieval date, package version and downloaded data where
licensing allows.

# Part III: Save a reproducible analysis record

# Create an output directory

``` r
output_directory <- "results/chapter14_mr"
dir.create(
  output_directory,
  recursive = TRUE,
  showWarnings = FALSE
)

write.csv(
  analysis_dat,
  file.path(output_directory, "harmonized_analysis_data.csv"),
  row.names = FALSE
)

write.csv(
  excluded_variants,
  file.path(output_directory, "excluded_variants.csv"),
  row.names = FALSE
)

write.csv(
  mr_results,
  file.path(output_directory, "mr_method_results.csv"),
  row.names = FALSE
)

write.csv(
  odds_ratio_results,
  file.path(output_directory, "mr_odds_ratio_results.csv"),
  row.names = FALSE
)

write.csv(
  heterogeneity_results,
  file.path(output_directory, "heterogeneity_results.csv"),
  row.names = FALSE
)

write.csv(
  egger_intercept_results,
  file.path(output_directory, "egger_intercept_results.csv"),
  row.names = FALSE
)

write.csv(
  leave_one_out_results,
  file.path(output_directory, "leave_one_out_results.csv"),
  row.names = FALSE
)

writeLines(
  capture.output(sessionInfo()),
  file.path(output_directory, "session_info.txt")
)
```

## Save package figures

``` r
ggplot2::ggsave(
  file.path(output_directory, "mr_scatter_plot.png"),
  scatter_plots[[1]],
  width = 9,
  height = 6,
  dpi = 300
)

ggplot2::ggsave(
  file.path(output_directory, "mr_forest_plot.png"),
  forest_plots[[1]],
  width = 9,
  height = 7,
  dpi = 300
)

ggplot2::ggsave(
  file.path(output_directory, "mr_funnel_plot.png"),
  funnel_plots[[1]],
  width = 9,
  height = 6,
  dpi = 300
)

ggplot2::ggsave(
  file.path(output_directory, "mr_leave_one_out_plot.png"),
  leave_one_out_plots[[1]],
  width = 9,
  height = 7,
  dpi = 300
)
```

# Recommended project structure

``` text
Mendelian-Randomization/
|-- data/
|   |-- exposure_gwas.tsv
|   `-- outcome_gwas.tsv
|-- R/
|   |-- 01_prepare_data.R
|   |-- 02_harmonize.R
|   |-- 03_primary_mr.R
|   `-- 04_sensitivity.R
|-- results/
|   `-- chapter14_mr/
|-- chapters/
|   `-- 14-Complete-MR-Analysis-in-R.Rmd
|-- renv.lock
`-- README.md
```

Do not commit restricted participant-level data or credentials to
GitHub. Keep access tokens in environment variables or an untracked
`.Renviron` file and add sensitive paths to `.gitignore`.

# A results table suitable for a report

An applied report should include at least:

| Method | SNPs | Effect scale | Estimate | 95% CI | P-value | Role |
|:---|---:|:---|---:|:---|---:|:---|
| IVW multiplicative random effects | K | Log odds or OR | Value | Lower–upper | Value | Prespecified primary |
| Weighted median | K | Same scale | Value | Lower–upper | Value | Robustness check |
| MR-Egger | K | Same scale | Value | Lower–upper | Value | Pleiotropy-sensitive check |
| Weighted mode | K | Same scale | Value | Lower–upper | Value | Additional robustness check |

Add a separate diagnostic table for:

- SNP-level and combined strength;
- Cochran’s Q;
- MR-Egger intercept;
- directionality;
- leave-one-out range;
- excluded variants;
- sample overlap;
- colocalization when appropriate.

# How to write the conclusion

## Weak conclusion

> LDL cholesterol causes coronary heart disease because IVW was
> significant.

This statement ignores assumptions, sensitivity analyses, effect scale
and uncertainty.

## Better conclusion, from the real-data example

> Using 28 lipid-associated genetic variants (Waterworth et al. 2010),
> genetically predicted LDL cholesterol increased the risk of coronary
> heart disease: IVW OR 1.31 per 10% higher LDL (95% CI 1.19–1.45),
> with consistent estimates from MR-Egger (1.36, 1.18–1.57) and the
> weighted median (1.29, 1.20–1.40), and no evidence of directional
> pleiotropy (MR-Egger intercept p = 0.45). Heterogeneity was high
> (I² 73%), so not every variant may be a valid instrument. These
> results are consistent with a causal effect of LDL on CHD under the
> instrumental-variable assumptions. They cannot prove the absence of
> horizontal pleiotropy, and the genetically proxied lifelong contrast
> should not be read as the effect of a specific short-term treatment.

The phrase **“consistent with a causal effect under the assumptions”**
is accurate and scientifically stronger than an unsupported claim of
proof. Chapter 20 shows the same analysis for HDL, where the methods
disagree and the honest conclusion is different.

# Decision framework for conflicting results

## IVW significant, robust methods similar

This is a coherent pattern, but still assess directionality, data
quality, biological pathways and sample overlap.

## IVW significant, weighted median near zero

The result may depend on invalid or influential instruments. Inspect
variant-level estimates, heterogeneity and instrument selection.

## IVW and weighted median agree, MR-Egger is imprecise

This is common because MR-Egger has lower precision. Compare effect
direction and confidence intervals rather than using only the Egger
p-value.

## MR-Egger intercept is significant

Directional pleiotropy may be present. Investigate SNPs and biological
pathways, use robust estimators and reconsider the instrument set. Do
not simply remove variants until the intercept becomes non-significant.

## Cochran’s Q is significant

The SNP-specific estimates vary more than expected. Use a random-effects
model, inspect outliers and pleiotropy, and determine whether variants
proxy different mechanisms.

## Leave-one-out changes the conclusion

The result is driven by one variant. Investigate that locus, phenotype
associations, LD, allele alignment and colocalization where relevant.

## Directionality is reversed

Reconsider the phenotype definitions, measurement error, binary-trait
calculations, reverse direction and instrument validity before making a
causal claim.

# Common practical errors

## Error 1: Using odds ratios as beta values

If a GWAS reports odds ratios, convert them before analysis:

``` r
outcome_data$beta <- log(outcome_data$odds_ratio)
```

Do not take the logarithm twice.

## Error 2: Ignoring allele alignment

A positive exposure effect paired with an outcome effect for the
opposite allele reverses the ratio sign. Harmonization is essential.

## Error 3: Using correlated SNPs as independent instruments

This double-counts information and can make confidence intervals too
narrow. Clump variants or use an LD-aware estimator.

## Error 4: Choosing methods after seeing results

Changing the primary estimator because it gives the preferred conclusion
is selective analysis. Prespecify the main method and explain
deviations.

## Error 5: Treating every sensitivity method as a vote

The estimators rely on different assumptions. Four significant methods
do not equal four independent experiments.

## Error 6: Reporting only p-values

Report effect size, unit, confidence interval, instrument count and
diagnostics.

## Error 7: Hiding removed variants

Save every excluded SNP and the reason for exclusion.

## Error 8: Interpreting a null result as proof of no effect

A wide confidence interval may include both benefit and harm. Discuss
statistical power and the range of effects compatible with the data.

## Error 9: Forgetting sample overlap

Overlap between exposure and outcome GWAS can move weak-instrument bias
toward the confounded observational association. Report known or
estimated overlap.

## Error 10: Committing credentials to GitHub

Never place JWTs, passwords or private data in R scripts, R Markdown,
Git history or screenshots.

# Complete analysis checklist

## Before R

- [ ] State the causal question and estimand.
- [ ] Draw the causal diagram.
- [ ] Define the exposure and outcome precisely.
- [ ] Select GWAS with compatible populations and units.
- [ ] Record sample overlap.
- [ ] Prespecify instrument and analysis rules.

## Data preparation

- [ ] Verify column meanings and effect scales.
- [ ] Check genome build and variant identifiers.
- [ ] Select instruments using the prespecified threshold.
- [ ] Perform ancestry-matched LD clumping.
- [ ] Extract the same SNPs from the outcome.
- [ ] Document proxies and missing variants.
- [ ] Harmonize alleles and audit flags.

## Main analysis

- [ ] Calculate instrument strength.
- [ ] Run the prespecified IVW model.
- [ ] Report beta or OR with 95% confidence interval.
- [ ] State the exposure unit and outcome scale.

## Sensitivity analysis

- [ ] Weighted median.
- [ ] MR-Egger slope and intercept.
- [ ] Weighted mode where appropriate.
- [ ] Cochran’s Q.
- [ ] Single-SNP estimates.
- [ ] Leave-one-out analysis.
- [ ] Funnel and scatter plots.
- [ ] Directionality analysis.
- [ ] Outlier, colocalization or other design-specific checks.

## Reporting

- [ ] Save harmonized and excluded-variant tables.
- [ ] Save all estimates and diagnostics.
- [ ] Record software versions and session information.
- [ ] Describe discrepancies across methods.
- [ ] State untestable assumptions.
- [ ] Avoid equating genetic proxies with clinical interventions.
- [ ] Follow STROBE-MR reporting guidance.

# Knowledge check

## Question 1

Why is `exp(beta)` used in this chapter?

<details>

<summary>

Answer
</summary>

The outcome beta is on the log-odds scale. Exponentiating a log odds
ratio produces an odds ratio. This conversion would not be appropriate
automatically for a continuous outcome measured as a mean difference.

</details>

## Question 2

The combined F statistic is high. Which MR assumptions have been
established?

<details>

<summary>

Answer
</summary>

The result supports instrument relevance. It does not establish
independence from confounders or exclusion restriction.

</details>

## Question 3

Why is a weighted regression through the origin used for IVW?

<details>

<summary>

Answer
</summary>

Under the standard valid-instrument model, a SNP with no association
with the exposure should have no association with the outcome through
the exposure. The slope represents the common causal effect. Allowing an
intercept corresponds to a different model, such as MR-Egger.

</details>

## Question 4

The MR-Egger intercept p-value is 0.80. Does this prove that horizontal
pleiotropy is absent?

<details>

<summary>

Answer
</summary>

No. The intercept test examines average directional pleiotropy under
assumptions and may have low power. Balanced pleiotropy, individual
invalid variants or violations of InSIDE may still exist.

</details>

## Question 5

What does a stable leave-one-out analysis show?

<details>

<summary>

Answer
</summary>

It shows that removing any single included SNP does not materially
change the estimate. It does not rule out a shared bias affecting
several or all instruments.

</details>

## Question 6

Why must excluded variants be saved?

<details>

<summary>

Answer
</summary>

The exclusion record makes the analysis auditable. It shows which
variants were lost because of missingness, ambiguity, allele problems,
LD or prespecified biological rules and prevents undocumented selective
removal.

</details>

# Chapter summary

- A complete MR analysis begins with a defined causal question, not an R
  function.
- Summary-statistics columns must be understood before importing them.
- Harmonization aligns exposure and outcome effects to the same allele.
- Instrument strength supports relevance but cannot validate all MR
  assumptions.
- IVW supplies the main estimate in many multi-SNP analyses.
- Weighted median, MR-Egger and weighted mode examine robustness under
  different assumptions.
- Cochran’s Q, single-SNP, funnel and leave-one-out analyses diagnose
  inconsistency and influence.
- Log-odds estimates can be exponentiated to odds ratios, but odds are
  not absolute risks.
- Similar results across methods strengthen coherence; they do not prove
  causality.
- Reproducibility requires saved inputs, exclusions, outputs, figures
  and software versions.
- The final conclusion must integrate effect size, uncertainty,
  diagnostics, biology and untestable assumptions.
- Every step above is worked through by hand on real data in
  Chapters 16–20.

# References

1.  Davey Smith G, Hemani G. Mendelian randomization: genetic anchors
    for causal inference in epidemiological studies. *Human Molecular
    Genetics*. 2014;23(R1):R89–R98.
    [doi:10.1093/hmg/ddu328](https://doi.org/10.1093/hmg/ddu328)

2.  Burgess S, Butterworth A, Thompson SG. Mendelian randomization
    analysis with multiple genetic variants using summarized data.
    *Genetic Epidemiology*. 2013;37(7):658–665.
    [doi:10.1002/gepi.21758](https://doi.org/10.1002/gepi.21758)

3.  Burgess S, Thompson SG. Avoiding bias from weak instruments in
    Mendelian randomization studies. *International Journal of
    Epidemiology*. 2011;40(3):755–764.
    [doi:10.1093/ije/dyr036](https://doi.org/10.1093/ije/dyr036)

4.  Bowden J, Davey Smith G, Burgess S. Mendelian randomization with
    invalid instruments: effect estimation and bias detection through
    Egger regression. *International Journal of Epidemiology*.
    2015;44(2):512–525.
    [doi:10.1093/ije/dyv080](https://doi.org/10.1093/ije/dyv080)

5.  Bowden J, Davey Smith G, Haycock PC, Burgess S. Consistent
    estimation in Mendelian randomization with some invalid instruments
    using a weighted median estimator. *Genetic Epidemiology*.
    2016;40(4):304–314.
    [doi:10.1002/gepi.21965](https://doi.org/10.1002/gepi.21965)

6.  Hartwig FP, Davey Smith G, Bowden J. Robust inference in summary
    data Mendelian randomization via the zero modal pleiotropy
    assumption. *International Journal of Epidemiology*.
    2017;46(6):1985–1998.
    [doi:10.1093/ije/dyx102](https://doi.org/10.1093/ije/dyx102)

7.  Hemani G, Zheng J, Elsworth B, et al. The MR-Base platform supports
    systematic causal inference across the human phenome. *eLife*.
    2018;7:e34408.
    [doi:10.7554/eLife.34408](https://doi.org/10.7554/eLife.34408)

8.  Hemani G, Bowden J, Davey Smith G. Evaluating the potential role of
    pleiotropy in Mendelian randomization studies. *Human Molecular
    Genetics*. 2018;27(R2):R195–R208.
    [doi:10.1093/hmg/ddy163](https://doi.org/10.1093/hmg/ddy163)

9.  Hemani G, Tilling K, Davey Smith G. Orienting the causal
    relationship between imprecisely measured traits using GWAS summary
    data. *PLoS Genetics*. 2017;13(11):e1007081.
    [doi:10.1371/journal.pgen.1007081](https://doi.org/10.1371/journal.pgen.1007081)

10. Verbanck M, Chen CY, Neale B, Do R. Detection of widespread
    horizontal pleiotropy in causal relationships inferred from
    Mendelian randomization between complex traits and diseases. *Nature
    Genetics*. 2018;50(5):693–698.
    [doi:10.1038/s41588-018-0099-7](https://doi.org/10.1038/s41588-018-0099-7)

11. Sanderson E, Glymour MM, Holmes MV, et al. Mendelian randomization.
    *Nature Reviews Methods Primers*. 2022;2:6.
    [doi:10.1038/s43586-021-00092-5](https://doi.org/10.1038/s43586-021-00092-5)

12. Burgess S, Davey Smith G, Davies NM, et al. Guidelines for
    performing Mendelian randomization investigations: update for
    summer 2023. *Wellcome Open Research*. 2023;4:186.
    [doi:10.12688/wellcomeopenres.15555.3](https://doi.org/10.12688/wellcomeopenres.15555.3)

13. Skrivankova VW, Richmond RC, Woolf BAR, et al. Strengthening the
    reporting of observational studies in epidemiology using Mendelian
    randomization: the STROBE-MR statement. *JAMA*.
    2021;326(16):1614–1621.
    [doi:10.1001/jama.2021.18236](https://doi.org/10.1001/jama.2021.18236)

14. Skrivankova VW, Richmond RC, Woolf BAR, et al. Strengthening the
    reporting of observational studies in epidemiology using Mendelian
    randomisation: explanation and elaboration. *BMJ*. 2021;375:n2233.
    [doi:10.1136/bmj.n2233](https://doi.org/10.1136/bmj.n2233)

15. MRC Integrative Epidemiology Unit. *TwoSampleMR 0.7.9 documentation:
    exposure data*. Accessed 3 September 2026. [Exposure-data
    guide](https://mrcieu.github.io/TwoSampleMR/articles/exposure.html)

16. MRC Integrative Epidemiology Unit. *TwoSampleMR 0.7.9 documentation:
    outcome data*. Accessed 3 September 2026. [Outcome-data
    guide](https://mrcieu.github.io/TwoSampleMR/articles/outcome.html)

17. MRC Integrative Epidemiology Unit. *TwoSampleMR 0.7.9 documentation:
    performing MR*. Accessed 3 September 2026. [Analysis
    guide](https://mrcieu.github.io/TwoSampleMR/articles/perform_mr.html)

18. MRC Integrative Epidemiology Unit. *TwoSampleMR 0.7.9 function
    reference*. Accessed 3 September 2026. [Package
    reference](https://mrcieu.github.io/TwoSampleMR/reference/index.html)

19. Waterworth DM, Ricketts SL, Song K, et al. Genetic variants
    influencing circulating lipid levels and risk of coronary artery
    disease. *Arteriosclerosis, Thrombosis, and Vascular Biology*.
    2010;30(11):2264–2276.

------------------------------------------------------------------------

**Previous chapter:** [Advanced Mendelian
Randomization](13-Advanced-Mendelian-Randomization.md)  
**Next chapter:** Interpretation, Reporting and Capstone Project
