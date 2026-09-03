Chapter 9: Estimating Causal Effects
================

# What this chapter does

The earlier chapters built the ingredients of a Mendelian randomization
(MR) study: a clear question, suitable genetic instruments, compatible
GWAS data and correct allele harmonization. This chapter turns those
ingredients into a numerical causal-effect estimate.

The arithmetic is usually simple. The difficult part is deciding whether
the estimate deserves a causal interpretation.

We will begin with one genetic variant and then combine several
independent variants. The examples use fictional data so every step can
be inspected and reproduced.

# The question behind the calculation

Suppose a genetic variant changes an exposure and is also associated
with an outcome.

For example:

- Each additional exposure-increasing allele raises LDL cholesterol by
  0.20 mmol/L.
- The same allele raises log odds of coronary heart disease by 0.08.

The genetic association with the outcome represents the consequence of
the genetic association with the exposure **only if the
instrumental-variable assumptions are sufficiently credible**.

The calculation asks:

> If a 0.20-unit genetically predicted difference in the exposure
> corresponds to a 0.08-unit difference in the outcome, what outcome
> difference corresponds to a one-unit difference in the exposure?

The answer is 0.08 divided by 0.20, which equals 0.40.

# One genetic variant: the Wald ratio

With one SNP, the basic MR estimate is called the **Wald ratio** or
**ratio estimate**.

Use this GitHub-safe notation:

> Wald ratio = SNP–outcome beta / SNP–exposure beta

or, using short variable names:

> MR estimate = beta_GY / beta_GX

where:

- `beta_GX` is the estimated association of the SNP with the exposure.
- `beta_GY` is the estimated association of the same SNP with the
  outcome.
- Both associations must refer to the same effect allele.

For the LDL example:

``` text
MR estimate = 0.08 / 0.20 = 0.40
```

The result means that a one-unit higher **genetically predicted
exposure** is associated with a 0.40-unit higher outcome on the scale
used by the outcome GWAS.

<div class="figure" style="text-align: center">

<img src="Estimating-Causal-Effects_files/figure-gfm/wald-ratio-figure-1.png" alt="Figure 1. The Wald ratio rescales the SNP–outcome association to a one-unit difference in the exposure. The fictional SNP changes the exposure by 0.20 unit and the outcome by 0.08 unit, giving 0.08 / 0.20 = 0.40."  />
<p class="caption">

Figure 1. The Wald ratio rescales the SNP–outcome association to a
one-unit difference in the exposure. The fictional SNP changes the
exposure by 0.20 unit and the outcome by 0.08 unit, giving 0.08 / 0.20 =
0.40.
</p>

</div>

## Why division is used

The SNP is a measuring tool, not the exposure unit we ultimately want to
interpret.

The numerator tells us how strongly the SNP is associated with the
outcome. The denominator tells us how much exposure difference the SNP
produces. Dividing removes the SNP scale and expresses the result per
one-unit difference in the exposure.

This is similar to calculating fuel consumption:

> fuel used per kilometre = fuel used / distance travelled

In MR:

> outcome difference per exposure unit = outcome difference / exposure
> difference

The analogy explains the arithmetic, but it does not prove the genetic
variant is valid. A broken fuel gauge gives a misleading
fuel-consumption estimate; an invalid genetic instrument gives a
misleading MR estimate.

# A complete one-SNP example in R

The following code calculates the estimate from the fictional LDL
example.

``` r
beta_GX <- 0.20
se_GX   <- 0.04

beta_GY <- 0.08
se_GY   <- 0.03

wald_estimate <- beta_GY / beta_GX
wald_estimate
```

    ## [1] 0.4

The estimate is `0.40` outcome-scale units per one-unit higher
genetically predicted exposure.

## Approximate uncertainty

An estimate without uncertainty is incomplete. A standard error
describes how much the estimate would be expected to vary because the
GWAS associations were estimated from samples rather than known exactly.

A commonly used first-order approximation treats uncertainty in the
SNP–exposure association as small:

> SE of Wald ratio = SE of beta_GY / absolute value of beta_GX

``` r
wald_se <- se_GY / abs(beta_GX)

wald_ci_low  <- wald_estimate - 1.96 * wald_se
wald_ci_high <- wald_estimate + 1.96 * wald_se
wald_p <- 2 * pnorm(-abs(wald_estimate / wald_se))

c(
  estimate = wald_estimate,
  standard_error = wald_se,
  lower_95_CI = wald_ci_low,
  upper_95_CI = wald_ci_high,
  p_value = wald_p
)
```

    ##       estimate standard_error    lower_95_CI    upper_95_CI        p_value 
    ##    0.400000000    0.150000000    0.106000000    0.694000000    0.007660761

For this example:

``` text
Estimate = 0.40
SE       = 0.15
95% CI   = 0.11 to 0.69, approximately
P value  = 0.008, approximately
```

The confidence interval is a range of estimates reasonably compatible
with the data under the statistical model. It is **not** a guarantee
that there is a 95% probability that the true causal effect lies inside
this particular interval.

## A fuller delta-method approximation

The simple standard error ignores uncertainty in `beta_GX`. A fuller
approximation, assuming the two beta estimates are independent, is:

``` text
SE approximately equals the square root of:

(se_GY^2 / beta_GX^2) +
(beta_GY^2 * se_GX^2 / beta_GX^4)
```

``` r
wald_se_delta <- sqrt(
  se_GY^2 / beta_GX^2 +
  beta_GY^2 * se_GX^2 / beta_GX^4
)

wald_se_delta
```

    ## [1] 0.17

The two approximations are often similar when the SNP–exposure
association is estimated precisely. They can differ when the instrument
is weak. More sophisticated weak-instrument-robust methods may then be
needed.

Before reporting a result, state which method and software produced the
standard error. Do not mix an estimate from one method with uncertainty
from another.

# The sign of the estimate

The sign comes from both associations.

| SNP–exposure beta | SNP–outcome beta | Wald ratio | Meaning |
|:--:|:--:|:--:|:---|
| Positive | Positive | Positive | Higher genetically predicted exposure is associated with higher outcome |
| Positive | Negative | Negative | Higher genetically predicted exposure is associated with lower outcome |
| Negative | Positive | Negative | A higher exposure corresponds to a lower outcome after rescaling |
| Negative | Negative | Positive | Both associations point in the same rescaled direction |

This is why correct allele harmonization is essential. Reversing only
one association reverses the causal estimate.

The choice of exposure-increasing allele does not change a correctly
calculated ratio. If both betas are multiplied by −1, their ratio stays
the same.

# Interpreting the outcome scale

The same numerical estimate has different meanings depending on how the
outcome was analysed.

## Continuous outcome

If the outcome beta is measured in mmHg, an MR estimate of 0.40 means:

> A one-unit higher genetically predicted exposure is associated with
> 0.40 mmHg higher outcome, under the MR assumptions.

If the outcome was standardized, it means 0.40 standard deviations
rather than 0.40 natural units.

## Binary outcome

Logistic-regression GWAS usually provide a beta on the **log-odds**
scale. Exponentiating the MR estimate converts it to an odds ratio.

``` r
mr_log_odds <- 0.40
mr_odds_ratio <- exp(mr_log_odds)

mr_or_ci <- exp(c(
  lower = 0.40 - 1.96 * 0.15,
  estimate = 0.40,
  upper = 0.40 + 1.96 * 0.15
))

mr_odds_ratio
```

    ## [1] 1.491825

``` r
mr_or_ci
```

    ##    lower estimate    upper 
    ## 1.111822 1.491825 2.001706

For this example:

``` text
Odds ratio = exp(0.40) = 1.49, approximately
95% CI     = 1.11 to 2.00, approximately
```

Interpretation:

> The odds of the outcome are estimated to be 1.49 times as high per
> one-unit higher genetically predicted exposure, if the MR assumptions
> and statistical model are valid.

An odds ratio of 1.49 is also described as **49% higher odds**, not 49%
higher risk. Odds and probability are not the same.

## The exposure unit must be stated

An odds ratio is incomplete without the exposure scale.

Examples include an odds ratio per:

- 1 mmol/L higher LDL cholesterol.
- 10 mmHg higher systolic blood pressure.
- One standard-deviation higher body mass index.
- One-unit higher log-transformed biomarker.
- Doubling in a log2-transformed exposure.

If the exposure GWAS beta is measured per standard deviation, the MR
result is also per standard deviation. Do not relabel it as a
natural-unit effect without a valid conversion.

# Multiple genetic variants

With several independent SNPs, each SNP produces its own Wald ratio.

If the instruments are valid and estimate the same linear causal effect,
their ratio estimates should differ mainly because of sampling
variation. We can combine their information to obtain a more precise
overall estimate.

The following fictional data contain eight harmonized, independent SNPs.

``` r
mr_dat <- data.frame(
  SNP = paste0("rs", 201:208),
  beta_exposure = c(0.08, 0.11, 0.07, 0.15, 0.10, 0.13, 0.09, 0.12),
  se_exposure   = c(0.015, 0.018, 0.014, 0.020, 0.017, 0.019, 0.016, 0.018),
  beta_outcome  = c(0.029, 0.048, 0.020, 0.065, 0.035, 0.052, 0.041, 0.044),
  se_outcome    = c(0.014, 0.016, 0.013, 0.018, 0.015, 0.017, 0.014, 0.016)
)

mr_dat
```

    ##     SNP beta_exposure se_exposure beta_outcome se_outcome
    ## 1 rs201          0.08       0.015        0.029      0.014
    ## 2 rs202          0.11       0.018        0.048      0.016
    ## 3 rs203          0.07       0.014        0.020      0.013
    ## 4 rs204          0.15       0.020        0.065      0.018
    ## 5 rs205          0.10       0.017        0.035      0.015
    ## 6 rs206          0.13       0.019        0.052      0.017
    ## 7 rs207          0.09       0.016        0.041      0.014
    ## 8 rs208          0.12       0.018        0.044      0.016

## Calculate every SNP-specific estimate

``` r
mr_dat$ratio <- mr_dat$beta_outcome / mr_dat$beta_exposure
mr_dat$ratio_se <- mr_dat$se_outcome / abs(mr_dat$beta_exposure)
mr_dat$ci_low <- mr_dat$ratio - 1.96 * mr_dat$ratio_se
mr_dat$ci_high <- mr_dat$ratio + 1.96 * mr_dat$ratio_se

snp_results <- mr_dat[, c("SNP", "ratio", "ratio_se", "ci_low", "ci_high")]
snp_results[, -1] <- round(snp_results[, -1], 3)
snp_results
```

    ##     SNP ratio ratio_se ci_low ci_high
    ## 1 rs201 0.362    0.175  0.020   0.706
    ## 2 rs202 0.436    0.145  0.151   0.721
    ## 3 rs203 0.286    0.186 -0.078   0.650
    ## 4 rs204 0.433    0.120  0.198   0.669
    ## 5 rs205 0.350    0.150  0.056   0.644
    ## 6 rs206 0.400    0.131  0.144   0.656
    ## 7 rs207 0.456    0.156  0.151   0.760
    ## 8 rs208 0.367    0.133  0.105   0.628

Some confidence intervals are wide because one SNP contains limited
information. Combining several SNPs can improve precision, but only if
the method and assumptions are appropriate.

# Inverse-variance weighting

The usual main analysis with multiple independent SNPs is the
**inverse-variance weighted** method, abbreviated **IVW**.

The central idea is simple:

> More precise SNP estimates receive more influence; less precise SNP
> estimates receive less influence.

Variance is the square of the standard error. Inverse variance is:

> weight = 1 / SE squared

Thus, a smaller standard error gives a larger weight.

<div class="figure" style="text-align: center">

<img src="Estimating-Causal-Effects_files/figure-gfm/weighting-figure-1.png" alt="Figure 2. Inverse-variance weighting gives more influence to precise estimates. The sizes are illustrative: halving a standard error makes the inverse-variance weight four times as large."  />
<p class="caption">

Figure 2. Inverse-variance weighting gives more influence to precise
estimates. The sizes are illustrative: halving a standard error makes
the inverse-variance weight four times as large.
</p>

</div>

## IVW as a regression through the origin

IVW can be calculated by regressing the SNP–outcome associations on the
SNP–exposure associations:

- Each point is one SNP.
- The horizontal position is `beta_exposure`.
- The vertical position is `beta_outcome`.
- The line is forced through zero.
- Each SNP is weighted by the precision of its outcome association.
- The slope of the line is the IVW estimate.

For independent variants using first-order weights:

``` text
IVW estimate = sum(weight * beta_GX * beta_GY) /
               sum(weight * beta_GX^2)

where weight = 1 / se_GY^2
```

``` r
mr_dat$weight <- 1 / mr_dat$se_outcome^2

ivw_estimate <- with(
  mr_dat,
  sum(weight * beta_exposure * beta_outcome) /
    sum(weight * beta_exposure^2)
)

ivw_se_fixed <- with(
  mr_dat,
  sqrt(1 / sum(weight * beta_exposure^2))
)

ivw_ci <- ivw_estimate + c(-1, 1) * 1.96 * ivw_se_fixed
ivw_p <- 2 * pnorm(-abs(ivw_estimate / ivw_se_fixed))

c(
  estimate = ivw_estimate,
  standard_error = ivw_se_fixed,
  lower_95_CI = ivw_ci[1],
  upper_95_CI = ivw_ci[2],
  p_value = ivw_p
)
```

    ##       estimate standard_error    lower_95_CI    upper_95_CI        p_value 
    ##   3.939137e-01   5.137633e-02   2.932161e-01   4.946113e-01   1.757630e-14

The fictional result is approximately:

``` text
IVW estimate = 0.394
SE           = 0.051
95% CI       = 0.293 to 0.495
P value      < 0.001
```

<div class="figure" style="text-align: center">

<img src="Estimating-Causal-Effects_files/figure-gfm/ivw-scatter-figure-1.png" alt="Figure 3. IVW regression for eight fictional SNPs. The slope of the weighted line through the origin is the estimated outcome difference per one-unit difference in the exposure."  />
<p class="caption">

Figure 3. IVW regression for eight fictional SNPs. The slope of the
weighted line through the origin is the estimated outcome difference per
one-unit difference in the exposure.
</p>

</div>

## IVW as a weighted average of ratio estimates

Under first-order weighting and independent SNPs, the same estimate can
also be viewed as a weighted average of the SNP-specific ratios. The
effective ratio weight is proportional to:

``` text
beta_GX^2 / se_GY^2
```

A SNP generally contributes more information when it has:

- A stronger association with the exposure.
- A more precise association with the outcome.

``` r
mr_dat$ratio_weight <- mr_dat$beta_exposure^2 / mr_dat$se_outcome^2

ivw_from_ratios <- with(
  mr_dat,
  sum(ratio_weight * ratio) / sum(ratio_weight)
)

c(
  regression_form = ivw_estimate,
  weighted_ratio_form = ivw_from_ratios
)
```

    ##     regression_form weighted_ratio_form 
    ##           0.3939137           0.3939137

The two values are the same apart from numerical rounding.

# A forest plot of SNP estimates

A forest plot shows the estimate and confidence interval for every SNP
plus the combined IVW result. It helps reveal whether the variants tell
a broadly consistent story.

<div class="figure" style="text-align: center">

<img src="Estimating-Causal-Effects_files/figure-gfm/forest-plot-1.png" alt="Figure 4. SNP-specific Wald ratios and the combined fixed-effect IVW estimate for fictional data. Wide intervals show that individual variants are imprecise; the combined estimate uses information from all eight variants."  />
<p class="caption">

Figure 4. SNP-specific Wald ratios and the combined fixed-effect IVW
estimate for fictional data. Wide intervals show that individual
variants are imprecise; the combined estimate uses information from all
eight variants.
</p>

</div>

A forest plot is a diagnostic view, not a validity certificate. Similar
estimates can still share the same bias, and one unusual estimate may
reflect sampling variation rather than pleiotropy. Formal and graphical
sensitivity analyses are developed in later chapters.

# Fixed-effect and multiplicative random-effects IVW

Two common IVW versions differ mainly in how they handle extra
between-SNP variability.

| Method | Main idea | Practical interpretation |
|:---|:---|:---|
| Fixed-effect IVW | Treats differences among SNP estimates as sampling variation under one common effect | Can give overly narrow uncertainty when variants disagree more than expected |
| Multiplicative random-effects IVW | Inflates uncertainty when residual variability is greater than expected | Often used as a main IVW analysis with several SNPs |

The multiplicative random-effects version commonly keeps the same slope
as fixed-effect IVW but scales its standard error using residual
heterogeneity. Some implementations do not allow under-dispersion to
make the random-effects standard error smaller than the fixed-effect
standard error.

The choice should be stated in the protocol and results. A
random-effects model does not repair directional pleiotropy or invalid
instruments; it changes the uncertainty model.

# Using TwoSampleMR

After harmonization, `TwoSampleMR` can perform the standard methods.
Package interfaces and defaults can change, so record the package
version and inspect the current documentation.

``` r
library(TwoSampleMR)

# harmonized_dat is the output from harmonise_data()
mr_results <- mr(harmonized_dat)
mr_results

# Obtain one Wald ratio for every SNP
single_snp_results <- mr_singlesnp(harmonized_dat)
single_snp_results

# Create standard plots
mr_scatter_plot(mr_results, harmonized_dat)
mr_forest_plot(single_snp_results)
```

To call specific estimators directly:

``` r
wald_result <- mr_wald_ratio(
  b_exp = 0.20,
  b_out = 0.08,
  se_exp = 0.04,
  se_out = 0.03,
  parameters = default_parameters()
)

ivw_result <- mr_ivw(
  b_exp = harmonized_dat$beta.exposure,
  b_out = harmonized_dat$beta.outcome,
  se_exp = harmonized_dat$se.exposure,
  se_out = harmonized_dat$se.outcome,
  parameters = default_parameters()
)
```

The current `TwoSampleMR::mr_ivw()` documentation describes its default
as multiplicative random-effects IVW. Always report the function,
package version and method name shown in the output rather than writing
only “IVW.”

# What IVW assumes

IVW gives a causal estimate only under substantive and statistical
assumptions.

## The three core instrumental-variable assumptions

For each valid instrument:

1.  **Relevance:** the variant is associated with the exposure.
2.  **Independence:** the variant is not associated with confounders of
    the exposure–outcome relationship.
3.  **Exclusion restriction:** the variant affects the outcome only
    through the exposure pathway being studied.

## Additional practical assumptions

The basic summary-data IVW analysis also relies on conditions such as:

- Exposure and outcome associations are correctly aligned.
- SNPs are independent, or their correlation is modelled correctly.
- GWAS estimates use compatible populations and phenotype definitions.
- Weak-instrument bias is not dominating the analysis.
- Sample overlap is understood and handled appropriately.
- The chosen effect model is appropriate.
- Measurement error in SNP–exposure estimates is small enough for the
  weighting method, or is addressed by a suitable method.

When all instruments are valid, forcing the IVW line through zero is
sensible: a SNP with no effect on the exposure should have no effect on
the outcome through that exposure. Horizontal pleiotropy breaks this
logic.

# How mistakes affect the estimate

| Problem | Likely effect on the MR result |
|:---|:---|
| Wrong allele sign for one beta | Reverses that SNP’s ratio and may distort IVW |
| Outcome odds ratio entered instead of log odds beta | Produces a meaningless ratio on the wrong scale |
| Exposure unit misunderstood | Produces a numerically correct but wrongly labelled result |
| Correlated SNPs treated as independent | Counts overlapping genetic information more than once and misstates precision |
| Weak instruments | Can bias estimates and invalidate usual confidence intervals |
| Horizontal pleiotropy | The SNP–outcome association may not represent only the exposure pathway |
| Severe heterogeneity ignored | Can make fixed-effect uncertainty too small and signal assumption violations |
| Selecting methods after seeing results | Encourages selective reporting and unstable conclusions |

# Statistical significance is not causality

A small P value answers a narrow question about compatibility with a
null value under a statistical model. It does not show that:

- The genetic instruments are valid.
- Horizontal pleiotropy is absent.
- Population stratification is controlled.
- The exposure and outcome GWAS are comparable.
- The effect is clinically important.
- A short-term intervention will reproduce a lifelong genetic effect.

Likewise, a confidence interval that includes zero does not prove no
causal effect exists. It may indicate limited precision, weak
instruments or an effect too small to detect with the available data.

A good conclusion combines:

1.  Effect size and units.
2.  Confidence interval and P value.
3.  Instrument strength.
4.  Agreement across sensitivity analyses.
5.  Evidence about pleiotropy and heterogeneity.
6.  Population and study-design limitations.
7.  Biological and clinical plausibility.

# A reporting template

Use language like this:

> Using eight independent genetic variants, multiplicative
> random-effects IVW estimated a 0.39-unit difference in the outcome per
> one-unit higher genetically predicted exposure (95% CI 0.29 to 0.49).
> The estimate assumes valid instruments and should be interpreted
> alongside instrument-strength, heterogeneity and pleiotropy analyses.

For a binary outcome:

> The IVW odds ratio was 1.49 per one-standard-deviation higher
> genetically predicted exposure (95% CI 1.11 to 2.00). This describes
> odds, not absolute risk, and does not by itself prove that an
> intervention would produce the same effect.

Always replace the fictional values with the actual method, scale and
results.

# Estimation protocol

## Before calculating

- State the exposure, outcome, population and causal contrast.
- Confirm all SNPs passed the instrument-selection protocol.
- Confirm exposure and outcome betas refer to the same effect allele.
- Confirm beta and standard-error scales.
- Convert outcome odds ratios to log odds when necessary.
- Confirm SNPs are independent or prepare an LD correlation matrix.
- Pre-specify the main and sensitivity estimators.

## For one SNP

- Calculate the Wald ratio.
- Calculate and name the uncertainty method.
- Report the estimate, SE, 95% CI and P value.
- State exposure and outcome units.
- Explain that no multi-SNP pleiotropy comparison is possible.

## For multiple SNPs

- Calculate and inspect all SNP-specific ratios.
- Run the pre-specified IVW model.
- State fixed-effect or multiplicative random-effects IVW.
- Produce a scatter plot and forest plot.
- Preserve the exact data used in estimation.
- Continue to heterogeneity, pleiotropy and sensitivity analyses.

## Reproducibility record

Save:

- Analysis date.
- GWAS identifiers and versions.
- Harmonized analysis table.
- SNP exclusion log.
- Complete code.
- R version and package versions.
- Random seed for any stochastic method.
- Numerical results before rounding.
- Figures and captions.

# Common misunderstandings

## “The ratio is causal because it is called an MR estimate”

No. It is a causal estimate only when the necessary assumptions are
sufficiently credible.

## “A larger SNP beta should always receive more weight”

Not by itself. Weight depends on the information and uncertainty used by
the estimator. Under first-order IVW, stronger exposure associations and
more precise outcome associations usually contribute more information.

## “IVW is just the ordinary average of SNP ratios”

No. It is a precision-weighted combination, not an equal-weight average.

## “Random-effects IVW fixes invalid instruments”

No. It can widen uncertainty when variants disagree, but it does not
remove pleiotropic bias.

## “An odds ratio of 1.49 means 49% more people develop disease”

No. It means 49% higher odds on the stated exposure scale. The change in
absolute probability depends on baseline risk.

## “A narrow confidence interval proves the estimate is unbiased”

No. Precision and validity are different. A precisely estimated biased
effect is still wrong.

## “The estimate represents a drug trial exactly”

No. Genetic effects may reflect small lifelong exposure differences. A
treatment may act at a different age, duration, magnitude or biological
target.

# Knowledge check

1.  What two associations form the Wald ratio?
2.  Why is the SNP–outcome beta divided by the SNP–exposure beta?
3.  Calculate the Wald ratio when `beta_GY = 0.06` and `beta_GX = 0.15`.
4.  What happens to the ratio if both betas change sign?
5.  Why must the outcome scale be identified before interpretation?
6.  What transformation converts a log-odds MR estimate to an odds
    ratio?
7.  Does an odds ratio of 1.40 mean 40% higher absolute risk?
8.  What does inverse-variance weighting do?
9.  Why is IVW regression usually forced through the origin?
10. Name the three core instrumental-variable assumptions.
11. What is the difference between fixed-effect and multiplicative
    random-effects IVW?
12. Does random-effects IVW correct horizontal pleiotropy?
13. Why should SNP-specific estimates be plotted?
14. Why can a small P value not prove causality?
15. List five items that must accompany an MR effect estimate.

<details>

<summary>

<strong>Show suggested answers</strong>
</summary>

1.  The SNP–outcome association and the SNP–exposure association.
2.  Division rescales the outcome association to a one-unit difference
    in the exposure.
3.  `0.06 / 0.15 = 0.40`.
4.  Nothing; the negative signs cancel and the ratio is unchanged.
5.  The number could represent natural units, standard deviations, log
    odds or another scale, each requiring different language.
6.  Exponentiation.
7.  No. It means 40% higher odds on the stated exposure scale, not 40%
    higher absolute risk.
8.  It gives more influence to estimates with smaller variance and less
    influence to imprecise estimates.
9.  Under valid instruments, a SNP with no exposure association should
    have no outcome association through that exposure.
10. Relevance, independence and exclusion restriction.
11. Fixed-effect IVW attributes variation to sampling error under one
    common effect; multiplicative random-effects IVW can inflate
    uncertainty when residual variation is greater than expected.
12. No. It changes the uncertainty model but does not remove pleiotropic
    bias.
13. To inspect direction, precision, influential variants and
    disagreement among SNPs.
14. The P value depends on the statistical model and cannot verify the
    causal assumptions.
15. Examples include method, effect size, units, confidence interval, P
    value, number of SNPs, instrument strength and sensitivity-analysis
    results.

</details>

# Key points to remember

- With one SNP, divide the SNP–outcome beta by the SNP–exposure beta.
- The ratio expresses outcome difference per one-unit genetically
  predicted exposure difference.
- Report uncertainty and state how it was calculated.
- For a binary outcome, exponentiate a log-odds estimate to obtain an
  odds ratio.
- State the exposure unit and outcome scale every time.
- With several independent SNPs, IVW gives more influence to more
  informative estimates.
- Fixed-effect and multiplicative random-effects IVW make different
  assumptions about residual variability.
- IVW does not automatically protect against invalid instruments or
  pleiotropy.
- Precision is not the same as validity.
- Every numerical result must be interpreted alongside the study design
  and sensitivity analyses.

# References

1.  Burgess, S., Butterworth, A., & Thompson, S. G. (2013). Mendelian
    randomization analysis with multiple genetic variants using
    summarized data. *Genetic Epidemiology, 37*(7), 658–665.
    <https://doi.org/10.1002/gepi.21758>

2.  Burgess, S., Dudbridge, F., & Thompson, S. G. (2016). Combining
    information on multiple instrumental variables in Mendelian
    randomization: comparison of allele score and summarized data
    methods. *Statistics in Medicine, 35*(11), 1880–1906.
    <https://doi.org/10.1002/sim.6835>

3.  Burgess, S., Bowden, J., Fall, T., Ingelsson, E., & Thompson, S. G.
    (2017). Sensitivity analyses for robust causal inference from
    Mendelian randomization analyses with multiple genetic variants.
    *Epidemiology, 28*(1), 30–42.
    <https://doi.org/10.1097/EDE.0000000000000559>

4.  Bowden, J., Del Greco M, F., Minelli, C., Davey Smith, G.,
    Sheehan, N. A., & Thompson, J. R. (2017). A framework for the
    investigation of pleiotropy in two-sample summary data Mendelian
    randomization. *Statistics in Medicine, 36*(11), 1783–1802.
    <https://doi.org/10.1002/sim.7221>

5.  Hartwig, F. P., Davies, N. M., Hemani, G., & Davey Smith, G. (2017).
    Two-sample Mendelian randomization: avoiding the downsides of a
    powerful, widely applicable but potentially fallible technique.
    *International Journal of Epidemiology, 45*(6), 1717–1726.
    <https://doi.org/10.1093/ije/dyx028>

6.  Hemani, G., Zheng, J., Elsworth, B., et al. (2018). The MR-Base
    platform supports systematic causal inference across the human
    phenome. *eLife, 7*, e34408. <https://doi.org/10.7554/eLife.34408>

7.  Sanderson, E., Glymour, M. M., Holmes, M. V., et al. (2022).
    Mendelian randomization. *Nature Reviews Methods Primers, 2*, 6.
    <https://doi.org/10.1038/s43586-021-00092-5>

8.  Burgess, S., Davey Smith, G., Davies, N. M., et al. (2023).
    Guidelines for performing Mendelian randomization investigations:
    update for summer 2023. *Wellcome Open Research, 4*, 186.
    <https://doi.org/10.12688/wellcomeopenres.15555.3>

9.  Skrivankova, V. W., Richmond, R. C., Woolf, B. A. R., et al. (2021).
    Strengthening the Reporting of Observational Studies in Epidemiology
    Using Mendelian Randomization: The STROBE-MR Statement. *JAMA,
    326*(16), 1614–1621. <https://doi.org/10.1001/jama.2021.18236>

10. TwoSampleMR documentation. Perform MR; Wald ratio; inverse-variance
    weighted regression. MRC Integrative Epidemiology Unit.
    <https://mrcieu.github.io/TwoSampleMR/articles/perform_mr.html>

------------------------------------------------------------------------

**Previous chapter:** Data harmonization for MR  
**Next chapter:** Sensitivity methods: weighted median, weighted mode
and MR-Egger
