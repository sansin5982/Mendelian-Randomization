Chapter 10: Sensitivity Methods
================

# Why sensitivity methods are needed

Chapter 9 introduced the Wald ratio and inverse-variance weighted (IVW)
estimation. IVW is efficient when all genetic variants are valid
instruments, or when any direct effects follow conditions that do not
bias the combined estimate.

In real data, some variants may affect the outcome through pathways
other than the exposure. This is **horizontal pleiotropy**, a violation
of the exclusion-restriction assumption.

Sensitivity methods ask:

> Does the main conclusion remain reasonably similar when we use methods
> that tolerate different patterns of invalid instruments?

The main methods in this chapter are:

- Weighted median.
- Weighted mode.
- MR-Egger regression.

They are not three votes on whether causality is true. Each method
depends on a different assumption and can fail in a different way.

# First, understand horizontal pleiotropy

A valid instrument affects the outcome only through the exposure being
studied.

``` text
Valid pathway:

Genetic variant -> Exposure -> Outcome
```

A horizontally pleiotropic variant also reaches the outcome through
another pathway.

``` text
Invalid pathway:

Genetic variant -> Exposure -> Outcome
        |
        +--------> Other pathway -> Outcome
```

The extra pathway adds a direct effect to the SNP–outcome association.
Its Wald ratio may therefore mix the exposure effect with another
biological effect.

## Vertical pleiotropy is different

**Vertical pleiotropy** follows the exposure’s causal pathway.

For example:

``` text
Variant -> LDL cholesterol -> Atherosclerosis -> Heart disease
```

If LDL is the exposure and heart disease is the outcome, atherosclerosis
is an intermediate step. This does not automatically violate the
exclusion restriction.

**Horizontal pleiotropy** bypasses the exposure:

``` text
Variant -> LDL cholesterol -> Heart disease
        |
        +-> Smoking behaviour -> Heart disease
```

The scientific question and causal diagram determine whether a pathway
is vertical or horizontal.

## Balanced and directional pleiotropy

- **Balanced pleiotropy:** direct effects are distributed around zero,
  with positive and negative effects tending to cancel.
- **Directional pleiotropy:** direct effects tend to point more in one
  direction, so cancellation does not occur.

Balanced pleiotropy can increase heterogeneity without strongly shifting
the average IVW estimate under appropriate conditions. Directional
pleiotropy can bias the estimate systematically.

<div class="figure" style="text-align: center">

<img src="Sensitivity-Methods_files/figure-gfm/pleiotropy-patterns-figure-1.png" alt="Figure 1. Three simplified pleiotropy patterns. Valid variants cluster around the true causal effect. Balanced pleiotropic effects scatter on both sides; directional pleiotropic effects tend to shift estimates in one direction."  />
<p class="caption">

Figure 1. Three simplified pleiotropy patterns. Valid variants cluster
around the true causal effect. Balanced pleiotropic effects scatter on
both sides; directional pleiotropic effects tend to shift estimates in
one direction.
</p>

</div>

# One teaching dataset

We will use the same fictional dataset throughout the chapter. Ten SNPs
estimate an effect near 0.35. Two variants have extra positive outcome
associations and behave like invalid instruments.

This deliberately clear example illustrates the methods. Real data
rarely reveal valid and invalid variants so neatly.

``` r
mr_dat <- data.frame(
  SNP = paste0("rs", 301:312),
  beta_exposure = c(
    0.08, 0.10, 0.12, 0.15, 0.09, 0.11,
    0.13, 0.07, 0.14, 0.16, 0.10, 0.12
  ),
  se_exposure = c(
    0.015, 0.016, 0.017, 0.018, 0.015, 0.016,
    0.017, 0.014, 0.018, 0.019, 0.015, 0.017
  ),
  ratio = c(
    0.31, 0.36, 0.34, 0.38, 0.33, 0.35,
    0.37, 0.32, 0.36, 0.34, 1.10, 1.30
  ),
  se_outcome = c(
    0.015, 0.016, 0.017, 0.018, 0.015, 0.016,
    0.017, 0.014, 0.018, 0.019, 0.015, 0.017
  )
)

mr_dat$beta_outcome <- mr_dat$beta_exposure * mr_dat$ratio
mr_dat$ratio_se <- mr_dat$se_outcome / abs(mr_dat$beta_exposure)
mr_dat$teaching_status <- c(rep("Main cluster", 10), rep("Pleiotropic", 2))

mr_dat[, c(
  "SNP", "beta_exposure", "beta_outcome",
  "se_outcome", "ratio", "teaching_status"
)]
```

    ##      SNP beta_exposure beta_outcome se_outcome ratio teaching_status
    ## 1  rs301          0.08       0.0248      0.015  0.31    Main cluster
    ## 2  rs302          0.10       0.0360      0.016  0.36    Main cluster
    ## 3  rs303          0.12       0.0408      0.017  0.34    Main cluster
    ## 4  rs304          0.15       0.0570      0.018  0.38    Main cluster
    ## 5  rs305          0.09       0.0297      0.015  0.33    Main cluster
    ## 6  rs306          0.11       0.0385      0.016  0.35    Main cluster
    ## 7  rs307          0.13       0.0481      0.017  0.37    Main cluster
    ## 8  rs308          0.07       0.0224      0.014  0.32    Main cluster
    ## 9  rs309          0.14       0.0504      0.018  0.36    Main cluster
    ## 10 rs310          0.16       0.0544      0.019  0.34    Main cluster
    ## 11 rs311          0.10       0.1100      0.015  1.10     Pleiotropic
    ## 12 rs312          0.12       0.1560      0.017  1.30     Pleiotropic

The `teaching_status` column is known only because we constructed the
example. A real MR dataset does not provide a label saying which
instruments are valid.

# Baseline: what IVW estimates

We first calculate fixed-effect IVW using first-order weights.

``` r
mr_dat$outcome_weight <- 1 / mr_dat$se_outcome^2

ivw_estimate <- with(
  mr_dat,
  sum(outcome_weight * beta_exposure * beta_outcome) /
    sum(outcome_weight * beta_exposure^2)
)

ivw_estimate
```

    ## [1] 0.4900244

The IVW estimate is approximately `0.49`, above the main cluster near
`0.35`. Two pleiotropic variants have pulled the estimate upward.

This does not mean IVW is a bad method. It means IVW is sensitive to a
pattern that violates its identifying conditions.

# Weighted median

## Begin with the ordinary median

The ordinary median is the middle value after estimates are sorted.

For five values:

``` text
0.30, 0.33, 0.35, 0.90, 1.20
```

the median is `0.35`. The two large estimates do not pull the median
upward as strongly as they pull the mean.

The **simple median MR estimator** takes the median of all SNP-specific
Wald ratios and gives each SNP equal importance.

## What the weighted median changes

The weighted median also sorts the SNP-specific ratios, but it gives
more weight to more precise estimates.

The estimate is the point where cumulative weight reaches 50%.

Its key identifying condition is often called the **majority-valid
assumption**:

> The weighted median can provide a consistent estimate when more than
> 50% of the total weight comes from valid instruments, under the
> method’s other assumptions.

This refers to **weight**, not necessarily the number of SNPs. Two
highly precise invalid SNPs could contribute more than half of the
weight even when most SNPs by count are valid.

## Calculate it in base R

The following teaching function uses first-order ratio weights.

``` r
weighted_median <- function(values, weights) {
  keep <- is.finite(values) & is.finite(weights) & weights > 0
  values <- values[keep]
  weights <- weights[keep]

  order_id <- order(values)
  values <- values[order_id]
  weights <- weights[order_id] / sum(weights)

  probability_position <- cumsum(weights) - 0.5 * weights

  approx(
    x = probability_position,
    y = values,
    xout = 0.5,
    rule = 2
  )$y
}
```

``` r
mr_dat$ratio_weight <- with(
  mr_dat,
  beta_exposure^2 / se_outcome^2
)

simple_median_estimate <- median(mr_dat$ratio)

weighted_median_estimate <- weighted_median(
  values = mr_dat$ratio,
  weights = mr_dat$ratio_weight
)

c(
  simple_median = simple_median_estimate,
  weighted_median = weighted_median_estimate
)
```

    ##   simple_median weighted_median 
    ##           0.355           0.360

Both estimates remain near the main cluster because the two extreme
variants do not control most of the information.

<div class="figure" style="text-align: center">

<img src="Sensitivity-Methods_files/figure-gfm/weighted-median-figure-1.png" alt="Figure 2. Weighted median for the fictional data. SNP estimates are sorted from smallest to largest. The weighted median is located where cumulative precision weight reaches 50%."  />
<p class="caption">

Figure 2. Weighted median for the fictional data. SNP estimates are
sorted from smallest to largest. The weighted median is located where
cumulative precision weight reaches 50%.
</p>

</div>

## Strengths and limitations

Strengths:

- More robust than IVW when a minority of total weight comes from
  invalid instruments.
- Usually more precise than MR-Egger.
- Easy to explain using the middle of a weighted distribution.

Limitations:

- It can be biased when invalid instruments contribute half or more of
  the weight.
- It does not identify which biological pathways are pleiotropic.
- Its result can depend on the weighting method and finite-sample
  behaviour.
- Correlated SNPs require methods that account for their correlation.

# Weighted mode

## The central idea

Imagine placing every SNP-specific ratio on a number line. Several
estimates form a dense cluster near one value, while other estimates are
scattered elsewhere.

The **mode** is the location of the largest cluster. The weighted mode
lets more precise SNPs contribute more to the shape of that cluster.

Its central identifying condition is the **zero-modal-pleiotropy
assumption**, abbreviated ZEMPA:

> The largest weighted cluster of SNP-specific estimates comes from
> valid instruments estimating the true causal effect.

The method does not require more than half of all weight to be valid. It
requires the valid instruments to form the largest coherent cluster.

## A simplified teaching calculation

Real weighted-mode software estimates a smooth density and uses
bootstrap procedures for uncertainty. The following base-R calculation
shows the idea; it is not intended to replace a validated MR package.

``` r
weighted_mode_teaching <- function(values, weights, bandwidth = 0.08) {
  grid <- seq(min(values) - 0.2, max(values) + 0.2, length.out = 2000)
  weights <- weights / sum(weights)

  density_at_grid <- vapply(grid, function(location) {
    sum(weights * dnorm((location - values) / bandwidth))
  }, numeric(1))

  list(
    estimate = grid[which.max(density_at_grid)],
    grid = grid,
    density = density_at_grid
  )
}

mode_result <- weighted_mode_teaching(
  values = mr_dat$ratio,
  weights = mr_dat$ratio_weight,
  bandwidth = 0.08
)

weighted_mode_estimate <- mode_result$estimate
weighted_mode_estimate
```

    ## [1] 0.3512856

The estimated mode is near `0.35`, the largest cluster in the fictional
data.

<div class="figure" style="text-align: center">

<img src="Sensitivity-Methods_files/figure-gfm/weighted-mode-figure-1.png" alt="Figure 3. Simplified weighted density of SNP-specific ratios. The peak near 0.35 represents the largest weighted cluster. The two pleiotropic estimates appear away from that cluster."  />
<p class="caption">

Figure 3. Simplified weighted density of SNP-specific ratios. The peak
near 0.35 represents the largest weighted cluster. The two pleiotropic
estimates appear away from that cluster.
</p>

</div>

## The bandwidth matters

Bandwidth controls how much neighbouring estimates are smoothed
together.

- Too small: random bumps may look like separate clusters.
- Too large: distinct clusters may be merged.

Mode estimates and confidence intervals can therefore be unstable with
few SNPs or weakly separated clusters. Report the implementation and
tuning settings used by the software.

## Strengths and limitations

Strengths:

- Can remain useful even when valid variants contribute less than 50% of
  total weight, if they form the largest cluster.
- Gives a different robustness perspective from IVW and weighted median.

Limitations:

- Sensitive to bandwidth and cluster structure.
- Often has lower precision than IVW.
- Can fail when invalid variants form the largest cluster.
- Requires enough instruments to reveal a meaningful distribution.

# MR-Egger regression

## How it differs from IVW

IVW regression is usually forced through zero:

``` text
beta_GY = causal slope * beta_GX
```

MR-Egger adds an intercept:

``` text
beta_GY = intercept + MR-Egger slope * beta_GX
```

The two parts have different interpretations:

- **Slope:** an MR estimate adjusted for average directional pleiotropy,
  if the MR-Egger assumptions hold.
- **Intercept:** an estimate of the average directional pleiotropic
  effect on the SNP–outcome scale.

The extra intercept makes MR-Egger more flexible but usually less
precise.

## Orient the variants consistently

MR-Egger depends on the direction assigned to genetic associations.
Implementations generally orient variants so `beta_GX` is positive and
change the corresponding `beta_GY` sign when necessary.

Never change only the exposure beta. Both associations must continue to
refer to the same effect allele.

## Run a teaching regression in base R

All exposure betas in the fictional data are already positive.

``` r
egger_fit <- lm(
  beta_outcome ~ beta_exposure,
  data = mr_dat,
  weights = 1 / se_outcome^2
)

egger_table <- summary(egger_fit)$coefficients

egger_intercept <- unname(egger_table["(Intercept)", "Estimate"])
egger_intercept_se <- unname(egger_table["(Intercept)", "Std. Error"])
egger_intercept_p <- unname(egger_table["(Intercept)", "Pr(>|t|)"])

egger_estimate <- unname(egger_table["beta_exposure", "Estimate"])
egger_se <- unname(egger_table["beta_exposure", "Std. Error"])
egger_p <- unname(egger_table["beta_exposure", "Pr(>|t|)"])

data.frame(
  quantity = c("MR-Egger intercept", "MR-Egger slope"),
  estimate = c(egger_intercept, egger_estimate),
  standard_error = c(egger_intercept_se, egger_se),
  p_value = c(egger_intercept_p, egger_p)
)
```

    ##             quantity    estimate standard_error   p_value
    ## 1 MR-Egger intercept 0.007195453     0.04866605 0.8853970
    ## 2     MR-Egger slope 0.427958609     0.43167583 0.3448776

In this example, the MR-Egger slope is closer to the main cluster than
IVW but has a much larger standard error. The intercept test is not
statistically significant even though we deliberately created two
pleiotropic variants. This demonstrates an important limitation: the
intercept test can have low power.

<div class="figure" style="text-align: center">

<img src="Sensitivity-Methods_files/figure-gfm/mr-egger-figure-1.png" alt="Figure 4. IVW and MR-Egger regression for the fictional data. IVW is forced through zero. MR-Egger estimates both an intercept and a slope. The pleiotropic variants pull the fitted lines, while the MR-Egger result is imprecise."  />
<p class="caption">

Figure 4. IVW and MR-Egger regression for the fictional data. IVW is
forced through zero. MR-Egger estimates both an intercept and a slope.
The pleiotropic variants pull the fitted lines, while the MR-Egger
result is imprecise.
</p>

</div>

# The InSIDE assumption

MR-Egger does not simply allow unlimited pleiotropy. Its causal slope
relies on the **Instrument Strength Independent of Direct Effect**
assumption, abbreviated **InSIDE**.

In plain language:

> Across variants, the strength of a variant’s association with the
> exposure must be independent of the size of its direct pleiotropic
> effect on the outcome.

If variants that affect the exposure more strongly also tend to have
larger direct outcome effects, InSIDE is violated and the MR-Egger slope
may be biased.

InSIDE concerns a relationship across instruments. It cannot generally
be verified from the MR summary table alone. Biological knowledge and
study design remain essential.

# The NOME assumption and I-squared GX

Standard MR-Egger also relies on sufficiently precise SNP–exposure
associations. This is called the **NO Measurement Error**, or **NOME**,
assumption in this context.

When exposure associations are measured imprecisely, regression dilution
can pull the MR-Egger slope toward zero or otherwise distort it.

The `I-squared GX` statistic is commonly used to assess the relative
importance of measurement error for MR-Egger:

- Values near 1 suggest less dilution from SNP–exposure measurement
  error.
- Values below about 0.90 are often treated as a warning that standard
  MR-Egger may be unreliable.
- The threshold is guidance, not a universal biological law.

When NOME is doubtful, methods such as simulation extrapolation or other
measurement-error-aware approaches may be considered. This requires
appropriate software and should be pre-specified or clearly described as
an additional analysis.

Instrument F statistics and `I-squared GX` answer related but different
questions. Do not substitute one for the other without understanding the
method.

# How to interpret the MR-Egger intercept

## If the intercept P value is small

A small P value provides evidence that the average pleiotropic effect
differs from zero under the MR-Egger model. Investigate:

- Influential or outlying variants.
- Biological pathways.
- Instrument definition.
- Heterogeneity.
- Whether the InSIDE and NOME assumptions are plausible.

## If the intercept P value is not small

Do **not** conclude that pleiotropy is absent.

A non-significant intercept can occur because:

- Pleiotropic effects are balanced around zero.
- Positive and negative effects cancel on average.
- The analysis has low power.
- There are too few instruments.
- Standard errors are large.
- InSIDE or NOME is violated.
- A few influential variants affect the slope without producing a clear
  average intercept.

The intercept test concerns **average directional pleiotropy**, not
every possible exclusion-restriction violation.

# Compare the methods directly

``` r
comparison <- data.frame(
  method = c(
    "IVW",
    "Simple median",
    "Weighted median",
    "Weighted mode",
    "MR-Egger"
  ),
  estimate = c(
    ivw_estimate,
    simple_median_estimate,
    weighted_median_estimate,
    weighted_mode_estimate,
    egger_estimate
  )
)

comparison$estimate <- round(comparison$estimate, 3)
comparison
```

    ##            method estimate
    ## 1             IVW    0.490
    ## 2   Simple median    0.355
    ## 3 Weighted median    0.360
    ## 4   Weighted mode    0.351
    ## 5        MR-Egger    0.428

The fictional estimates show the intended lesson:

- IVW is pulled upward by two pleiotropic variants.
- Median estimates remain near the centre of the majority of
  information.
- The weighted mode finds the largest cluster.
- MR-Egger adjusts the regression intercept but is imprecise.

<div class="figure" style="text-align: center">

<img src="Sensitivity-Methods_files/figure-gfm/method-comparison-figure-1.png" alt="Figure 5. Point-estimate comparison for the fictional data. Different methods respond differently to the same pleiotropic variants because they rely on different identifying assumptions. Point estimates alone do not show uncertainty or prove which method is correct."  />
<p class="caption">

Figure 5. Point-estimate comparison for the fictional data. Different
methods respond differently to the same pleiotropic variants because
they rely on different identifying assumptions. Point estimates alone do
not show uncertainty or prove which method is correct.
</p>

</div>

The figure shows point estimates only. A proper results table must also
include standard errors, confidence intervals, P values and the number
of SNPs.

# Assumptions compared

| Method | Main robustness condition | What can make it fail? | Typical role |
|:---|:---|:---|:---|
| IVW | Instruments are valid, or pleiotropic effects satisfy conditions that do not bias the IVW slope | Directional pleiotropy, invalid influential SNPs, weak instruments | Common primary estimator |
| Simple median | More than half of variants by count are valid | Half or more variants are invalid in a biasing pattern | Supporting sensitivity analysis |
| Weighted median | More than half of total weight is from valid instruments | Invalid variants control at least half the weight | Major robust sensitivity analysis |
| Weighted mode | The largest weighted cluster represents valid instruments | Invalid variants form the largest cluster; unstable bandwidth | Cluster-based sensitivity analysis |
| MR-Egger slope | InSIDE plus sufficient instrument-strength precision and other model assumptions | InSIDE violation, NOME violation, few SNPs, low power | Directional-pleiotropy-adjusted sensitivity analysis |
| MR-Egger intercept | Detectable average directional pleiotropy under the model | Low power, balanced effects, assumption violations | Diagnostic evidence, not a proof of validity |

No method is universally best. Robustness comes from understanding why
estimates agree or disagree.

# Using TwoSampleMR

After harmonization, run a pre-specified group of estimators.

``` r
library(TwoSampleMR)

sensitivity_results <- mr(
  harmonized_dat,
  method_list = c(
    "mr_ivw",
    "mr_weighted_median",
    "mr_weighted_mode",
    "mr_egger_regression"
  )
)

sensitivity_results
```

The package can also test the MR-Egger intercept:

``` r
egger_intercept_result <- mr_pleiotropy_test(harmonized_dat)
egger_intercept_result
```

Create a scatter plot showing the fitted slopes:

``` r
plots <- mr_scatter_plot(sensitivity_results, harmonized_dat)
plots[[1]]
```

Package defaults and method names can change. Record:

- R version.
- `TwoSampleMR` version.
- Exact method names.
- Parameters and bootstrap settings.
- Number of instruments analysed.
- Whether estimates were exponentiated for presentation.

# Do not use methods as a voting system

Suppose four methods give positive estimates and one gives a negative
estimate. It is not scientifically correct to declare a result causal
because “four out of five methods agree.”

The methods are calculated from the same data and are not independent
votes. Some share biases and assumptions.

Instead ask:

1.  Are the effect directions similar?
2.  Are the magnitudes reasonably compatible?
3.  How wide are the confidence intervals?
4.  Which assumptions could explain disagreement?
5.  Are results driven by one or two variants?
6.  Is there heterogeneity or directional pleiotropy?
7.  Are instrument strength and `I-squared GX` adequate?
8.  Does biological evidence support or challenge instrument validity?

# Common result patterns

| Pattern | Reasonable interpretation | Next checks |
|:---|:---|:---|
| IVW, median and mode are similar; MR-Egger is imprecise but directionally compatible | Results are reasonably robust to several different assumptions | Heterogeneity, outliers, leave-one-out, directionality and colocalization |
| IVW differs greatly from median and mode | A small number of influential or invalid variants may affect IVW | SNP-specific forest plot, Q statistic, radial/outlier analyses, biological lookup |
| MR-Egger slope differs but has a very wide CI | Low precision may explain the apparent difference | Number of SNPs, NOME, `I-squared GX`, influential variants |
| MR-Egger intercept is non-significant | No strong evidence of average directional pleiotropy was detected | Do not claim absence; examine other diagnostics |
| MR-Egger intercept is significant | Evidence of average directional pleiotropy under the model | Instrument review, heterogeneity, robust methods and pathway assessment |
| All methods are imprecise | Data provide limited information | Stronger instruments, larger GWAS, better phenotype definition |
| All methods agree closely | Consistency is reassuring but shared bias remains possible | Population structure, sample overlap, selection bias and instrument biology |

# How sensitivity-analysis mistakes affect conclusions

| Mistake | Consequence |
|:---|:---|
| Reporting only the method with the smallest P value | Selective reporting exaggerates evidence |
| Calling a non-significant Egger intercept “no pleiotropy” | Overstates a low-powered diagnostic test |
| Counting SNPs instead of weights for weighted median validity | Misstates the majority-valid condition |
| Assuming the largest mode is automatically valid | Ignores the ZEMPA requirement |
| Ignoring `I-squared GX` for MR-Egger | Risks regression-dilution bias |
| Treating MR-Egger as the final truth | Ignores InSIDE, NOME and low precision |
| Exponentiating some methods but not others | Makes estimates incomparable |
| Using correlated SNPs as independent instruments | Distorts weights and precision |
| Removing variants only because results become non-significant | Introduces outcome-driven selection bias |

# Sensitivity-analysis protocol

## Before analysis

- Define IVW or another justified method as the primary estimator.
- Pre-specify weighted median, weighted mode and MR-Egger where
  appropriate.
- State the assumptions each method is intended to probe.
- Confirm variants are harmonized and independent, or model their
  correlation.
- Calculate instrument-strength measures.
- Decide how binary-outcome estimates will be exponentiated and
  labelled.

## During analysis

- Keep the same harmonized SNP set across methods unless a method
  requires otherwise.
- Record the number of SNPs used by every estimator.
- Report estimate, SE, 95% CI and P value for each method.
- Calculate the MR-Egger intercept and its uncertainty.
- Assess `I-squared GX` before relying on the MR-Egger slope.
- Plot SNP associations and method lines.
- Preserve full-precision output before rounding.

## When methods disagree

- Do not select the estimate that best matches expectations.
- Check allele orientation and effect scales again.
- Inspect SNP-specific ratios and confidence intervals.
- Identify influential and outlying variants using pre-specified
  diagnostics.
- Review instrument biology and phenotype associations.
- Examine whether weak instruments or few SNPs explain instability.
- Report disagreement as part of the result.

## When methods agree

- Describe the agreement as supportive robustness evidence.
- Do not claim that agreement proves every instrument is valid.
- Continue with heterogeneity, outlier, leave-one-out and directionality
  checks.
- Consider whether all methods could share population, selection or
  measurement bias.

# A reporting template

Use wording like this:

> The IVW estimate was 0.49. Weighted median and weighted mode estimates
> were smaller and similar to one another, at approximately 0.36 and
> 0.35. The MR-Egger estimate was directionally compatible but
> imprecise. This pattern suggests that a small number of variants may
> influence IVW; therefore, SNP-level heterogeneity, outlier and
> biological analyses are required before a causal interpretation.

For an intercept result:

> The MR-Egger intercept did not provide strong evidence of average
> directional pleiotropy. However, the test had limited precision and a
> non-significant intercept does not exclude balanced pleiotropy,
> individual invalid instruments or low power.

Replace this teaching language with the actual estimates, confidence
intervals, P values, number of SNPs and instrument-strength diagnostics.

# Common misunderstandings

## “Weighted median works if half the SNPs are valid”

Not exactly. The key condition concerns more than half of the
**weight**, not merely half of the variant count.

## “Weighted mode chooses the most common exact number”

No. Continuous estimates rarely have identical values. The method
estimates the densest cluster using smoothing.

## “MR-Egger allows every assumption to be broken”

No. It relies on InSIDE, NOME-related conditions and other modelling
assumptions.

## “A zero Egger intercept proves all instruments are valid”

No. The intercept concerns average directional pleiotropy and may have
low power.

## “The method with the narrowest CI is the most correct”

No. A narrow interval means greater statistical precision under that
model, not greater causal validity.

## “If all methods agree, causality is proven”

No. Agreement is reassuring, but methods can share bias from population
structure, sample overlap, selection or incorrect instruments.

## “Sensitivity methods replace biological investigation”

No. Statistical robustness and biological instrument validity complement
each other.

# Knowledge check

1.  Why can horizontal pleiotropy bias an MR estimate?
2.  How does vertical pleiotropy differ from horizontal pleiotropy?
3.  What is balanced pleiotropy?
4.  What is directional pleiotropy?
5.  What does the weighted median estimate?
6.  Does its key condition refer to SNP count or total weight?
7.  What is the zero-modal-pleiotropy assumption?
8.  Can weighted mode work when valid instruments contribute less than
    half the weight?
9.  What do the MR-Egger slope and intercept represent?
10. What does InSIDE mean in plain language?
11. What is the NOME assumption concerned with?
12. What warning is suggested by a low `I-squared GX` value?
13. Does a non-significant Egger intercept prove absence of pleiotropy?
14. Why should sensitivity methods not be treated as votes?
15. What should you do when IVW and weighted median estimates differ
    greatly?

<details>

<summary>

<strong>Show suggested answers</strong>
</summary>

1.  The variant may influence the outcome through a pathway that
    bypasses the exposure, mixing a direct effect into the SNP–outcome
    association.
2.  Vertical pleiotropy follows the exposure’s causal pathway;
    horizontal pleiotropy reaches the outcome through another pathway.
3.  Direct pleiotropic effects are distributed around zero and tend to
    cancel on average.
4.  Direct effects tend to point more in one direction and can shift the
    combined estimate.
5.  The point at which the cumulative precision weight of ordered
    SNP-specific estimates reaches 50%.
6.  Total weight.
7.  The largest weighted cluster of SNP-specific estimates must
    represent valid instruments estimating the true effect.
8.  Yes, if the valid instruments form the largest weighted cluster and
    the other assumptions hold.
9.  The slope is a pleiotropy-adjusted causal estimate under MR-Egger
    assumptions; the intercept estimates average directional pleiotropy.
10. Instrument strength must be independent of the size of the direct
    pleiotropic effect across variants.
11. Whether SNP–exposure associations are measured precisely enough to
    avoid important regression dilution.
12. Standard MR-Egger may be affected by measurement error and should be
    interpreted cautiously or adjusted appropriately.
13. No. It may reflect balanced pleiotropy, low power or other
    violations.
14. They use the same data, are statistically dependent and rely on
    overlapping but different assumptions.
15. Recheck harmonization and scales, inspect SNP-level estimates,
    investigate heterogeneity and influential variants, and report the
    disagreement.

</details>

# Key points to remember

- Sensitivity methods test robustness under different assumptions; they
  do not prove causality.
- Weighted median requires more than half of total weight to come from
  valid instruments.
- Weighted mode requires the largest weighted cluster to represent valid
  instruments.
- MR-Egger estimates a slope and a non-zero intercept.
- The MR-Egger slope relies on InSIDE and adequate precision in
  SNP–exposure associations.
- A non-significant MR-Egger intercept does not prove absence of
  pleiotropy.
- MR-Egger can be very imprecise, especially with few or similarly
  strong instruments.
- Method agreement is reassuring but shared bias remains possible.
- Method disagreement is a scientific result that must be investigated
  and reported.
- Never choose the preferred estimator after seeing which result is
  significant.

# References

1.  Bowden, J., Davey Smith, G., & Burgess, S. (2015). Mendelian
    randomization with invalid instruments: effect estimation and bias
    detection through Egger regression. *International Journal of
    Epidemiology, 44*(2), 512–525. <https://doi.org/10.1093/ije/dyv080>

2.  Bowden, J., Davey Smith, G., Haycock, P. C., & Burgess, S. (2016).
    Consistent estimation in Mendelian randomization with some invalid
    instruments using a weighted median estimator. *Genetic
    Epidemiology, 40*(4), 304–314. <https://doi.org/10.1002/gepi.21965>

3.  Hartwig, F. P., Davey Smith, G., & Bowden, J. (2017). Robust
    inference in summary data Mendelian randomization via the zero modal
    pleiotropy assumption. *International Journal of Epidemiology,
    46*(6), 1985–1998. <https://doi.org/10.1093/ije/dyx102>

4.  Bowden, J., Del Greco M, F., Minelli, C., Davey Smith, G.,
    Sheehan, N. A., & Thompson, J. R. (2016). Assessing the suitability
    of summary data for two-sample Mendelian randomization analyses
    using MR-Egger regression: the role of the I-squared statistic.
    *International Journal of Epidemiology, 45*(6), 1961–1974.
    <https://doi.org/10.1093/ije/dyw220>

5.  Bowden, J., Del Greco M, F., Minelli, C., Davey Smith, G.,
    Sheehan, N. A., & Thompson, J. R. (2017). A framework for the
    investigation of pleiotropy in two-sample summary data Mendelian
    randomization. *Statistics in Medicine, 36*(11), 1783–1802.
    <https://doi.org/10.1002/sim.7221>

6.  Burgess, S., Bowden, J., Fall, T., Ingelsson, E., & Thompson, S. G.
    (2017). Sensitivity analyses for robust causal inference from
    Mendelian randomization analyses with multiple genetic variants.
    *Epidemiology, 28*(1), 30–42.
    <https://doi.org/10.1097/EDE.0000000000000559>

7.  Hemani, G., Bowden, J., & Davey Smith, G. (2018). Evaluating the
    potential role of pleiotropy in Mendelian randomization studies.
    *Human Molecular Genetics, 27*(R2), R195–R208.
    <https://doi.org/10.1093/hmg/ddy163>

8.  Slob, E. A. W., & Burgess, S. (2020). A comparison of robust
    Mendelian randomization methods using summary data. *Genetic
    Epidemiology, 44*(4), 313–329. <https://doi.org/10.1002/gepi.22295>

9.  Sanderson, E., Glymour, M. M., Holmes, M. V., et al. (2022).
    Mendelian randomization. *Nature Reviews Methods Primers, 2*, 6.
    <https://doi.org/10.1038/s43586-021-00092-5>

10. Burgess, S., Davey Smith, G., Davies, N. M., et al. (2023).
    Guidelines for performing Mendelian randomization investigations:
    update for summer 2023. *Wellcome Open Research, 4*, 186.
    <https://doi.org/10.12688/wellcomeopenres.15555.3>

11. TwoSampleMR documentation. Perform MR and sensitivity analyses. MRC
    Integrative Epidemiology Unit.
    <https://mrcieu.github.io/TwoSampleMR/articles/perform_mr.html>

------------------------------------------------------------------------

**Previous chapter:** Estimating causal effects  
**Next chapter:** Diagnosing unreliable results: heterogeneity, outliers
and influential variants
