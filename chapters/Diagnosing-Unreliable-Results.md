Chapter 11: Diagnosing Unreliable Results
================

# Why diagnosis comes after estimation

An MR analysis can produce a precise effect estimate and a very small P
value even when one genetic variant is driving the result or when the
instruments disagree strongly.

Therefore, the analysis is not complete after calculating IVW, weighted
median, weighted mode and MR-Egger estimates.

We must also ask:

- Do the SNP-specific estimates agree more than expected by chance?
- Is one variant contributing most of the disagreement?
- Does removing one SNP change the conclusion?
- Are unusual variants biologically explainable?
- Does the result remain credible under alternative analyses?

This chapter introduces a diagnostic toolkit:

- Cochran’s Q statistic.
- SNP-specific forest plots.
- Leave-one-out analysis.
- Funnel plots.
- Radial MR plots.
- Formal outlier procedures such as MR-PRESSO.

These methods identify warnings and patterns. They do not automatically
reveal the biological reason for a problem.

# What is heterogeneity?

With multiple genetic instruments, every SNP provides its own Wald
ratio.

If all SNPs are valid, measure the same linear causal effect and are
estimated correctly, their ratios should be broadly compatible after
allowing for sampling error.

**Heterogeneity** means that the SNP-specific estimates differ more than
expected from their reported uncertainty.

In layman terms:

> The genetic instruments are telling stories that do not fit together
> comfortably.

Heterogeneity is a warning, not a diagnosis. Possible causes include:

- Horizontal pleiotropy.
- Incorrect allele harmonization.
- A wrong effect scale.
- Linkage disequilibrium between instruments.
- Population differences between GWAS datasets.
- Use of an unsuitable proxy SNP.
- Different causal effects through different biological pathways.
- Selection bias or measurement problems.
- Chance, particularly with many variants.

# One teaching dataset

The fictional dataset below contains 12 independent, harmonized SNPs.
Eleven estimate an effect near `0.35`. The final SNP, `rs412`, has a
much larger ratio estimate.

We constructed the data, so we know which variant is unusual. In real
research, that information is unknown and must be investigated.

``` r
mr_dat <- data.frame(
  SNP = paste0("rs", 401:412),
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
    0.37, 0.32, 0.36, 0.34, 0.39, 1.40
  ),
  se_outcome = c(
    0.015, 0.016, 0.017, 0.018, 0.015, 0.016,
    0.017, 0.014, 0.018, 0.019, 0.015, 0.017
  )
)

mr_dat$beta_outcome <- mr_dat$beta_exposure * mr_dat$ratio
mr_dat$ratio_se <- mr_dat$se_outcome / abs(mr_dat$beta_exposure)
mr_dat$ci_low <- mr_dat$ratio - 1.96 * mr_dat$ratio_se
mr_dat$ci_high <- mr_dat$ratio + 1.96 * mr_dat$ratio_se

mr_dat[, c(
  "SNP", "beta_exposure", "beta_outcome",
  "se_outcome", "ratio", "ratio_se"
)]
```

    ##      SNP beta_exposure beta_outcome se_outcome ratio  ratio_se
    ## 1  rs401          0.08       0.0248      0.015  0.31 0.1875000
    ## 2  rs402          0.10       0.0360      0.016  0.36 0.1600000
    ## 3  rs403          0.12       0.0408      0.017  0.34 0.1416667
    ## 4  rs404          0.15       0.0570      0.018  0.38 0.1200000
    ## 5  rs405          0.09       0.0297      0.015  0.33 0.1666667
    ## 6  rs406          0.11       0.0385      0.016  0.35 0.1454545
    ## 7  rs407          0.13       0.0481      0.017  0.37 0.1307692
    ## 8  rs408          0.07       0.0224      0.014  0.32 0.2000000
    ## 9  rs409          0.14       0.0504      0.018  0.36 0.1285714
    ## 10 rs410          0.16       0.0544      0.019  0.34 0.1187500
    ## 11 rs411          0.10       0.0390      0.015  0.39 0.1500000
    ## 12 rs412          0.12       0.1680      0.017  1.40 0.1416667

# Begin with the SNP-specific forest plot

A forest plot shows every ratio estimate and its confidence interval.
This should be inspected before focusing only on the pooled result.

``` r
mr_dat$outcome_weight <- 1 / mr_dat$se_outcome^2

ivw_estimate <- with(
  mr_dat,
  sum(outcome_weight * beta_exposure * beta_outcome) /
    sum(outcome_weight * beta_exposure^2)
)

ivw_se <- with(
  mr_dat,
  sqrt(1 / sum(outcome_weight * beta_exposure^2))
)

ivw_ci <- ivw_estimate + c(-1, 1) * 1.96 * ivw_se

c(
  estimate = ivw_estimate,
  standard_error = ivw_se,
  lower_95_CI = ivw_ci[1],
  upper_95_CI = ivw_ci[2]
)
```

    ##       estimate standard_error    lower_95_CI    upper_95_CI 
    ##     0.44414587     0.04155137     0.36270518     0.52558657

The IVW estimate is approximately `0.44`, even though 11 SNP ratios are
near `0.35`. The unusual variant pulls the pooled result upward.

<div class="figure" style="text-align: center">

<img src="Diagnosing-Unreliable-Results_files/figure-gfm/forest-plot-1.png" alt="Figure 1. SNP-specific Wald ratios and the combined fixed-effect IVW estimate. The fictional variant rs412 has a much larger estimate than the remaining variants and visibly affects the pooled estimate."  />
<p class="caption">

Figure 1. SNP-specific Wald ratios and the combined fixed-effect IVW
estimate. The fictional variant rs412 has a much larger estimate than
the remaining variants and visibly affects the pooled estimate.
</p>

</div>

## What to inspect in a forest plot

- Does one estimate lie far from the others?
- Is the unusual SNP also very precise?
- Are estimates scattered on both sides of the pooled result?
- Do most confidence intervals overlap one another?
- Does one biological group of variants form a separate cluster?
- Are any estimates extreme because `beta_exposure` is close to zero?

Visual separation is informative but subjective. Use formal statistics
as well.

# Cochran’s Q statistic

## The idea

Cochran’s Q measures how far the individual SNP associations lie from
the fitted MR line, after accounting for their uncertainty.

For first-order IVW weights, each SNP contributes:

``` text
Q contribution =
  (beta_GY - IVW estimate * beta_GX)^2 / se_GY^2
```

The total Q statistic is the sum of all SNP contributions.

``` text
Total Q = sum of SNP-specific Q contributions
Degrees of freedom = number of SNPs - 1 for IVW
```

A large Q relative to its degrees of freedom suggests more disagreement
than expected from sampling error under the model.

## Calculate Q in base R

``` r
mr_dat$residual <- with(
  mr_dat,
  beta_outcome - ivw_estimate * beta_exposure
)

mr_dat$q_contribution <- with(
  mr_dat,
  residual^2 / se_outcome^2
)

Q <- sum(mr_dat$q_contribution)
Q_df <- nrow(mr_dat) - 1
Q_p <- pchisq(Q, df = Q_df, lower.tail = FALSE)

c(
  Q = Q,
  degrees_of_freedom = Q_df,
  p_value = Q_p
)
```

    ##                  Q degrees_of_freedom            p_value 
    ##       5.006198e+01       1.100000e+01       6.100823e-07

For this example:

``` text
Q approximately 50.06
Degrees of freedom = 11
P value < 0.001
```

The variants show strong statistical heterogeneity.

## Q does not reveal the cause

A significant Q result does not prove horizontal pleiotropy. It says
that the fitted model and the SNP associations do not agree well enough
to be explained by their reported uncertainty alone.

Likewise, a non-significant Q result does not prove homogeneity. The
test may have low power when:

- Few SNPs are available.
- Associations are imprecise.
- Pleiotropic effects are small.
- Problems affect all variants similarly.

# Which SNP contributes most to Q?

The total statistic can be separated into SNP-level contributions.

``` r
q_table <- mr_dat[, c("SNP", "ratio", "residual", "q_contribution")]
q_table <- q_table[order(q_table$q_contribution, decreasing = TRUE), ]
q_table[, -1] <- round(q_table[, -1], 3)
q_table
```

    ##      SNP ratio residual q_contribution
    ## 12 rs412  1.40    0.115         45.525
    ## 10 rs410  0.34   -0.017          0.769
    ## 3  rs403  0.34   -0.012          0.540
    ## 1  rs401  0.31   -0.011          0.512
    ## 5  rs405  0.33   -0.010          0.469
    ## 9  rs409  0.36   -0.012          0.428
    ## 6  rs406  0.35   -0.010          0.419
    ## 8  rs408  0.32   -0.009          0.385
    ## 7  rs407  0.37   -0.010          0.321
    ## 4  rs404  0.38   -0.010          0.286
    ## 2  rs402  0.36   -0.008          0.277
    ## 11 rs411  0.39   -0.005          0.130

<div class="figure" style="text-align: center">

<img src="Diagnosing-Unreliable-Results_files/figure-gfm/q-contribution-figure-1.png" alt="Figure 2. Contribution of each fictional SNP to Cochran's Q. Variant rs412 contributes most of the heterogeneity, but this statistical finding still requires data and biological investigation."  />
<p class="caption">

Figure 2. Contribution of each fictional SNP to Cochran’s Q. Variant
rs412 contributes most of the heterogeneity, but this statistical
finding still requires data and biological investigation.
</p>

</div>

The SNP with the largest contribution is not automatically invalid. It
may reveal:

- A genuine alternative pathway.
- A data error.
- A population-specific effect.
- A phenotype-definition difference.
- A nonlinear or heterogeneous causal effect.
- Chance.

# Heterogeneity I-squared

An I-squared statistic can summarize the proportion of observed
dispersion that exceeds what would be expected from sampling error under
the model.

A common calculation is:

``` text
I-squared = maximum of 0 and (Q - degrees of freedom) / Q
```

``` r
heterogeneity_I2 <- max(0, (Q - Q_df) / Q)
heterogeneity_I2
```

    ## [1] 0.7802724

The fictional value is approximately `0.78`, or 78%, indicating
substantial inconsistency under this model.

## Do not confuse two I-squared statistics

| Statistic | Main question |
|:---|:---|
| Heterogeneity I-squared | How much observed variation among estimates exceeds expected sampling variation? |
| `I-squared GX` | How much relative measurement error may affect SNP–exposure associations for MR-Egger? |

They have related notation but different purposes.

Fixed cut-offs such as 25%, 50% and 75% should not replace scientific
judgment. The number of instruments, their precision and the analysis
model all matter.

# Leave-one-out analysis

## The idea

Leave-one-out analysis repeats MR several times:

1.  Remove SNP 1 and estimate the effect.
2.  Put SNP 1 back, remove SNP 2 and estimate again.
3.  Continue until every SNP has been omitted once.

If omitting one variant changes the result substantially, that variant
is influential.

## Calculate it in base R

``` r
ivw_one_dataset <- function(dat) {
  weight <- 1 / dat$se_outcome^2

  estimate <- sum(
    weight * dat$beta_exposure * dat$beta_outcome
  ) / sum(
    weight * dat$beta_exposure^2
  )

  standard_error <- sqrt(
    1 / sum(weight * dat$beta_exposure^2)
  )

  c(estimate = estimate, standard_error = standard_error)
}

loo_list <- lapply(seq_len(nrow(mr_dat)), function(i) {
  result <- ivw_one_dataset(mr_dat[-i, ])

  data.frame(
    omitted_SNP = mr_dat$SNP[i],
    estimate = unname(result["estimate"]),
    standard_error = unname(result["standard_error"])
  )
})

loo <- do.call(rbind, loo_list)
loo$ci_low <- loo$estimate - 1.96 * loo$standard_error
loo$ci_high <- loo$estimate + 1.96 * loo$standard_error

loo_round <- loo
loo_round[, -1] <- round(loo_round[, -1], 3)
loo_round
```

    ##    omitted_SNP estimate standard_error ci_low ci_high
    ## 1        rs401    0.451          0.043  0.368   0.535
    ## 2        rs402    0.450          0.043  0.366   0.535
    ## 3        rs403    0.454          0.043  0.369   0.539
    ## 4        rs404    0.453          0.044  0.366   0.540
    ## 5        rs405    0.452          0.043  0.368   0.536
    ## 6        rs406    0.453          0.043  0.368   0.537
    ## 7        rs407    0.452          0.044  0.367   0.538
    ## 8        rs408    0.450          0.042  0.366   0.533
    ## 9        rs409    0.454          0.044  0.368   0.540
    ## 10       rs410    0.459          0.044  0.372   0.546
    ## 11       rs411    0.449          0.043  0.364   0.533
    ## 12       rs412    0.354          0.043  0.269   0.439

Omitting most variants leaves the estimate near `0.45`. Omitting `rs412`
changes it to approximately `0.35`.

<div class="figure" style="text-align: center">

<img src="Diagnosing-Unreliable-Results_files/figure-gfm/leave-one-out-figure-1.png" alt="Figure 3. Leave-one-out IVW estimates. Each row shows the result after omitting the named SNP. Removing rs412 changes the estimate substantially, indicating that it is influential."  />
<p class="caption">

Figure 3. Leave-one-out IVW estimates. Each row shows the result after
omitting the named SNP. Removing rs412 changes the estimate
substantially, indicating that it is influential.
</p>

</div>

## What leave-one-out can and cannot show

It can show:

- Whether one SNP strongly influences the pooled estimate.
- Whether direction or statistical significance depends on one SNP.
- Whether the estimate is numerically stable.

It cannot prove:

- Why the variant is influential.
- That the remaining SNPs are valid.
- That multiple smaller pleiotropic effects are absent.
- That deletion produces the true causal effect.

If several invalid variants act together, omitting them one at a time
may show little change.

# Funnel plots

## What a funnel plot displays

A common MR funnel plot places:

- SNP-specific causal estimates on the horizontal axis.
- Their precision, often `1 / SE`, on the vertical axis.

Precise estimates appear toward the top. Imprecise estimates appear
toward the bottom.

When variation is balanced around the combined estimate, the plot may
look roughly symmetrical. Asymmetry can suggest directional pleiotropy
or influential variants.

<div class="figure" style="text-align: center">

<img src="Diagnosing-Unreliable-Results_files/figure-gfm/funnel-plot-1.png" alt="Figure 4. Funnel plot of fictional SNP-specific estimates against precision. The unusual rs412 estimate produces clear asymmetry. With few variants, funnel-plot interpretation is uncertain and should remain descriptive."  />
<p class="caption">

Figure 4. Funnel plot of fictional SNP-specific estimates against
precision. The unusual rs412 estimate produces clear asymmetry. With few
variants, funnel-plot interpretation is uncertain and should remain
descriptive.
</p>

</div>

## Important caution

In conventional meta-analysis, funnel plots are often discussed in
relation to publication bias. In MR, SNPs are not separate published
studies. Asymmetry more commonly motivates investigation of pleiotropy,
instrument differences and influential variants.

A funnel plot is unreliable as a formal decision rule when there are few
SNPs. Apparent symmetry also does not prove instrument validity.

# Radial MR

## Why use a radial plot?

In a conventional scatter plot, variants with different precisions can
be difficult to compare. Radial MR transforms the associations so that a
variant’s contribution to heterogeneity is easier to see.

For the first-order IVW teaching version:

``` text
Radial x = beta_GX / se_GY
Radial y = beta_GY / se_GY
```

when SNPs are oriented to positive `beta_GX` values.

The IVW estimate is still the slope through zero. A variant far from the
line has a large standardized residual and contributes strongly to Q.

``` r
mr_dat$radial_x <- mr_dat$beta_exposure / mr_dat$se_outcome
mr_dat$radial_y <- mr_dat$beta_outcome / mr_dat$se_outcome
mr_dat$radial_residual <- with(
  mr_dat,
  radial_y - ivw_estimate * radial_x
)

mr_dat[, c(
  "SNP", "radial_x", "radial_y",
  "radial_residual", "q_contribution"
)]
```

    ##      SNP radial_x radial_y radial_residual q_contribution
    ## 1  rs401 5.333333 1.653333      -0.7154447      0.5118611
    ## 2  rs402 6.250000 2.250000      -0.5259117      0.2765831
    ## 3  rs403 7.058824 2.400000      -0.7351473      0.5404416
    ## 4  rs404 8.333333 3.166667      -0.5345489      0.2857426
    ## 5  rs405 6.000000 1.980000      -0.6848752      0.4690541
    ## 6  rs406 6.875000 2.406250      -0.6472529      0.4189363
    ## 7  rs407 7.647059 2.829412      -0.5669979      0.3214866
    ## 8  rs408 5.000000 1.600000      -0.6207294      0.3853049
    ## 9  rs409 7.777778 2.800000      -0.6544679      0.4283282
    ## 10 rs410 8.421053 2.863158      -0.8770179      0.7691604
    ## 11 rs411 6.666667 2.600000      -0.3609725      0.1303011
    ## 12 rs412 7.058824 9.882353       6.7472056     45.5247834

<div class="figure" style="text-align: center">

<img src="Diagnosing-Unreliable-Results_files/figure-gfm/radial-plot-1.png" alt="Figure 5. Simplified radial IVW plot. Distance from the IVW line is directly related to a variant's Q contribution. The fictional rs412 variant is far from the fitted line."  />
<p class="caption">

Figure 5. Simplified radial IVW plot. Distance from the IVW line is
directly related to a variant’s Q contribution. The fictional rs412
variant is far from the fitted line.
</p>

</div>

This hand-built plot explains the geometry. For research, use a
validated radial-MR implementation with its documented weighting and
outlier procedure.

# MR-PRESSO

MR-PRESSO stands for **Mendelian Randomization Pleiotropy RESidual Sum
and Outlier**.

It commonly provides three components:

| Component | Question |
|:---|:---|
| Global test | Is there evidence of overall horizontal pleiotropy or residual distortion? |
| Outlier test | Which variants contribute unusually large residuals? |
| Distortion test | Does the causal estimate change materially after detected outliers are excluded? |

## Important conditions

MR-PRESSO is not an automatic truth machine.

- It needs multiple instruments.
- It is designed for particular patterns of horizontal pleiotropy.
- Its performance depends on the data and assumptions.
- Outlier correction does not prove the remaining variants are valid.
- A detected outlier must still be checked for allele, proxy, LD,
  phenotype and biological issues.
- The number of simulated distributions affects P-value resolution and
  computation time.

Example code:

``` r
library(MRPRESSO)

presso_result <- mr_presso(
  BetaOutcome = "beta.outcome",
  BetaExposure = "beta.exposure",
  SdOutcome = "se.outcome",
  SdExposure = "se.exposure",
  OUTLIERtest = TRUE,
  DISTORTIONtest = TRUE,
  data = harmonized_dat,
  NbDistribution = 10000,
  SignifThreshold = 0.05
)

presso_result
```

Record the package version, seed, number of simulations and all excluded
variants.

# What happens after removing the teaching outlier?

To demonstrate influence, we calculate an **outlier-exclusion
sensitivity analysis**. This should not silently replace the primary
all-SNP result.

``` r
without_rs412 <- subset(mr_dat, SNP != "rs412")
ivw_without_rs412 <- ivw_one_dataset(without_rs412)

weight_without <- 1 / without_rs412$se_outcome^2
residual_without <- with(
  without_rs412,
  beta_outcome - ivw_without_rs412["estimate"] * beta_exposure
)
Q_without <- sum(weight_without * residual_without^2)
Q_without_df <- nrow(without_rs412) - 1
Q_without_p <- pchisq(
  Q_without,
  df = Q_without_df,
  lower.tail = FALSE
)

data.frame(
  analysis = c("All SNPs", "Exclude rs412"),
  estimate = c(ivw_estimate, ivw_without_rs412["estimate"]),
  standard_error = c(ivw_se, ivw_without_rs412["standard_error"]),
  Q = c(Q, Q_without),
  Q_df = c(Q_df, Q_without_df),
  Q_p = c(Q_p, Q_without_p)
)
```

    ##               analysis  estimate standard_error          Q Q_df          Q_p
    ##               All SNPs 0.4441459     0.04155137 50.0619834   11 6.100823e-07
    ## estimate Exclude rs412 0.3541767     0.04346290  0.2522081   10 9.999998e-01

The estimate changes from approximately `0.44` to `0.35`, and Q falls
substantially.

This tells us that `rs412` is influential and explains much of the
statistical heterogeneity. It does **not** tell us whether the all-SNP
estimate or exclusion estimate is biologically correct.

# Before excluding any SNP

Investigate the exact reason for the warning.

## Data checks

- Recheck exposure and outcome alleles.
- Confirm beta, SE and P-value columns.
- Confirm the outcome beta is log odds rather than an odds ratio.
- Compare effect-allele frequencies.
- Confirm genome build and variant identity.
- Check whether a proxy was used and whether LD phase was correct.
- Check for duplicate or multi-allelic records.
- Confirm the SNP is present in both intended GWAS versions.

## Statistical checks

- Check exposure F statistic.
- Check LD with other instruments.
- Compare first-order and appropriate alternative weights.
- Inspect IVW and MR-Egger Q statistics.
- Examine studentized or radial residuals using validated software.
- Repeat leave-one-out and robust estimators.
- Consider multiple-testing correction for SNP-level outlier searches.

## Biological checks

- Identify the nearest and functionally linked genes.
- Search known phenotype associations.
- Ask whether the variant affects another plausible outcome pathway.
- Check whether it is a cis-variant with a clear target or a broad
  trans-acting variant.
- Consider whether the SNP represents a genuinely different exposure
  mechanism.

# When can exclusion be justified?

Exclusion is more defensible when based on a rule defined before seeing
the desired result, for example:

- Incorrect allele alignment that cannot be resolved.
- Wrong variant or genome-build mapping.
- Pre-specified proxy-quality failure.
- Residual LD above the protocol threshold.
- Pre-specified formal outlier criterion plus biological evaluation.
- Known association with a confounding or alternative pathway defined in
  the protocol.

Outcome-driven deletion is not defensible:

> “We removed the SNP because the P value became significant.”

When an outlier is removed, report both:

1.  The main analysis using the pre-specified instrument set.
2.  The exclusion sensitivity analysis with a transparent reason.

# Using TwoSampleMR

## Heterogeneity statistics

``` r
library(TwoSampleMR)

heterogeneity_results <- mr_heterogeneity(harmonized_dat)
heterogeneity_results
```

The output commonly includes Q, degrees of freedom and a P value for
supported methods such as IVW and MR-Egger.

## SNP-specific and funnel plots

``` r
single_snp_results <- mr_singlesnp(harmonized_dat)

forest_plots <- mr_forest_plot(single_snp_results)
forest_plots[[1]]

funnel_plots <- mr_funnel_plot(single_snp_results)
funnel_plots[[1]]
```

## Leave-one-out analysis

``` r
leave_one_out_results <- mr_leaveoneout(harmonized_dat)
leave_one_out_results

leave_one_out_plots <- mr_leaveoneout_plot(leave_one_out_results)
leave_one_out_plots[[1]]
```

## RadialMR

``` r
library(RadialMR)

radial_dat <- format_radial(
  BXG = harmonized_dat$beta.exposure,
  BYG = harmonized_dat$beta.outcome,
  seBXG = harmonized_dat$se.exposure,
  seBYG = harmonized_dat$se.outcome,
  RSID = harmonized_dat$SNP
)

radial_ivw_result <- ivw_radial(
  radial_dat,
  alpha = 0.05,
  weights = 3,
  summary = TRUE
)

radial_ivw_result
```

Software interfaces and defaults can change. Check the documentation for
the installed version rather than copying code without verification.

# A diagnostic sequence

Use the methods in a deliberate order.

## Step 1: Verify inputs

- Confirm harmonization.
- Confirm scales and units.
- Confirm independent instruments.
- Confirm the intended SNP set.

## Step 2: Inspect estimates visually

- SNP-specific forest plot.
- Exposure–outcome scatter plot.
- Funnel plot.
- Radial plot when appropriate.

## Step 3: Quantify disagreement

- IVW Cochran’s Q.
- MR-Egger Q where appropriate.
- Heterogeneity I-squared as a descriptive summary.
- SNP-level Q contributions or validated residual diagnostics.

## Step 4: Examine influence

- Leave-one-out analysis.
- Robust estimators from Chapter 10.
- Formal outlier procedures when pre-specified.

## Step 5: Investigate causes

- Data and allele checks.
- LD and proxy checks.
- Phenome-wide and biological lookup.
- Population and phenotype comparability.

## Step 6: Report transparently

- Main all-SNP analysis.
- Every pre-specified sensitivity analysis.
- Excluded variants and exact reasons.
- Results before and after exclusion.
- Remaining uncertainty.

# Diagnostic findings are connected

| Finding | What it suggests | What it does not prove |
|:---|:---|:---|
| Large Q and small Q P value | SNP estimates disagree beyond reported uncertainty | Horizontal pleiotropy is the cause |
| One large Q contribution | One SNP fits the MR line poorly | The SNP is biologically invalid |
| Large leave-one-out change | One SNP is influential | Removing it gives the truth |
| Funnel asymmetry | Estimates are directionally uneven | A formal mechanism or publication bias |
| Radial outlier | Large standardized residual | Why the residual is large |
| MR-PRESSO global signal | Residual pattern is inconsistent with its null model | Every detected outlier should be deleted |
| Agreement after exclusion | One variant explained much inconsistency | Remaining instruments are all valid |

# Common misunderstandings

## “Significant heterogeneity means the MR result is false”

No. It means the simple common-effect model does not describe the
variants well. The cause and consequence require investigation.

## “Non-significant Q means all SNPs are valid”

No. Q can have low power, and shared bias may not create heterogeneity.

## “The SNP with the largest ratio is always the outlier”

No. Outlyingness depends on the fitted model and precision, not
magnitude alone.

## “Leave-one-out validates every remaining SNP”

No. It evaluates one-at-a-time influence and can miss groups of invalid
instruments.

## “Funnel asymmetry proves publication bias”

No. SNP instruments are not separate published studies. In MR, asymmetry
is mainly a descriptive warning about instrument behaviour.

## “MR-PRESSO automatically cleans the dataset”

No. It detects statistical patterns under assumptions. Exclusions still
need transparent justification and reporting.

## “After deleting the outlier, only the corrected result should be reported”

No. Report both the primary result and the exclusion sensitivity result.

# Knowledge check

1.  What does heterogeneity mean in a multiple-SNP MR analysis?
2.  Name four possible causes of heterogeneity.
3.  What does Cochran’s Q measure?
4.  What are the IVW Q degrees of freedom for 15 independent SNPs?
5.  Does a significant Q test prove horizontal pleiotropy?
6.  Does a non-significant Q test prove all instruments are valid?
7.  What does a SNP-level Q contribution show?
8.  How is heterogeneity I-squared different from `I-squared GX`?
9.  What does leave-one-out analysis do?
10. What does a large change after omitting one SNP indicate?
11. Why can leave-one-out miss multiple invalid instruments?
12. What does a funnel plot place on its two axes?
13. Why should funnel asymmetry not be called publication bias
    automatically in MR?
14. What is the advantage of a radial plot?
15. Name the three commonly reported MR-PRESSO components.
16. Why should a statistical outlier not be deleted automatically?
17. What results should be reported after an outlier-exclusion analysis?

<details>

<summary>

<strong>Show suggested answers</strong>
</summary>

1.  SNP-specific causal estimates disagree more than expected from their
    reported sampling uncertainty.
2.  Examples include horizontal pleiotropy, harmonization error,
    residual LD, population differences, unsuitable proxies and
    different biological pathways.
3.  The weighted disagreement between SNP associations and the fitted MR
    model.
4.  Fourteen.
5.  No. It detects inconsistency but not its cause.
6.  No. The test may have low power, and common bias may affect all SNPs
    similarly.
7.  How much that SNP contributes to the total heterogeneity statistic
    under the fitted model.
8.  Heterogeneity I-squared describes excess dispersion among estimates;
    `I-squared GX` evaluates relative measurement error in exposure
    associations for MR-Egger.
9.  It repeats the MR estimate while omitting each SNP one at a time.
10. The omitted SNP is influential for that estimator.
11. Several variants may act together, so removing only one at a time
    produces little change.
12. SNP-specific causal estimates and a measure of precision such as
    `1 / SE`.
13. Genetic instruments are not separate published studies; asymmetry
    has different possible causes.
14. It displays precision and standardized residual distance in a form
    closely related to Q contributions.
15. Global, outlier and distortion tests.
16. Statistical unusualness does not reveal whether the cause is error,
    pleiotropy, genuine biology or chance.
17. Report the main all-SNP estimate, the exclusion estimate, the
    excluded variants, the rule and reason, and changes in
    heterogeneity.

</details>

# Key points to remember

- Heterogeneity means the genetic instruments do not fit one common MR
  story comfortably.
- Cochran’s Q quantifies disagreement but does not diagnose its cause.
- Heterogeneity I-squared and `I-squared GX` are different statistics.
- SNP-specific Q contributions help locate disagreement.
- Leave-one-out analysis detects one-at-a-time influence, not every
  pattern of invalid instruments.
- Funnel plots are descriptive and can be unreliable with few variants.
- Radial MR makes standardized residuals and Q contributions easier to
  see.
- MR-PRESSO provides formal global, outlier and distortion procedures
  under assumptions.
- A statistical outlier is not automatically an invalid instrument.
- Exclusions must follow transparent rules, and results before and after
  exclusion should both be reported.

# References

1.  Burgess, S., Butterworth, A., & Thompson, S. G. (2013). Mendelian
    randomization analysis with multiple genetic variants using
    summarized data. *Genetic Epidemiology, 37*(7), 658–665.
    <https://doi.org/10.1002/gepi.21758>

2.  Bowden, J., Del Greco M, F., Minelli, C., Davey Smith, G.,
    Sheehan, N. A., & Thompson, J. R. (2017). A framework for the
    investigation of pleiotropy in two-sample summary data Mendelian
    randomization. *Statistics in Medicine, 36*(11), 1783–1802.
    <https://doi.org/10.1002/sim.7221>

3.  Bowden, J., Spiller, W., Del Greco M, F., Sheehan, N., Thompson, J.,
    Minelli, C., & Davey Smith, G. (2018). Improving the visualization,
    interpretation and analysis of two-sample summary data Mendelian
    randomization via the radial plot and radial regression.
    *International Journal of Epidemiology, 47*(4), 1264–1278.
    <https://doi.org/10.1093/ije/dyy101>

4.  Verbanck, M., Chen, C.-Y., Neale, B., & Do, R. (2018). Detection of
    widespread horizontal pleiotropy in causal relationships inferred
    from Mendelian randomization between complex traits and diseases.
    *Nature Genetics, 50*(5), 693–698.
    <https://doi.org/10.1038/s41588-018-0099-7>

5.  Hemani, G., Bowden, J., & Davey Smith, G. (2018). Evaluating the
    potential role of pleiotropy in Mendelian randomization studies.
    *Human Molecular Genetics, 27*(R2), R195–R208.
    <https://doi.org/10.1093/hmg/ddy163>

6.  Hartwig, F. P., Davies, N. M., Hemani, G., & Davey Smith, G. (2016).
    Two-sample Mendelian randomization: avoiding the downsides of a
    powerful, widely applicable but potentially fallible technique.
    *International Journal of Epidemiology, 45*(6), 1717–1726.
    <https://doi.org/10.1093/ije/dyx028>

7.  Slob, E. A. W., & Burgess, S. (2020). A comparison of robust
    Mendelian randomization methods using summary data. *Genetic
    Epidemiology, 44*(4), 313–329. <https://doi.org/10.1002/gepi.22295>

8.  Sanderson, E., Glymour, M. M., Holmes, M. V., et al. (2022).
    Mendelian randomization. *Nature Reviews Methods Primers, 2*, 6.
    <https://doi.org/10.1038/s43586-021-00092-5>

9.  Burgess, S., Davey Smith, G., Davies, N. M., et al. (2023).
    Guidelines for performing Mendelian randomization investigations:
    update for summer 2023. *Wellcome Open Research, 4*, 186.
    <https://doi.org/10.12688/wellcomeopenres.15555.3>

10. Skrivankova, V. W., Richmond, R. C., Woolf, B. A. R., et al. (2021).
    Strengthening the Reporting of Observational Studies in Epidemiology
    Using Mendelian Randomization: The STROBE-MR Statement. *JAMA,
    326*(16), 1614–1621. <https://doi.org/10.1001/jama.2021.18236>

11. TwoSampleMR documentation. Heterogeneity, single-SNP, leave-one-out
    and funnel-plot analyses. MRC Integrative Epidemiology Unit.
    <https://mrcieu.github.io/TwoSampleMR/articles/perform_mr.html>

12. RadialMR documentation. Radial inverse-variance weighted and
    MR-Egger analyses. <https://wspiller.github.io/RadialMR/>

------------------------------------------------------------------------

**Previous chapter:** Sensitivity methods  
**Next chapter:** Directionality and colocalization
