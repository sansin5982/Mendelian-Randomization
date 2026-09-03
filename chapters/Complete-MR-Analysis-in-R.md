Chapter 14: Complete MR Analysis in R
================

# The purpose of this chapter

Previous chapters explained the pieces of Mendelian randomization. This
chapter joins them into one practical analysis.

We will move through the complete sequence:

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

The worked example uses fictional harmonized summary data so that the
calculations can run without an internet connection or private data. A
second workflow shows how to apply the same protocol to local GWAS files
with `TwoSampleMR`.

The example outcome is binary, so SNP–outcome effects and MR estimates
are on the log-odds scale. The data are deliberately clean for teaching.
Real data require more investigation.

# Part I: Write the protocol before running R

# Step 1: Define the causal question

For this chapter, the fictional research question is:

> Does a one-standard-deviation genetically predicted increase in
> circulating biomarker X increase the odds of disease Y?

The target estimand is:

``` text
Change in log odds of disease Y per 1-SD higher genetically predicted X
```

After exponentiation, it becomes:

``` text
Odds ratio for disease Y per 1-SD higher genetically predicted X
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

1.  **Relevance:** the SNPs predict biomarker X.
2.  **Independence:** the SNPs are not associated with confounders of X
    and disease Y.
3.  **Exclusion restriction:** the SNPs affect disease Y only through X,
    not through another pathway.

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

# Part II: Understand the input data

# Minimum summary-statistics columns

For each SNP, the exposure and outcome datasets should contain:

| Column | Meaning | Why it is needed |
|:---|:---|:---|
| `SNP` | Variant identifier | Matches variants across datasets |
| `beta` | Estimated SNP–trait effect | Supplies the association magnitude and direction |
| `se` | Standard error of beta | Quantifies uncertainty |
| `effect_allele` | Allele to which beta refers | Required for alignment |
| `other_allele` | Alternative allele | Helps detect swaps and strand issues |
| `eaf` | Effect-allele frequency | Helps resolve allele orientation |
| `pval` | Association p-value | Used for instrument selection and auditing |
| `samplesize` | GWAS sample size | Used for strength and directionality calculations |

For a binary trait, also retain `ncase`, `ncontrol` and population
prevalence when available. Confirm whether the reported beta is a log
odds ratio.

## Never assume identical column names mean identical meanings

The column called `A1` may represent the effect allele in one file and
the reference allele in another. The column called `OR` is not a beta
and must usually be converted to `log(OR)` before MR. A p-value recorded
as `LOG10P` must not be read as an ordinary p-value.

Create a data dictionary before writing import code.

# The fictional harmonized dataset

The following table contains 12 independent SNPs. All effects have
already been aligned to the same effect allele.

``` r
mr_dat <- data.frame(
  SNP = paste0("rs", 1401:1412),
  effect_allele = c("A", "G", "C", "T", "A", "G", "C", "T", "G", "A", "C", "T"),
  other_allele = c("G", "A", "T", "C", "C", "T", "G", "A", "C", "G", "A", "C"),
  eaf = c(0.12, 0.23, 0.31, 0.18, 0.42, 0.27, 0.36, 0.48, 0.15, 0.33, 0.21, 0.39),
  beta_exposure = seq(0.025, 0.135, by = 0.010),
  se_exposure = c(0.008, 0.009, 0.008, 0.010, 0.009, 0.011,
                  0.010, 0.011, 0.012, 0.012, 0.013, 0.013),
  beta_outcome = c(0.0115, 0.0127, 0.0209, 0.0221, 0.0273, 0.0335,
                   0.0337, 0.0409, 0.0431, 0.0503, 0.0515, 0.0567),
  se_outcome = c(0.018, 0.020, 0.019, 0.021, 0.020, 0.022,
                 0.021, 0.022, 0.023, 0.022, 0.024, 0.023),
  exposure_n = 250000,
  outcome_cases = 42000,
  outcome_controls = 168000
)

mr_dat
```

    ##       SNP effect_allele other_allele  eaf beta_exposure se_exposure
    ## 1  rs1401             A            G 0.12         0.025       0.008
    ## 2  rs1402             G            A 0.23         0.035       0.009
    ## 3  rs1403             C            T 0.31         0.045       0.008
    ## 4  rs1404             T            C 0.18         0.055       0.010
    ## 5  rs1405             A            C 0.42         0.065       0.009
    ## 6  rs1406             G            T 0.27         0.075       0.011
    ## 7  rs1407             C            G 0.36         0.085       0.010
    ## 8  rs1408             T            A 0.48         0.095       0.011
    ## 9  rs1409             G            C 0.15         0.105       0.012
    ## 10 rs1410             A            G 0.33         0.115       0.012
    ## 11 rs1411             C            A 0.21         0.125       0.013
    ## 12 rs1412             T            C 0.39         0.135       0.013
    ##    beta_outcome se_outcome exposure_n outcome_cases outcome_controls
    ## 1        0.0115      0.018     250000         42000           168000
    ## 2        0.0127      0.020     250000         42000           168000
    ## 3        0.0209      0.019     250000         42000           168000
    ## 4        0.0221      0.021     250000         42000           168000
    ## 5        0.0273      0.020     250000         42000           168000
    ## 6        0.0335      0.022     250000         42000           168000
    ## 7        0.0337      0.021     250000         42000           168000
    ## 8        0.0409      0.022     250000         42000           168000
    ## 9        0.0431      0.023     250000         42000           168000
    ## 10       0.0503      0.022     250000         42000           168000
    ## 11       0.0515      0.024     250000         42000           168000
    ## 12       0.0567      0.023     250000         42000           168000

The exposure is standardized, so `beta_exposure` is measured in
standard-deviation units. The outcome beta is the change in log odds of
disease per effect allele.

# Step 2: Audit the data

## Check structure and missingness

``` r
str(mr_dat)
```

    ## 'data.frame':    12 obs. of  11 variables:
    ##  $ SNP             : chr  "rs1401" "rs1402" "rs1403" "rs1404" ...
    ##  $ effect_allele   : chr  "A" "G" "C" "T" ...
    ##  $ other_allele    : chr  "G" "A" "T" "C" ...
    ##  $ eaf             : num  0.12 0.23 0.31 0.18 0.42 0.27 0.36 0.48 0.15 0.33 ...
    ##  $ beta_exposure   : num  0.025 0.035 0.045 0.055 0.065 0.075 0.085 0.095 0.105 0.115 ...
    ##  $ se_exposure     : num  0.008 0.009 0.008 0.01 0.009 0.011 0.01 0.011 0.012 0.012 ...
    ##  $ beta_outcome    : num  0.0115 0.0127 0.0209 0.0221 0.0273 0.0335 0.0337 0.0409 0.0431 0.0503 ...
    ##  $ se_outcome      : num  0.018 0.02 0.019 0.021 0.02 0.022 0.021 0.022 0.023 0.022 ...
    ##  $ exposure_n      : num  250000 250000 250000 250000 250000 250000 250000 250000 250000 250000 ...
    ##  $ outcome_cases   : num  42000 42000 42000 42000 42000 42000 42000 42000 42000 42000 ...
    ##  $ outcome_controls: num  168000 168000 168000 168000 168000 168000 168000 168000 168000 168000 ...

``` r
summary(mr_dat[, c(
  "eaf", "beta_exposure", "se_exposure",
  "beta_outcome", "se_outcome"
)])
```

    ##       eaf         beta_exposure     se_exposure      beta_outcome    
    ##  Min.   :0.1200   Min.   :0.0250   Min.   :0.0080   Min.   :0.01150  
    ##  1st Qu.:0.2025   1st Qu.:0.0525   1st Qu.:0.0090   1st Qu.:0.02180  
    ##  Median :0.2900   Median :0.0800   Median :0.0105   Median :0.03360  
    ##  Mean   :0.2875   Mean   :0.0800   Mean   :0.0105   Mean   :0.03368  
    ##  3rd Qu.:0.3675   3rd Qu.:0.1075   3rd Qu.:0.0120   3rd Qu.:0.04490  
    ##  Max.   :0.4800   Max.   :0.1350   Max.   :0.0130   Max.   :0.05670  
    ##    se_outcome     
    ##  Min.   :0.01800  
    ##  1st Qu.:0.02000  
    ##  Median :0.02150  
    ##  Mean   :0.02125  
    ##  3rd Qu.:0.02225  
    ##  Max.   :0.02400

``` r
colSums(is.na(mr_dat))
```

    ##              SNP    effect_allele     other_allele              eaf 
    ##                0                0                0                0 
    ##    beta_exposure      se_exposure     beta_outcome       se_outcome 
    ##                0                0                0                0 
    ##       exposure_n    outcome_cases outcome_controls 
    ##                0                0                0

``` r
anyDuplicated(mr_dat$SNP)
```

    ## [1] 0

Expected results:

- one row per SNP;
- no duplicate SNP identifiers;
- no missing required values;
- positive standard errors;
- allele frequencies strictly between zero and one;
- valid single-base alleles in this example.

## Write explicit validation checks

``` r
stopifnot(
  !anyDuplicated(mr_dat$SNP),
  all(is.finite(mr_dat$beta_exposure)),
  all(is.finite(mr_dat$beta_outcome)),
  all(mr_dat$se_exposure > 0),
  all(mr_dat$se_outcome > 0),
  all(mr_dat$eaf > 0 & mr_dat$eaf < 1),
  all(mr_dat$effect_allele != mr_dat$other_allele)
)
```

`stopifnot()` deliberately stops the script when a fundamental condition
fails. Silent continuation is more dangerous than a visible error.

## Check instrument-selection p-values

The exposure p-values can be reconstructed approximately from beta and
standard error:

``` r
mr_dat$z_exposure <- mr_dat$beta_exposure / mr_dat$se_exposure
mr_dat$p_exposure <- 2 * pnorm(
  abs(mr_dat$z_exposure),
  lower.tail = FALSE
)

mr_dat[, c("SNP", "z_exposure", "p_exposure")]
```

    ##       SNP z_exposure   p_exposure
    ## 1  rs1401   3.125000 1.778051e-03
    ## 2  rs1402   3.888889 1.007042e-04
    ## 3  rs1403   5.625000 1.855080e-08
    ## 4  rs1404   5.500000 3.797912e-08
    ## 5  rs1405   7.222222 5.114480e-13
    ## 6  rs1406   6.818182 9.219991e-12
    ## 7  rs1407   8.500000 1.895907e-17
    ## 8  rs1408   8.636364 5.803059e-18
    ## 9  rs1409   8.750000 2.133527e-18
    ## 10 rs1410   9.583333 9.396239e-22
    ## 11 rs1411   9.615385 6.885155e-22
    ## 12 rs1412  10.384615 2.913412e-25

In an applied analysis, use the original reported p-values when
possible. Reconstructed values may differ because of rounding, model
choice or effective sample size.

# Step 3: Check instrument strength

## SNP-level F statistics

A common approximation is:

``` text
F for one SNP = (beta_exposure / se_exposure)^2
```

``` r
mr_dat$F_snp <- (
  mr_dat$beta_exposure / mr_dat$se_exposure
)^2

mr_dat[, c("SNP", "beta_exposure", "se_exposure", "F_snp")]
```

    ##       SNP beta_exposure se_exposure      F_snp
    ## 1  rs1401         0.025       0.008   9.765625
    ## 2  rs1402         0.035       0.009  15.123457
    ## 3  rs1403         0.045       0.008  31.640625
    ## 4  rs1404         0.055       0.010  30.250000
    ## 5  rs1405         0.065       0.009  52.160494
    ## 6  rs1406         0.075       0.011  46.487603
    ## 7  rs1407         0.085       0.010  72.250000
    ## 8  rs1408         0.095       0.011  74.586777
    ## 9  rs1409         0.105       0.012  76.562500
    ## 10 rs1410         0.115       0.012  91.840278
    ## 11 rs1411         0.125       0.013  92.455621
    ## 12 rs1412         0.135       0.013 107.840237

``` r
summary(mr_dat$F_snp)
```

    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    ##   9.766  31.293  62.205  58.414  80.382 107.840

An F statistic above 10 is a traditional screening rule, not a
certificate of validity. It does not test independence or exclusion
restriction.

## Approximate combined R-squared and F statistic

For independent variants and a standardized continuous exposure:

``` text
R-squared for one SNP approximately equals:
2 * EAF * (1 - EAF) * beta_exposure^2
```

For K independent SNPs, their R-squared values can be summed
approximately. A combined F statistic can then be estimated.

``` r
mr_dat$R2_snp <- with(
  mr_dat,
  2 * eaf * (1 - eaf) * beta_exposure^2
)

R2_total <- sum(mr_dat$R2_snp)
K <- nrow(mr_dat)
N_exposure <- unique(mr_dat$exposure_n)

F_combined <- ((N_exposure - K - 1) / K) *
  (R2_total / (1 - R2_total))

data.frame(
  number_of_snps = K,
  R2_total = R2_total,
  F_combined = F_combined
)
```

    ##   number_of_snps   R2_total F_combined
    ## 1             12 0.03695082   799.3038

For this fictional dataset, the approximate combined R-squared is 0.037
and the combined F statistic is about 799. This is intentionally a
strong teaching instrument.

In real studies, confirm phenotype scaling, LD independence and
sample-size definition before using this approximation. For binary
exposures, use a method appropriate to the liability or association
scale.

<div class="figure" style="text-align: center">

<img src="Complete-MR-Analysis-in-R_files/figure-gfm/strength-figure-1.png" alt="Figure 2. SNP-level instrument strength in the fictional dataset. The dashed line shows the traditional F = 10 screening threshold; it does not test the other MR assumptions."  />
<p class="caption">

Figure 2. SNP-level instrument strength in the fictional dataset. The
dashed line shows the traditional F = 10 screening threshold; it does
not test the other MR assumptions.
</p>

</div>

# Part III: Estimate the causal effect

# Step 4: Calculate SNP-specific Wald ratios

For each SNP:

``` text
Wald ratio = beta_outcome / beta_exposure
```

With a binary outcome, each ratio is a log odds ratio per one-unit
higher exposure.

``` r
mr_dat$wald_ratio <- with(
  mr_dat,
  beta_outcome / beta_exposure
)

mr_dat$wald_se_first_order <- with(
  mr_dat,
  se_outcome / abs(beta_exposure)
)

mr_dat$wald_lower <- with(
  mr_dat,
  wald_ratio - 1.96 * wald_se_first_order
)

mr_dat$wald_upper <- with(
  mr_dat,
  wald_ratio + 1.96 * wald_se_first_order
)

mr_dat[, c(
  "SNP", "wald_ratio", "wald_se_first_order",
  "wald_lower", "wald_upper"
)]
```

    ##       SNP wald_ratio wald_se_first_order  wald_lower wald_upper
    ## 1  rs1401  0.4600000           0.7200000 -0.95120000  1.8712000
    ## 2  rs1402  0.3628571           0.5714286 -0.75714286  1.4828571
    ## 3  rs1403  0.4644444           0.4222222 -0.36311111  1.2920000
    ## 4  rs1404  0.4018182           0.3818182 -0.34654545  1.1501818
    ## 5  rs1405  0.4200000           0.3076923 -0.18307692  1.0230769
    ## 6  rs1406  0.4466667           0.2933333 -0.12826667  1.0216000
    ## 7  rs1407  0.3964706           0.2470588 -0.08776471  0.8807059
    ## 8  rs1408  0.4305263           0.2315789 -0.02336842  0.8844211
    ## 9  rs1409  0.4104762           0.2190476 -0.01885714  0.8398095
    ## 10 rs1410  0.4373913           0.1913043  0.06243478  0.8123478
    ## 11 rs1411  0.4120000           0.1920000  0.03568000  0.7883200
    ## 12 rs1412  0.4200000           0.1703704  0.08607407  0.7539259

The first-order standard error treats the SNP–exposure association as
estimated without error. This approximation is common when instruments
are strong but should not be mistaken for an exact universal formula.

# Step 5: Calculate the IVW estimate

The inverse-variance weighted estimate can be fitted as a weighted
regression through the origin:

``` text
beta_outcome = beta_IVW * beta_exposure + error
```

``` r
ivw_fit <- lm(
  beta_outcome ~ 0 + beta_exposure,
  weights = 1 / se_outcome^2,
  data = mr_dat
)

ivw_beta <- coef(ivw_fit)[["beta_exposure"]]

ivw_se_fixed <- sqrt(
  1 / sum(mr_dat$beta_exposure^2 / mr_dat$se_outcome^2)
)

ivw_z <- ivw_beta / ivw_se_fixed
ivw_p <- 2 * pnorm(abs(ivw_z), lower.tail = FALSE)
ivw_lower <- ivw_beta - 1.96 * ivw_se_fixed
ivw_upper <- ivw_beta + 1.96 * ivw_se_fixed

ivw_result <- data.frame(
  method = "IVW fixed effect",
  beta = ivw_beta,
  se = ivw_se_fixed,
  lower_95 = ivw_lower,
  upper_95 = ivw_upper,
  p_value = ivw_p
)

ivw_result
```

    ##             method      beta         se  lower_95  upper_95      p_value
    ## 1 IVW fixed effect 0.4211234 0.07363723 0.2767944 0.5654523 1.072209e-08

The result is approximately:

``` text
IVW beta = 0.421
95% CI = 0.277 to 0.565
p-value = 1.07 x 10^-8
```

This is the primary estimate for the fictional analysis.

# Step 6: Convert the estimate to an odds ratio

Because the outcome associations are log odds ratios:

``` text
Odds ratio = exp(beta)
```

``` r
ivw_or_result <- transform(
  ivw_result,
  odds_ratio = exp(beta),
  OR_lower_95 = exp(lower_95),
  OR_upper_95 = exp(upper_95)
)

ivw_or_result[, c(
  "method", "odds_ratio", "OR_lower_95",
  "OR_upper_95", "p_value"
)]
```

    ##             method odds_ratio OR_lower_95 OR_upper_95      p_value
    ## 1 IVW fixed effect   1.523672    1.318895    1.760244 1.072209e-08

The fictional estimate is:

``` text
OR = 1.52 per 1-SD higher genetically predicted biomarker X
95% CI = 1.32 to 1.76
```

## Correct interpretation

Under the MR assumptions, a one-standard-deviation genetically predicted
increase in biomarker X is associated with approximately 52% higher odds
of disease Y.

## Incorrect interpretations

Do not write:

- “Risk increases by 52%” unless you have actually estimated a risk
  ratio.
- “Every individual becomes 52% more likely to develop disease.”
- “Increasing X today will immediately increase disease by 52%.”
- “The result proves causality.”

An odds ratio is not an absolute probability. The genetic estimate also
reflects long-term genetically proxied differences rather than a
specific short-term intervention.

<div class="figure" style="text-align: center">

<img src="Complete-MR-Analysis-in-R_files/figure-gfm/causal-scatter-figure-1.png" alt="Figure 3. SNP–exposure and SNP–outcome associations in the fictional dataset. The IVW line is constrained through the origin; its slope is the estimated causal effect on the log-odds scale."  />
<p class="caption">

Figure 3. SNP–exposure and SNP–outcome associations in the fictional
dataset. The IVW line is constrained through the origin; its slope is
the estimated causal effect on the log-odds scale.
</p>

</div>

# Part IV: Stress-test the result

# Step 7: Test heterogeneity with Cochran’s Q

Cochran’s Q measures how much SNP–outcome associations vary around the
IVW model beyond their reported sampling uncertainty.

``` r
ivw_residuals <- with(
  mr_dat,
  beta_outcome - ivw_beta * beta_exposure
)

Q <- sum(
  (ivw_residuals / mr_dat$se_outcome)^2
)

Q_df <- nrow(mr_dat) - 1
Q_p <- pchisq(Q, df = Q_df, lower.tail = FALSE)

heterogeneity_result <- data.frame(
  Q = Q,
  degrees_of_freedom = Q_df,
  p_value = Q_p
)

heterogeneity_result
```

    ##            Q degrees_of_freedom p_value
    ## 1 0.05749341                 11       1

In this fictional dataset, Q is approximately 0.057 with 11 degrees of
freedom. There is no evidence of excess heterogeneity.

This unusually clean result reflects simulated data. In real GWAS
analyses, heterogeneity is common. A non-significant Q test does not
prove that every instrument is valid, particularly when power to detect
heterogeneity is low.

## Multiplicative random-effects IVW

When heterogeneity exists, a multiplicative random-effects model
inflates the standard error according to residual dispersion but keeps
the IVW point estimate unchanged.

``` r
residual_scale <- sqrt(max(1, Q / Q_df))
ivw_se_mre <- ivw_se_fixed * residual_scale

ivw_mre_result <- data.frame(
  method = "IVW multiplicative random effects",
  beta = ivw_beta,
  se = ivw_se_mre,
  lower_95 = ivw_beta - 1.96 * ivw_se_mre,
  upper_95 = ivw_beta + 1.96 * ivw_se_mre,
  p_value = 2 * pnorm(
    abs(ivw_beta / ivw_se_mre),
    lower.tail = FALSE
  )
)

ivw_mre_result
```

    ##                              method      beta         se  lower_95  upper_95
    ## 1 IVW multiplicative random effects 0.4211234 0.07363723 0.2767944 0.5654523
    ##        p_value
    ## 1 1.072209e-08

Because Q is very small here, the random-effects and fixed-effect
standard errors are identical. Random effects address overdispersion;
they do not remove directional pleiotropy.

# Step 8: Weighted-median estimate

The weighted-median estimator can remain consistent if at least half of
the total weight comes from valid instruments, under its assumptions.

The following simple function illustrates the point estimate:

``` r
weighted_median <- function(values, weights) {
  ordering <- order(values)
  values_ordered <- values[ordering]
  weights_ordered <- weights[ordering]
  cumulative_weight <- cumsum(weights_ordered) /
    sum(weights_ordered)
  values_ordered[which(cumulative_weight >= 0.5)[1]]
}

ratio_weights <- 1 / mr_dat$wald_se_first_order^2

weighted_median_beta <- weighted_median(
  values = mr_dat$wald_ratio,
  weights = ratio_weights
)

weighted_median_beta
```

    ## [1] 0.42

The teaching implementation returns approximately 0.420. Applied
packages use more complete procedures, including uncertainty estimation.
Do not use this short function as a replacement for validated software
in a publication.

# Step 9: MR-Egger regression

MR-Egger allows an intercept:

``` text
beta_outcome = intercept + beta_Egger * beta_exposure + error
```

- The slope estimates a causal effect under the InSIDE assumption.
- The intercept assesses average directional pleiotropy.
- A non-zero intercept can indicate directional pleiotropy.
- A non-significant intercept does not prove that pleiotropy is absent.

``` r
egger_fit <- lm(
  beta_outcome ~ beta_exposure,
  weights = 1 / se_outcome^2,
  data = mr_dat
)

egger_coefficients <- summary(egger_fit)$coefficients
egger_coefficients
```

    ##                   Estimate  Std. Error    t value     Pr(>|t|)
    ## (Intercept)   0.0002608655 0.001092748  0.2387242 8.161405e-01
    ## beta_exposure 0.4182535337 0.013248201 31.5705905 2.390016e-11

The fictional results are approximately:

``` text
MR-Egger intercept = 0.0003
Intercept p-value = 0.986

MR-Egger slope = 0.418
Slope p-value = 0.038
```

The IVW, weighted-median and MR-Egger point estimates are similar. This
consistency is reassuring but does not prove all assumptions.

MR-Egger is often imprecise and relies on the Instrument Strength
Independent of Direct Effect, or InSIDE, assumption. Its intercept test
may have low power, especially with few variants.

# Step 10: Leave-one-out analysis

Leave-one-out analysis repeats IVW after removing one SNP at a time.

``` r
leave_one_out <- lapply(
  seq_len(nrow(mr_dat)),
  function(i) {
    reduced <- mr_dat[-i, ]
    weights <- 1 / reduced$se_outcome^2

    beta <- sum(
      weights * reduced$beta_exposure * reduced$beta_outcome
    ) / sum(
      weights * reduced$beta_exposure^2
    )

    se <- sqrt(
      1 / sum(weights * reduced$beta_exposure^2)
    )

    data.frame(
      SNP_removed = mr_dat$SNP[i],
      beta = beta,
      se = se,
      lower_95 = beta - 1.96 * se,
      upper_95 = beta + 1.96 * se
    )
  }
)

leave_one_out <- do.call(rbind, leave_one_out)
leave_one_out
```

    ##    SNP_removed      beta         se  lower_95  upper_95
    ## 1       rs1401 0.4207124 0.07402540 0.2756226 0.5658022
    ## 2       rs1402 0.4221073 0.07425637 0.2765648 0.5676498
    ## 3       rs1403 0.4197643 0.07478334 0.2731890 0.5663397
    ## 4       rs1404 0.4218691 0.07504611 0.2747788 0.5689595
    ## 5       rs1405 0.4211916 0.07584113 0.2725430 0.5698402
    ## 6       rs1406 0.4194054 0.07607326 0.2703018 0.5685090
    ## 7       rs1407 0.4235270 0.07714351 0.2723257 0.5747282
    ## 8       rs1408 0.4200657 0.07766839 0.2678356 0.5722957
    ## 9       rs1409 0.4224799 0.07818764 0.2692321 0.5757277
    ## 10      rs1410 0.4182938 0.07978471 0.2619157 0.5746718
    ## 11      rs1411 0.4226968 0.07973456 0.2664170 0.5789765
    ## 12      rs1412 0.4213814 0.08165865 0.2613305 0.5814324

All estimates remain close to the full IVW estimate, so no single SNP
dominates this fictional result.

<div class="figure" style="text-align: center">

<img src="Complete-MR-Analysis-in-R_files/figure-gfm/leave-one-out-figure-1.png" alt="Figure 4. Leave-one-out IVW estimates. Stability after removing each SNP suggests that the fictional result is not driven by one instrument."  />
<p class="caption">

Figure 4. Leave-one-out IVW estimates. Stability after removing each SNP
suggests that the fictional result is not driven by one instrument.
</p>

</div>

# Step 11: Single-SNP forest plot

<div class="figure" style="text-align: center">

<img src="Complete-MR-Analysis-in-R_files/figure-gfm/single-snp-forest-figure-1.png" alt="Figure 5. SNP-specific Wald ratios with 95% confidence intervals. Wide intervals show that individual variants are imprecise even when their combined IVW estimate is informative."  />
<p class="caption">

Figure 5. SNP-specific Wald ratios with 95% confidence intervals. Wide
intervals show that individual variants are imprecise even when their
combined IVW estimate is informative.
</p>

</div>

# Step 12: Funnel plot

A funnel plot displays SNP-specific estimates against precision. Strong
asymmetry can suggest directional pleiotropy or small-study-like
patterns, but visual interpretation is subjective.

<div class="figure" style="text-align: center">

<img src="Complete-MR-Analysis-in-R_files/figure-gfm/funnel-figure-1.png" alt="Figure 6. Funnel plot of SNP-specific estimates against precision. The fictional pattern is broadly symmetric; funnel plots are diagnostic aids rather than formal proof of instrument validity."  />
<p class="caption">

Figure 6. Funnel plot of SNP-specific estimates against precision. The
fictional pattern is broadly symmetric; funnel plots are diagnostic aids
rather than formal proof of instrument validity.
</p>

</div>

# Step 13: Compare estimators

``` r
egger_slope <- egger_coefficients["beta_exposure", ]

method_results <- rbind(
  ivw_result,
  ivw_mre_result,
  data.frame(
    method = "Weighted median",
    beta = weighted_median_beta,
    se = NA_real_,
    lower_95 = NA_real_,
    upper_95 = NA_real_,
    p_value = NA_real_
  ),
  data.frame(
    method = "MR-Egger",
    beta = egger_slope[["Estimate"]],
    se = egger_slope[["Std. Error"]],
    lower_95 = egger_slope[["Estimate"]] -
      1.96 * egger_slope[["Std. Error"]],
    upper_95 = egger_slope[["Estimate"]] +
      1.96 * egger_slope[["Std. Error"]],
    p_value = egger_slope[["Pr(>|t|)"]]
  )
)

method_results
```

    ##                              method      beta         se  lower_95  upper_95
    ## 1                  IVW fixed effect 0.4211234 0.07363723 0.2767944 0.5654523
    ## 2 IVW multiplicative random effects 0.4211234 0.07363723 0.2767944 0.5654523
    ## 3                   Weighted median 0.4200000         NA        NA        NA
    ## 4                          MR-Egger 0.4182535 0.01324820 0.3922871 0.4442200
    ##        p_value
    ## 1 1.072209e-08
    ## 2 1.072209e-08
    ## 3           NA
    ## 4 2.390016e-11

The weighted-median standard error is intentionally left missing because
the short teaching function only calculates a point estimate. The
package workflow below provides validated inference.

## Evidence pattern in the example

| Evidence component | Fictional finding | Interpretation |
|:---|:---|:---|
| Instrument strength | Strong SNP-level and combined F statistics | Relevance supported |
| IVW estimate | Positive, precise association | Primary evidence supports an effect |
| Weighted median | Similar point estimate | Robust to a different validity structure |
| MR-Egger slope | Similar but less precise | Direction consistent |
| MR-Egger intercept | Near zero | No detected directional pleiotropy |
| Cochran’s Q | No excess heterogeneity | SNPs are statistically consistent |
| Leave-one-out | Stable | No single SNP drives the estimate |
| Directionality | Not evaluated in the base example | Must be assessed with suitable data |
| Colocalization | Not relevant for this genome-wide teaching instrument | Important for cis or target MR |

# Part V: Run the workflow with TwoSampleMR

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

# Part VI: Save a reproducible analysis record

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

> Biomarker X causes disease Y because IVW was significant.

This statement ignores assumptions, sensitivity analyses, effect scale
and uncertainty.

## Better conclusion for the fictional example

> Genetically predicted higher biomarker X was associated with higher
> odds of disease Y. The IVW estimate corresponded to an odds ratio of
> 1.52 per one-standard-deviation higher X (95% CI 1.32–1.76).
> Weighted-median and MR-Egger point estimates were similar, Cochran’s Q
> did not indicate excess heterogeneity, the MR-Egger intercept did not
> detect directional pleiotropy, and leave-one-out estimates were
> stable. These results are consistent with a causal effect under the
> instrumental-variable assumptions. However, the analysis cannot prove
> the absence of horizontal pleiotropy, and the genetically proxied
> lifelong contrast should not be interpreted as the effect of a
> specific short-term intervention.

The phrase **“consistent with a causal effect under the assumptions”**
is accurate and scientifically stronger than an unsupported claim of
proof.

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

------------------------------------------------------------------------

**Previous chapter:** [Advanced Mendelian
Randomization](13-Advanced-Mendelian-Randomization.md)  
**Next chapter:** Interpretation, Reporting and Capstone Project
