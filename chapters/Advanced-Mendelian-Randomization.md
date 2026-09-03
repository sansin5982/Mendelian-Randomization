Chapter 13: Advanced Mendelian Randomization
================

# From one exposure to a causal system

Standard Mendelian randomization usually asks one focused question:

``` text
Does exposure X causally affect outcome Y?
```

Real biology is often more connected. Body mass index, blood pressure,
lipids and glucose may share genetic predictors and may influence one
another. A biological pathway may contain an exposure, a mediator and an
outcome. A treatment may act through a protein encoded by one gene. An
effect may also differ at low and high exposure levels.

Advanced MR methods help answer these more specific questions. They are
not automatically better than standard MR. Each method changes the
question, needs extra assumptions and can introduce new sources of
uncertainty.

This chapter introduces four extensions:

1.  **Multivariable MR:** which related exposures have direct effects?
2.  **Mediation MR:** through which pathway might an effect operate?
3.  **Nonlinear MR:** does the effect change across the exposure
    distribution?
4.  **Cis-MR and drug-target MR:** what can genetic evidence say about a
    biological target?

# Part I: Multivariable Mendelian randomization

# Why include more than one exposure?

Suppose genetic variants influence both low-density lipoprotein
cholesterol (LDL-C) and triglycerides. Both traits are associated with
coronary heart disease.

A univariable MR analysis of LDL-C estimates the effect carried through
all downstream routes linked to genetically predicted LDL-C. A separate
univariable analysis of triglycerides does the same for triglycerides.
Because the traits and their genetic predictors overlap, the two
estimates do not automatically tell us which pathway has an effect
independent of the other.

**Multivariable Mendelian randomization (MVMR)** includes both sets of
SNP–exposure associations in one model. It asks:

``` text
What is the direct effect of X1 on Y while holding X2 constant,
and what is the direct effect of X2 on Y while holding X1 constant?
```

“Holding constant” is a model-based causal comparison. It does not mean
that a person’s biology can literally change one tightly connected trait
while freezing every other process.

# Total effects and direct effects

Consider this pathway:

``` text
Exposure X1 -> Exposure X2 -> Outcome Y
       \----------------------->
```

- The **total effect** of X1 includes its direct route to Y and its
  indirect route through X2.
- The **direct effect** of X1 excludes the part operating through X2.
- The direct effect of X2 describes its effect on Y conditional on X1.

<div class="figure" style="text-align: center">

<img src="Advanced-Mendelian-Randomization_files/figure-gfm/total-direct-figure-1.png" alt="Figure 1. Univariable MR generally targets a total effect, whereas MVMR can target direct effects conditional on the other included exposures. The exact interpretation depends on the assumed causal structure."  />
<p class="caption">

Figure 1. Univariable MR generally targets a total effect, whereas MVMR
can target direct effects conditional on the other included exposures.
The exact interpretation depends on the assumed causal structure.
</p>

</div>

## A critical interpretation rule

If the univariable and multivariable estimates differ, the multivariable
estimate is not simply a “corrected” version of the first estimate. The
two analyses may target different causal effects.

For example:

- Univariable childhood-body-size MR may represent the total effect of
  childhood body size on adult disease.
- MVMR including adult body size may represent the direct effect of
  childhood body size that does not operate through adult body size.

A smaller MVMR estimate could therefore be compatible with mediation. It
could also result from weak conditional instruments, measurement error,
selection, collinearity or model misspecification. Interpretation
requires the causal diagram and diagnostics.

# MVMR assumptions

MVMR extends the familiar three MR assumptions to a set of exposures.

## 1. Relevance

The instrument set must predict the included exposures. More precisely,
it must contain enough distinct genetic information to predict each
exposure **conditional on the other exposures**.

A SNP does not need to associate with every exposure. However, the full
instrument set must separate their genetic effects.

## 2. Independence

The genetic instruments should not be associated with confounders of the
exposure–outcome relationships.

Population stratification, assortative mating, dynastic effects,
selection bias and ancestry mismatch can still threaten this assumption.

## 3. Exclusion restriction

The instruments should affect the outcome only through the set of
exposures included in the model.

This is an important change from univariable MR. A SNP may influence Y
through either X1 or X2 without violating the MVMR model. But if it also
affects Y through an omitted pathway X3, the exclusion restriction
remains violated.

MVMR can model **measured pleiotropic pathways**. It does not make all
pleiotropy disappear.

# Designing an MVMR study

## Step 1: Define the causal question

Write the estimand before selecting data.

Example:

``` text
Among genetically predicted differences in LDL-C and triglycerides,
what is the direct effect of each lipid trait on coronary heart disease
conditional on the other trait?
```

State:

- why each exposure belongs in the model;
- the proposed direction between exposures;
- whether you seek independent pathways or mediation;
- the unit and time interpretation of every exposure;
- the population to which the estimate is intended to apply.

Do not add exposures only because they are available. Every added
exposure changes the estimand and may weaken identification.

## Step 2: Draw the causal diagram

Include:

- every exposure in the MVMR model;
- plausible relationships among those exposures;
- the outcome;
- known or suspected confounders;
- important omitted biological pathways;
- selection variables when relevant.

The diagram determines whether a direct-effect interpretation is
scientifically meaningful.

## Step 3: Construct the instrument set

A common summary-data strategy is:

1.  Select genome-wide significant SNPs for each exposure.
2.  Combine the SNP lists into their union.
3.  Remove duplicate variants.
4.  Perform LD clumping across the combined set, not separately for each
    exposure and then stop.
5.  Obtain every retained SNP’s association with every included
    exposure.
6.  Obtain the same SNPs’ associations with the outcome.
7.  Harmonize alleles across all datasets.

The resulting dataset should contain one row per SNP and columns such
as:

| Field                     | Meaning                         |
|:--------------------------|:--------------------------------|
| `SNP`                     | Variant identifier              |
| `beta_X1`, `se_X1`        | SNP association with exposure 1 |
| `beta_X2`, `se_X2`        | SNP association with exposure 2 |
| `beta_Y`, `se_Y`          | SNP association with outcome    |
| Effect and other alleles  | Required for harmonization      |
| Effect-allele frequencies | Useful for allele checks        |

Selecting only SNPs for X1 can leave X2 weakly identified. Selecting
SNPs separately without joint clumping can retain correlated
instruments.

## Step 4: Harmonize all traits

One orientation must be used consistently for every SNP across every
exposure and the outcome.

Check:

- allele swaps;
- strand complements;
- palindromic variants;
- allele-frequency inconsistencies;
- missing SNPs and proxies;
- genome build;
- duplicated variants;
- ancestry of each source.

A sign error in one exposure column can alter all MVMR coefficients.

## Step 5: Check instrument strength conditionally

Univariable F statistics answer whether variants predict one exposure by
itself. MVMR needs to know whether the instruments distinguish X1 from
X2.

The **conditional F statistic** asks:

``` text
After accounting for the genetic prediction of the other exposures,
is there enough remaining information to predict this exposure?
```

A conventional value above 10 is often used as a rough screening rule,
but it is not a guarantee. Report the conditional F statistic for every
exposure and consider the specific estimator, sample overlap and
uncertainty in SNP–exposure associations.

### Layman analogy

Suppose two microphones record nearly the same singer. Both recordings
are loud, so each microphone looks informative on its own. But if we try
to separate the two singers using recordings that contain almost
identical mixtures, the individual voices are difficult to identify.

Similarly, two exposures can have strong univariable instruments but
weak **conditional** instruments when their SNP-association patterns are
nearly identical.

<div class="figure" style="text-align: center">

<img src="Advanced-Mendelian-Randomization_files/figure-gfm/conditional-strength-figure-1.png" alt="Figure 2. Conditional strength depends on whether genetic association patterns distinguish the exposures. Strong marginal associations are insufficient when the patterns are almost duplicates."  />
<p class="caption">

Figure 2. Conditional strength depends on whether genetic association
patterns distinguish the exposures. Strong marginal associations are
insufficient when the patterns are almost duplicates.
</p>

</div>

## Step 6: Estimate direct effects

With independent SNPs and first-order inverse-variance weights,
summary-data MVMR can be viewed as a weighted regression:

``` text
beta_GY = theta_1 * beta_GX1 + theta_2 * beta_GX2 + error
```

where:

- `beta_GY` is the SNP–outcome association;
- `beta_GX1` and `beta_GX2` are SNP–exposure associations;
- `theta_1` and `theta_2` are the direct causal-effect estimates;
- weights are commonly based on `1 / se_GY^2`.

The main IVW model is usually fitted without an intercept. This
code-like formula is shown as plain text so it renders reliably on
GitHub.

# Worked example: two related exposures

The fictional dataset below represents eight independent SNPs, two
exposures and one continuous outcome. It is designed for teaching, not
biological inference.

``` r
mvmr_dat <- data.frame(
  SNP = paste0("rs", 701:708),
  beta_X1 = c(0.12, 0.10, 0.08, 0.02, 0.03, 0.04, 0.09, 0.06),
  se_X1 = rep(0.020, 8),
  beta_X2 = c(0.02, 0.04, 0.03, 0.12, 0.10, 0.08, 0.07, 0.09),
  se_X2 = rep(0.020, 8),
  beta_Y = c(0.067, 0.061, 0.051, 0.045, 0.046, 0.043, 0.067, 0.056),
  se_Y = c(0.015, 0.016, 0.014, 0.017, 0.015, 0.016, 0.015, 0.016)
)

mvmr_dat
```

    ##     SNP beta_X1 se_X1 beta_X2 se_X2 beta_Y  se_Y
    ## 1 rs701    0.12  0.02    0.02  0.02  0.067 0.015
    ## 2 rs702    0.10  0.02    0.04  0.02  0.061 0.016
    ## 3 rs703    0.08  0.02    0.03  0.02  0.051 0.014
    ## 4 rs704    0.02  0.02    0.12  0.02  0.045 0.017
    ## 5 rs705    0.03  0.02    0.10  0.02  0.046 0.015
    ## 6 rs706    0.04  0.02    0.08  0.02  0.043 0.016
    ## 7 rs707    0.09  0.02    0.07  0.02  0.067 0.015
    ## 8 rs708    0.06  0.02    0.09  0.02  0.056 0.016

## Separate univariable estimates

First fit a weighted regression for each exposure separately.

``` r
fit_x1_uni <- lm(
  beta_Y ~ 0 + beta_X1,
  weights = 1 / se_Y^2,
  data = mvmr_dat
)

fit_x2_uni <- lm(
  beta_Y ~ 0 + beta_X2,
  weights = 1 / se_Y^2,
  data = mvmr_dat
)

c(
  X1_univariable = coef(fit_x1_uni)[[1]],
  X2_univariable = coef(fit_x2_uni)[[1]]
)
```

    ## X1_univariable X2_univariable 
    ##       0.690277       0.628095

The fictional univariable estimates are approximately:

``` text
X1: 0.690 outcome units per unit higher X1
X2: 0.628 outcome units per unit higher X2
```

Each estimate mixes information linked to the other exposure.

## Multivariable estimate

Now include both SNP–exposure association columns in one model.

``` r
fit_mvmr <- lm(
  beta_Y ~ 0 + beta_X1 + beta_X2,
  weights = 1 / se_Y^2,
  data = mvmr_dat
)

summary(fit_mvmr)$coefficients
```

    ##          Estimate  Std. Error  t value     Pr(>|t|)
    ## beta_X1 0.5092708 0.007421001 68.62563 6.440718e-10
    ## beta_X2 0.2934495 0.007659504 38.31182 2.111817e-08

The MVMR point estimates are approximately:

``` text
Direct effect of X1 conditional on X2: 0.509
Direct effect of X2 conditional on X1: 0.293
```

In this synthetic example, both exposures have direct effects. The
univariable estimates were larger because each separate model absorbed
part of the pattern related to the other exposure.

<div class="figure" style="text-align: center">

<img src="Advanced-Mendelian-Randomization_files/figure-gfm/mvmr-comparison-figure-1.png" alt="Figure 3. Fictional univariable and multivariable estimates. The values change because the univariable and multivariable models answer different causal questions."  />
<p class="caption">

Figure 3. Fictional univariable and multivariable estimates. The values
change because the univariable and multivariable models answer different
causal questions.
</p>

</div>

## Important limitation of the hand-built model

The simple `lm()` calculation demonstrates the coefficient logic. It is
not a complete publication workflow. It does not by itself:

- calculate conditional F statistics;
- account for uncertainty and covariance in all SNP–exposure estimates;
- model LD among variants;
- provide robust MVMR sensitivity estimators;
- fix sample overlap;
- diagnose selection or pleiotropy.

Use a validated MVMR package and a prespecified protocol for applied
work.

# MVMR in R

## Using the MVMR package

The `MVMR` package can format data, calculate direct-effect estimates,
assess conditional strength and test heterogeneity.

``` r
library(MVMR)

formatted <- format_mvmr(
  BXGs = mvmr_dat[, c("beta_X1", "beta_X2")],
  BYG = mvmr_dat$beta_Y,
  seBXGs = mvmr_dat[, c("se_X1", "se_X2")],
  seBYG = mvmr_dat$se_Y,
  RSID = mvmr_dat$SNP
)

direct_effects <- ivw_mvmr(r_input = formatted)
conditional_strength <- strength_mvmr(
  r_input = formatted,
  gencov = 0
)
validity_check <- pleiotropy_mvmr(
  r_input = formatted,
  gencov = 0
)

direct_effects
conditional_strength
validity_check
```

Setting `gencov = 0` assumes zero covariance between the estimated SNP
effects on the exposures. This may be reasonable when exposure
associations come from non-overlapping samples, but it can be
inappropriate when the same participants contribute to multiple exposure
GWAS. If samples overlap, estimate or approximate the required
covariance and conduct sensitivity analysis.

## Using TwoSampleMR

When exposure and outcome records are available through compatible
sources, the broad workflow is:

``` r
library(TwoSampleMR)

mv_exposure_dat <- mv_extract_exposures(
  id_exposure = c("exposure_id_1", "exposure_id_2")
)

mv_outcome_dat <- extract_outcome_data(
  snps = mv_exposure_dat$SNP,
  outcomes = "outcome_id"
)

mvdat <- mv_harmonise_data(
  exposure_dat = mv_exposure_dat,
  outcome_dat = mv_outcome_dat
)

mv_result <- mv_multiple(mvdat)
mv_result$result
```

Online IDs are placeholders. Confirm phenotype definitions, samples,
ancestry, units, allele alignment and current function documentation
rather than treating database extraction as automatic validation.

# Interpreting MVMR results

## Example interpretations

For a continuous outcome:

``` text
An estimate of 0.30 for X2 means that a one-unit genetically predicted
difference in X2 is associated with a 0.30-unit difference in Y,
conditional on X1, under the MVMR assumptions.
```

For a binary outcome analysed on the log-odds scale:

``` text
Odds ratio = exp(MVMR coefficient)
```

The odds ratio represents the estimated multiplicative change in outcome
odds per unit higher exposure, conditional on the other included
exposures. It is not a risk ratio and does not directly give an absolute
change in probability.

## Why a coefficient can change sign

A sign change after moving from univariable MR to MVMR may arise
because:

- the univariable estimate combined opposing pathways;
- the exposures act as mutual suppressors;
- conditional instruments are weak;
- genetic association patterns are highly collinear;
- the exposures are measured on incompatible or noisy scales;
- horizontal pleiotropy remains;
- one exposure lies downstream of another;
- selection or sample overlap has distorted associations.

Do not interpret a sign change biologically until these explanations
have been examined.

# MVMR sensitivity analysis

A credible MVMR study should consider:

| Question | Useful check |
|:---|:---|
| Are instruments strong for each exposure after conditioning? | Conditional F statistics |
| Is there excess heterogeneity not explained by the model? | MVMR Q or pleiotropy statistic |
| Does one SNP dominate? | Leave-one-out and variant contribution checks |
| Are results driven by a locus? | Locus exclusion or cis/trans sensitivity analysis |
| Are exposures too genetically similar? | Correlation, condition number, conditional F statistics, dimension reduction when justified |
| Could sample overlap matter? | Document overlap and model SNP–exposure covariance |
| Are variants correlated? | Joint clumping or LD-aware estimation |
| Are results estimator-dependent? | Robust MVMR methods where assumptions are appropriate |
| Does an omitted pathway remain? | Biological review, phenome scans and negative controls |

## Too many exposures

Adding many related traits can make the model unstable. Warning signs
include:

- very wide confidence intervals;
- coefficients that reverse with small model changes;
- low conditional F statistics;
- nearly identical SNP–exposure association columns;
- more exposures than the instruments can meaningfully distinguish.

Possible responses include narrowing the causal question, using
biologically justified groupings, increasing instrument information or
applying a validated dimension-reduction method. Data-driven exposure
selection can itself introduce bias, so it should be prespecified or
validated.

# Part II: MR for mediation

# What is mediation?

A mediator is a variable on the pathway from an exposure to an outcome.

Example:

``` text
Adiposity -> Blood pressure -> Cardiovascular disease
```

The scientific questions are:

- Does adiposity affect blood pressure?
- Does blood pressure affect cardiovascular disease?
- How much of adiposity’s effect might operate through blood pressure?
- Is there a remaining direct effect not operating through blood
  pressure?

<div class="figure" style="text-align: center">

<img src="Advanced-Mendelian-Randomization_files/figure-gfm/mediation-figure-1.png" alt="Figure 4. Mediation separates the total exposure effect into a direct route and an indirect route through a mediator. Identification requires additional assumptions beyond showing that all three variables are associated."  />
<p class="caption">

Figure 4. Mediation separates the total exposure effect into a direct
route and an indirect route through a mediator. Identification requires
additional assumptions beyond showing that all three variables are
associated.
</p>

</div>

# Two-step MR

Two-step MR estimates two causal links:

``` text
Step 1: Exposure X -> Mediator M       estimate = a
Step 2: Mediator M -> Outcome Y        estimate = b
```

Under compatible linear models and the required assumptions, the
indirect effect can be approximated by:

``` text
Indirect effect = a * b
```

Example:

``` text
a = 0.40 units higher M per unit higher X
b = 0.30 units higher Y per unit higher M

Indirect effect = 0.40 * 0.30 = 0.12 units of Y per unit higher X
```

Use uncertainty propagation, such as the delta method or bootstrap, to
calculate a confidence interval. Multiplying two point estimates without
uncertainty is incomplete.

## Required logic

The instruments for X must be valid for estimating X to M. The
instruments for M must be valid for estimating M to Y. In addition:

- X should precede M and M should precede Y;
- the M-to-Y estimate should not simply reflect X acting upstream;
- exposure–mediator interaction must be considered;
- measurement timing and biological meaning should be compatible;
- sample overlap and participant duplication should be documented;
- instruments should be strong for each step.

# MVMR mediation

An alternative is to include X and M together in MVMR.

- Univariable MR of X on Y can estimate the total effect.
- MVMR of X and M on Y can estimate the direct effect of X conditional
  on M.
- The MVMR coefficient for M estimates its direct effect conditional on
  X.

For suitable linear models, an indirect effect is sometimes approximated
as:

``` text
Indirect effect = total effect of X - direct effect of X
```

However, the difference method and product method need not agree when
scales, models, samples or assumptions differ.

# The mediated proportion

For compatible effects on the same scale:

``` text
Proportion mediated = indirect effect / total effect
```

This quantity can be misleading when:

- the total effect is close to zero;
- direct and indirect effects have opposite signs;
- the estimates are on nonlinear scales such as odds ratios;
- exposure–mediator interaction is present;
- multiple mediators affect one another;
- the confidence interval is extremely wide.

Report the total, direct and indirect effects with confidence intervals.
Treat a percentage mediated as a secondary summary, not the main
evidence.

# Mediation is not proved by attenuation

A smaller X coefficient after including M is consistent with mediation,
but it is not sufficient evidence. Attenuation can also result from weak
conditional instruments, correlated measurement error, selection,
collinearity or invalid instruments.

A defensible mediation claim needs:

1.  A biologically credible time order.
2.  Evidence for X to M.
3.  Evidence for M to Y under an appropriate model.
4.  Strong instruments for the relevant conditional effects.
5.  Sensitivity analyses for pleiotropy and direction.
6.  Compatible scales and explicit uncertainty.

# Part III: Nonlinear Mendelian randomization

# Why linearity matters

Standard summary-data MR commonly estimates an average linear effect:

``` text
Each one-unit increase in X is assumed to have the same effect on Y.
```

Biology may instead contain:

- thresholds;
- saturation;
- J-shaped or U-shaped relationships;
- different effects at low and high exposure levels.

For example, correcting a severe nutrient deficiency may help, while
increasing the nutrient above an adequate level may offer little
additional benefit. A single average slope could hide this pattern.

<div class="figure" style="text-align: center">

<img src="Advanced-Mendelian-Randomization_files/figure-gfm/nonlinear-figure-1.png" alt="Figure 5. A single linear MR estimate summarizes an average slope and can conceal a threshold or saturation pattern. The fictional curves illustrate concepts, not estimated clinical thresholds."  />
<p class="caption">

Figure 5. A single linear MR estimate summarizes an average slope and
can conceal a threshold or saturation pattern. The fictional curves
illustrate concepts, not estimated clinical thresholds.
</p>

</div>

# Why not divide people by measured exposure?

It is tempting to divide participants into low, middle and high measured
X and run MR within each group. This can create **collider bias**
because X is affected by both the genetic instrument and other causes.

Conditioning directly on X can induce an association between the genetic
instrument and those other causes, damaging the independence assumption.

Nonlinear MR therefore uses specialized stratification approaches
intended to form groups without simply conditioning on the raw exposure.
Common approaches include:

- the residual method;
- the doubly ranked method;
- localized average causal effects summarized by piecewise-linear or
  fractional-polynomial curves.

The methods have different assumptions. Recent methodological work has
shown that violations of constant genetic effects can seriously bias
some nonlinear analyses, so comparing suitable methods and checking
instrument behaviour across strata is important.

# What nonlinear MR usually requires

Nonlinear MR commonly requires individual-level data containing:

- genotype or a genetic score;
- measured exposure;
- outcome;
- appropriate covariates;
- sufficient participants throughout the exposure distribution.

Important checks include:

- instrument strength within strata;
- whether genetic effects on the exposure vary across individuals;
- sparse data at the extremes;
- selection and survival bias;
- exposure measurement error;
- outcome model and link function;
- replication with a second stratification method;
- whether an apparent threshold is supported by confidence intervals.

# Interpreting a nonlinear curve

Do not conclude that an intervention should target a visually selected
threshold merely because a fitted curve bends there.

A nonlinear MR curve describes genetic contrasts under its assumptions.
It may not identify:

- an exact treatment threshold;
- the effect of rapidly changing exposure;
- the effect in people outside the analysed population;
- short-term versus long-term effects;
- benefits and harms of a specific intervention.

Clinical thresholds require intervention evidence, absolute-risk
analysis and consideration of harms, feasibility and patient context.

# Part IV: Cis-MR and drug-target MR

# What is cis-MR?

In **cis-MR**, instruments are selected from a region near the gene
encoding or regulating the exposure of interest. The exposure may be
gene expression, protein concentration or activity of a biological
target.

Examples include variants near:

- `PCSK9` as proxies for perturbing the PCSK9 pathway;
- `HMGCR` as proxies for inhibition of HMG-CoA reductase;
- a cytokine-receptor gene as proxies for altering inflammatory
  signalling.

Restricting variants to a biologically relevant region can make the
target interpretation more specific than a genome-wide instrument. It
does not guarantee validity.

# Drug-target MR

Drug-target MR uses genetic variants to ask whether perturbing a target
is expected to influence disease or adverse outcomes.

The reasoning chain is:

``` text
Variant near target gene
        -> target expression or protein activity
        -> downstream biomarker
        -> disease outcome
```

This approach can support:

- target validation;
- indication prioritization;
- investigation of possible adverse effects;
- comparison of targets influencing the same biomarker;
- evidence before an expensive clinical trial.

It cannot show by itself that a particular drug, dose or treatment
schedule will work.

<div class="figure" style="text-align: center">

<img src="Advanced-Mendelian-Randomization_files/figure-gfm/drug-target-figure-1.png" alt="Figure 6. Drug-target MR uses a local genetic proxy to investigate a target pathway. Translation to a medicine requires additional evidence about mechanism, dose, timing, safety and the drug itself."  />
<p class="caption">

Figure 6. Drug-target MR uses a local genetic proxy to investigate a
target pathway. Translation to a medicine requires additional evidence
about mechanism, dose, timing, safety and the drug itself.
</p>

</div>

# A real-life example: PCSK9

Rare and common variants affecting the PCSK9 pathway have been
associated with LDL-C and coronary disease. This human genetic evidence
contributed to the biological case that lowering LDL-C through PCSK9
should reduce atherosclerotic cardiovascular risk. PCSK9-inhibiting
medicines were subsequently evaluated in randomized trials.

The lesson is not that MR “discovered the drug” or replaced trials. The
stronger lesson is that converging evidence from genetics, biology,
pharmacology and randomized trials can support a target and clarify
expected consequences.

Genetic analyses have also associated LDL-lowering PCSK9 variants with a
higher risk of type 2 diabetes. Such findings can generate safety
hypotheses, but the magnitude and timescale of a genetic association
should not be copied directly onto a drug label.

# Why local regions need special care

## Linkage disequilibrium

Cis variants are often correlated. Standard IVW formulas that assume
independent SNPs will underestimate uncertainty or misweight evidence if
LD is ignored.

Options include:

- selecting approximately independent variants;
- fitting an LD-aware MR model using an ancestry-matched correlation
  matrix;
- conducting conditional analysis to identify distinct signals;
- using a single strong variant with a Wald ratio when appropriate,
  while acknowledging its limited sensitivity analysis.

## Colocalization

Two associations in the same gene region may be driven by different
causal variants that are correlated through LD.

Therefore ask:

``` text
Do the molecular exposure and disease outcome share the same causal signal?
```

Colocalization strengthens a target claim when there is support for a
shared regional signal. Lack of colocalization can weaken the claim, but
poor power, incomplete variant coverage or multiple causal variants may
also explain an uncertain result.

The directionality and colocalization workflow from Chapter 12 is
especially important for cis-MR.

## Tissue, cell type and molecular assay

A gene may act differently across tissues. A blood eQTL may not
represent expression in liver, brain or a disease-relevant immune cell.

Also examine:

- tissue and cell specificity;
- transcript and splice isoforms;
- whether a pQTL reflects true protein abundance or assay binding;
- whether variants affect nearby genes;
- cis versus trans effects;
- developmental stage and disease state.

# Genetics is not identical to pharmacology

A genetic variant often represents a small, lifelong perturbation. A
medicine may be started in adulthood, produce a larger change, have a
nonlinear dose response and create off-target effects.

| Genetic proxy | Medicine |
|:---|:---|
| Usually present from conception | Usually started at a defined age |
| Often a modest lifelong effect | Can create a larger, time-limited effect |
| May alter expression or activity indirectly | Has a specific pharmacologic mechanism |
| Effect may differ by tissue | Distribution depends on drug properties |
| Represents target perturbation | Includes formulation, adherence and off-target effects |

MR is best viewed as evidence about a target pathway, not a complete
simulation of a clinical intervention.

# A practical drug-target protocol

## Step 1: Define target and direction

Specify:

- gene and protein;
- intended direction of perturbation: inhibition or activation;
- molecular exposure used as the proxy;
- intended indication;
- primary efficacy outcome;
- plausible adverse outcomes.

## Step 2: Select variants with biological justification

Define the cis window before analysis. Explain whether the instruments
are eQTLs, pQTLs, functional variants or biomarker-associated variants
near the gene.

## Step 3: Confirm instrument relevance

Report association strength and explain what aspect of target biology
the variant proxies. A variant associated with a downstream biomarker
may not uniquely identify one target mechanism.

## Step 4: Harmonize and model LD

Use consistent alleles and an ancestry-matched LD reference. Avoid
treating correlated variants as independent.

## Step 5: Establish regional signal compatibility

Perform colocalization or fine-mapping-informed analysis for the
molecular exposure and outcome. Use complete regional data, justified
priors and sensitivity analyses.

## Step 6: Triangulate target consequences

Assess:

- disease outcome;
- intermediate biomarkers;
- related diseases;
- potential adverse effects;
- tissue-specific molecular data;
- alternative variants or instruments reflecting the same target.

## Step 7: Compare with external evidence

Integrate:

- laboratory target biology;
- rare human mutations;
- observational evidence;
- other genetic methods;
- pharmacology;
- randomized trials when available.

# Choosing the correct advanced method

| Scientific question | Primary design | Main output | Major caution |
|:---|:---|:---|:---|
| Does X affect Y overall? | Univariable MR | Total or overall effect | Horizontal pleiotropy |
| Which related exposures affect Y directly? | MVMR | Conditional direct effects | Conditional weak instruments |
| Does X act through M? | Two-step MR and/or MVMR | Indirect and direct effects | Extra mediation assumptions |
| Does effect size vary across X? | Nonlinear MR | Local effects or fitted curve | Collider bias and varying genetic effects |
| Does perturbing a protein target affect disease? | Cis/drug-target MR | Target-pathway evidence | LD, colocalization and drug translation |
| Do two interventions interact? | Factorial MR | Joint or interaction contrast | Power and factorial assumptions |

# Integrated advanced MR workflow

Use this sequence:

1.  **Start with one causal question.** Do not choose the method first.
2.  **Draw a causal diagram.** Define total, direct, indirect or local
    effects.
3.  **Choose data that match the estimand.** Record ancestry, samples,
    units and timing.
4.  **Construct instruments across all required traits.** Handle LD
    jointly.
5.  **Harmonize once, then audit carefully.** Track excluded and proxied
    variants.
6.  **Check the relevant strength measure.** In MVMR, report conditional
    strength.
7.  **Fit the prespecified primary model.** Keep effect scales
    interpretable.
8.  **Run design-specific sensitivity analyses.** There is no universal
    checklist.
9.  **Compare related estimands.** Explain why estimates may differ.
10. **Triangulate.** Combine MR with biological, epidemiological and
    experimental evidence.
11. **Report uncertainty and limitations.** Avoid causal certainty from
    one method.

# Reporting checklist

For an advanced MR analysis, report:

## Question and estimand

- causal question;
- causal diagram;
- total, direct, indirect, local or target effect;
- units and outcome scale;
- target population and time interpretation.

## Data

- GWAS or individual-level source for every trait;
- sample size, ancestry and phenotype definition;
- participant overlap;
- genome build;
- covariate adjustment in each source;
- tissue and assay for molecular traits.

## Instruments

- selection threshold and genomic region;
- clumping or LD model;
- harmonization decisions;
- proxies and excluded SNPs;
- marginal and conditional strength where appropriate.

## Analysis

- software and version;
- primary estimator;
- covariance assumptions;
- sensitivity estimators and diagnostics;
- multiple-testing strategy;
- colocalization priors and regional coverage;
- nonlinear stratification method when used.

## Interpretation

- estimate with confidence interval;
- comparison of total and direct effects;
- evidence for or against mediation;
- assumptions that remain untested;
- distinction between genetic perturbation and intervention;
- consistency with external evidence.

# Common mistakes

## Mistake 1: Calling MVMR ordinary covariate adjustment

MVMR uses multiple SNP–exposure association vectors to estimate direct
causal effects. It is not equivalent to adding measured covariates to a
conventional regression.

## Mistake 2: Checking only univariable F statistics

Strong marginal instruments may be weak after accounting for correlated
exposures. Report conditional F statistics.

## Mistake 3: Adding every available exposure

More exposures can reduce identifiability and change the estimand.
Include traits because the causal question requires them.

## Mistake 4: Declaring mediation from coefficient attenuation

Attenuation is compatible with mediation but also with weak instruments
and collinearity. Estimate the pathway explicitly and quantify
uncertainty.

## Mistake 5: Stratifying directly on exposure for nonlinear MR

This may create collider bias. Use a validated nonlinear MR design and
assess its assumptions.

## Mistake 6: Treating nearby cis variants as independent

Model LD or select independent variants. Otherwise precision and
evidence can be misleading.

## Mistake 7: Skipping colocalization in a target region

Nearby exposure and outcome signals may be different signals in LD.
Regional compatibility must be evaluated.

## Mistake 8: Translating a genetic estimate directly into a drug dose

Genetic and pharmacologic perturbations differ in timing, magnitude,
tissue distribution and off-target effects.

# Knowledge check

## Question 1

An exposure has a strong univariable F statistic but a conditional F
statistic of 4 after adding a related exposure. What is the main
concern?

<details>

<summary>

Answer
</summary>

The instruments do not clearly distinguish that exposure from the other
exposure. Its direct-effect estimate may suffer from conditional
weak-instrument bias even though the univariable instrument looked
strong.

</details>

## Question 2

A univariable MR estimate is 0.50 and the direct MVMR estimate after
including a mediator is 0.20. Does this prove that 60% of the effect is
mediated?

<details>

<summary>

Answer
</summary>

No. The difference is compatible with mediation, but the calculation
requires compatible estimands and scales, valid and strong instruments,
appropriate causal ordering, no problematic interaction, and uncertainty
estimation. Weak conditional instruments or model misspecification could
also cause attenuation.

</details>

## Question 3

Why is it unsafe to divide participants into low and high exposure
groups using measured X and then run MR separately?

<details>

<summary>

Answer
</summary>

Measured X is influenced by both the genetic instrument and other
causes. Conditioning directly on it can induce an association between
the instrument and those other causes, creating collider bias.

</details>

## Question 4

Two cis variants near a gene associate with protein concentration and
disease. What additional regional question should be asked?

<details>

<summary>

Answer
</summary>

Whether the protein and disease associations are consistent with the
same causal variant. Colocalization or fine-mapping-informed analysis
helps distinguish a shared signal from different correlated signals.

</details>

## Question 5

What can drug-target MR support, and what can it not establish alone?

<details>

<summary>

Answer
</summary>

It can support or weaken evidence that perturbing a target pathway
changes an outcome and can generate safety hypotheses. It cannot
establish the efficacy, dose, duration, adherence, off-target effects or
clinical safety of a particular medicine without additional evidence and
randomized trials.

</details>

# Chapter summary

- Univariable MR often estimates an overall or total effect; MVMR
  estimates direct effects conditional on other included exposures.
- MVMR models measured exposure pathways but does not remove unmeasured
  horizontal pleiotropy.
- Instrument strength must be assessed conditionally for every exposure.
- Highly similar genetic association patterns can make direct effects
  difficult to separate.
- Mediation can be studied with two-step MR, MVMR or both, but requires
  extra assumptions and explicit uncertainty.
- Nonlinear MR investigates whether effects vary across the exposure
  distribution and needs specialized methods to avoid collider bias.
- Cis-MR can sharpen biological interpretation, but LD, tissue
  relevance, assay validity and colocalization are central.
- Drug-target MR provides evidence about a target pathway, not a direct
  prediction of a drug’s dose or clinical effect.
- Advanced methods are useful only when their estimand matches the
  biological question.

# References

1.  Burgess S, Thompson SG. Multivariable Mendelian randomization: the
    use of pleiotropic genetic variants to estimate causal effects.
    *American Journal of Epidemiology*. 2015;181(4):251–260.
    [doi:10.1093/aje/kwu283](https://doi.org/10.1093/aje/kwu283)

2.  Sanderson E, Davey Smith G, Windmeijer F, Bowden J. An examination
    of multivariable Mendelian randomization in the single-sample and
    two-sample summary data settings. *International Journal of
    Epidemiology*. 2019;48(3):713–727.
    [doi:10.1093/ije/dyy262](https://doi.org/10.1093/ije/dyy262)

3.  Sanderson E, Spiller W, Bowden J. Testing and correcting for weak
    and pleiotropic instruments in two-sample multivariable Mendelian
    randomization. *Statistics in Medicine*. 2021;40(25):5434–5452.
    [doi:10.1002/sim.9133](https://doi.org/10.1002/sim.9133)

4.  Carter AR, Sanderson E, Hammerton G, et al. Mendelian randomisation
    for mediation analysis: current methods and challenges for
    implementation. *European Journal of Epidemiology*.
    2021;36(5):465–478.
    [doi:10.1007/s10654-021-00757-1](https://doi.org/10.1007/s10654-021-00757-1)

5.  Burgess S, Daniel RM, Butterworth AS, Thompson SG. Network Mendelian
    randomization: using genetic variants as instrumental variables to
    investigate mediation in causal pathways. *International Journal of
    Epidemiology*. 2015;44(2):484–495.
    [doi:10.1093/ije/dyu176](https://doi.org/10.1093/ije/dyu176)

6.  Staley JR, Burgess S. Semiparametric methods for estimation of a
    nonlinear exposure–outcome relationship using instrumental variables
    with application to Mendelian randomization. *Genetic Epidemiology*.
    2017;41(4):341–352.
    [doi:10.1002/gepi.22041](https://doi.org/10.1002/gepi.22041)

7.  Tian H, Mason AM, Liu C, Burgess S. Relaxing parametric assumptions
    for non-linear Mendelian randomization using a doubly-ranked
    stratification method. *PLoS Genetics*. 2023;19(6):e1010823.
    [doi:10.1371/journal.pgen.1010823](https://doi.org/10.1371/journal.pgen.1010823)

8.  Burgess S, Davies NM, Thompson SG. Instrumental variable analysis
    with a nonlinear exposure–outcome relationship. *Epidemiology*.
    2014;25(6):877–885.
    [doi:10.1097/EDE.0000000000000161](https://doi.org/10.1097/EDE.0000000000000161)

9.  Burgess S, Butterworth A, Malarstig A, Thompson SG. Use of Mendelian
    randomisation to assess potential benefit of clinical intervention.
    *BMJ*. 2012;345:e7325.
    [doi:10.1136/bmj.e7325](https://doi.org/10.1136/bmj.e7325)

10. Burgess S, Ference BA, Staley JR, et al. Association of LPA variants
    with risk of coronary disease and the implications for
    lipoprotein(a)-lowering therapies: a Mendelian randomization
    analysis. *JAMA Cardiology*. 2018;3(7):619–627.
    [doi:10.1001/jamacardio.2018.1470](https://doi.org/10.1001/jamacardio.2018.1470)

11. Schmidt AF, Swerdlow DI, Holmes MV, et al. PCSK9 genetic variants
    and risk of type 2 diabetes: a Mendelian randomisation study. *The
    Lancet Diabetes & Endocrinology*. 2017;5(2):97–105.
    [doi:10.1016/S2213-8587(16)30396-5](https://doi.org/10.1016/S2213-8587(16)30396-5)

12. Ference BA, Robinson JG, Brook RD, et al. Variation in PCSK9 and
    HMGCR and risk of cardiovascular disease and diabetes. *New England
    Journal of Medicine*. 2016;375(22):2144–2153.
    [doi:10.1056/NEJMoa1604304](https://doi.org/10.1056/NEJMoa1604304)

13. Burgess S, Davey Smith G, Davies NM, et al. Guidelines for
    performing Mendelian randomization investigations: update for
    summer 2023. *Wellcome Open Research*. 2023;4:186.
    [doi:10.12688/wellcomeopenres.15555.3](https://doi.org/10.12688/wellcomeopenres.15555.3)

14. Sanderson E, Glymour MM, Holmes MV, et al. Mendelian randomization.
    *Nature Reviews Methods Primers*. 2022;2:6.
    [doi:10.1038/s43586-021-00092-5](https://doi.org/10.1038/s43586-021-00092-5)

15. Skrivankova VW, Richmond RC, Woolf BAR, et al. Strengthening the
    reporting of observational studies in epidemiology using Mendelian
    randomization: the STROBE-MR statement. *JAMA*.
    2021;326(16):1614–1621.
    [doi:10.1001/jama.2021.18236](https://doi.org/10.1001/jama.2021.18236)

16. Spiller W, Bowden J, Sanderson E. Estimating and visualising
    multivariable Mendelian randomization analyses within a radial
    framework. *PLoS Genetics*. 2024;20(12):e1011506.
    [doi:10.1371/journal.pgen.1011506](https://doi.org/10.1371/journal.pgen.1011506)

17. Hemani G, Zheng J, Elsworth B, et al. The MR-Base platform supports
    systematic causal inference across the human phenome. *eLife*.
    2018;7:e34408.
    [doi:10.7554/eLife.34408](https://doi.org/10.7554/eLife.34408)

18. MRC Integrative Epidemiology Unit. *TwoSampleMR: multivariable MR
    functions and analysis guide*. Accessed 3 September 2026.
    [TwoSampleMR
    documentation](https://mrcieu.github.io/TwoSampleMR/articles/perform_mr.html)

19. Spiller W, Bowden J, Sanderson E. *MVMR: an R package for
    multivariable Mendelian randomization*. Accessed 3 September 2026.
    [MVMR tutorial](https://wspiller.github.io/MVMR/articles/MVMR.html)

------------------------------------------------------------------------

**Previous chapter:** [Directionality and
Colocalization](12-Directionality-and-Colocalization.md)  
**Next chapter:** Complete Mendelian Randomization Analysis in R
