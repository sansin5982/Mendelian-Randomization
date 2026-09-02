Chapter 5: The Three MR Assumptions
================

# Why are assumptions so important?

Mendelian randomization does not produce a causal conclusion merely
because genetic data were used.

A genetic variant becomes a valid **instrumental variable** only when it
satisfies specific assumptions. If these assumptions are credible, the
variant can help us estimate whether an exposure affects an outcome. If
they are seriously violated, the MR estimate may be biased or may
represent a different biological pathway.

The three core assumptions are:

1.  **Relevance:** the genetic instrument is associated with the
    exposure.
2.  **Independence:** the instrument is not associated with confounders
    of the exposure–outcome relationship.
3.  **Exclusion restriction:** the instrument affects the outcome only
    through the exposure being studied.

These ideas are the foundation of every MR analysis, from a single-SNP
study to a large two-sample analysis using hundreds of variants.

## Learning objectives

After completing this chapter, you should be able to:

1.  Explain what an instrumental variable is.
2.  Identify the instrument, exposure, outcome and confounders in an MR
    question.
3.  Explain each core assumption in layman terms.
4.  Recognize valid and invalid pathways in a causal diagram.
5.  Explain weak-instrument bias.
6.  Distinguish vertical from horizontal pleiotropy.
7.  Describe common causes of assumption violations.
8.  Explain which assumptions can be checked and which cannot be proven
    from data alone.
9.  Interpret a simple single-variant MR estimate.
10. Build an assumption checklist for a real study.

# What is an instrumental variable?

An **instrumental variable (IV)** is a variable used to isolate a part
of the exposure variation that is less affected by conventional
confounding.

In MR:

- **G** represents a genetic variant or genetic score used as the
  instrument.
- **X** represents the exposure.
- **Y** represents the outcome.
- **U** represents one or more confounders.

For example:

- G = LDL-C-associated genetic variant
- X = LDL cholesterol
- Y = coronary heart disease
- U = factors such as diet, age, smoking and healthcare-related
  behaviour

The genetic instrument is not expected to explain all variation in
LDL-C. It only needs to identify a component of LDL-C variation that can
support causal inference under the IV assumptions.

## A simple analogy

Imagine that we want to know whether studying longer improves
examination performance. Motivation is a confounder because motivated
students may both study longer and perform better.

Now imagine that some students are randomly offered access to an
additional evening study room. The offer may encourage more study time,
but it does not directly answer examination questions for them.

The offer could act as an instrument if:

1.  It changes study time.
2.  It is unrelated to the students’ underlying motivation or ability.
3.  It affects examination performance only by changing study time.

MR applies the same logic using inherited genetic variation rather than
an external offer.

# The valid MR structure

<div class="figure" style="text-align: center">

<img src="MR-Assumptions_files/figure-gfm/valid-iv-figure-1.png" alt="Figure 1. The core instrumental-variable structure in MR. The genetic instrument G affects the exposure X, which may affect the outcome Y. Confounders U can affect both X and Y, but a valid instrument is not connected to U and has no pathway to Y that bypasses X."  />
<p class="caption">

Figure 1. The core instrumental-variable structure in MR. The genetic
instrument G affects the exposure X, which may affect the outcome Y.
Confounders U can affect both X and Y, but a valid instrument is not
connected to U and has no pathway to Y that bypasses X.
</p>

</div>

The causal effect is represented by the pathway from X to Y. MR uses the
G-to-X and G-to-Y associations to estimate this effect.

The diagram is simple, but its interpretation is demanding. A study must
consider whether other biological, social or population pathways connect
G with Y.

# Assumption 1: Relevance

## Scientific statement

The genetic instrument must be associated with the exposure.

## Layman explanation

An instrument cannot tell us about the effect of an exposure if it does
not meaningfully predict or change that exposure.

If a SNP is proposed as an instrument for LDL-C, people carrying
different numbers of its effect allele should have different average
LDL-C levels.

## What evidence supports relevance?

Researchers commonly examine:

- The estimated SNP–exposure association.
- Its standard error and P value.
- Whether the association was replicated.
- The proportion of exposure variance explained.
- The F statistic or another instrument-strength measure.
- Whether the exposure GWAS was sufficiently large and relevant to the
  target population.

For standard two-sample MR, variants are often selected using a
genome-wide significance threshold and then clumped for linkage
disequilibrium. Genome-wide significance reduces false-positive
instrument selection, but it does not guarantee instrument validity.

## Strong versus weak instruments

A **strong instrument** clearly predicts the exposure. A **weak
instrument** explains very little exposure variation relative to
statistical noise.

The frequently used rule of thumb is that an F statistic below 10 may
indicate a weak instrument. This is a warning guideline, not a magical
boundary. Instrument weakness is continuous: an F statistic of 10.1 is
not automatically safe while 9.9 is automatically invalid.

<div class="figure" style="text-align: center">

<img src="MR-Assumptions_files/figure-gfm/instrument-strength-figure-1.png" alt="Figure 2. Conceptual instrument strength. A strong genetic instrument produces a clearer separation in average exposure across genotype dosage groups. The distributions still overlap because genotype explains only part of exposure variation."  />
<p class="caption">

Figure 2. Conceptual instrument strength. A strong genetic instrument
produces a clearer separation in average exposure across genotype dosage
groups. The distributions still overlap because genotype explains only
part of exposure variation.
</p>

</div>

## Why weak instruments matter

Weak instruments can cause:

- Imprecise MR estimates with wide confidence intervals.
- Reduced power to detect a true causal effect.
- Biased estimates.
- Greater sensitivity to winner’s curse and measurement error.

The direction of weak-instrument bias depends on the study design and
sample overlap:

- In a one-sample MR analysis, weak-instrument bias commonly moves
  toward the confounded observational association.
- In a two-sample analysis with completely separate samples, it commonly
  moves toward the null.
- With sample overlap, two-sample MR can begin to behave more like
  one-sample MR.

Therefore, instrument strength must be reported and interpreted in the
context of the analysis design.

## What relevance does not prove

A very strong SNP–exposure association proves only that the first
assumption is supported. It does not prove independence or exclusion
restriction.

A strong but pleiotropic variant can produce a precise yet biased causal
estimate.

# Assumption 2: Independence

## Scientific statement

The genetic instrument must be independent of confounders of the
exposure–outcome relationship.

This assumption is also called **exchangeability** in some literature.

## Layman explanation

People with different versions of the instrument should not
systematically differ in another factor that causes the outcome.

For an LDL-C to coronary-disease analysis, the genetic instrument should
not be associated with smoking, ancestry-related disease risk or family
environment in a way that independently changes coronary risk.

## How can independence be threatened?

### Population stratification

Allele frequencies and disease risks may differ across ancestry groups.
If ancestry is not adequately controlled, the genetic association may
partly represent population structure rather than the exposure effect.

### Assortative mating

People do not choose partners randomly. Partner similarity for
education, height, smoking and other traits can create correlations
between genetic variants and social or environmental characteristics
across generations.

### Dynastic effects

Parental genotype can influence the environment provided to a child. A
child’s genotype can then appear related to an outcome partly because it
is correlated with parental genotype and family environment.

### Selection and participation bias

Joining a study, remaining in follow-up or surviving until recruitment
may depend on genotype-related traits and outcome-related factors.
Conditioning on participation can create non-causal associations.

### Genotyping or batch structure

If technical batches differ across case status, ancestry or recruitment
site, artefactual genetic associations may be introduced.

## How is independence investigated?

Researchers can:

- Adjust GWAS analyses for appropriate genetic principal components.
- Restrict or stratify analyses by ancestry while reporting limited
  generalizability.
- Replicate findings in different ancestry groups.
- Test instrument associations with measured confounders.
- Use negative-control outcomes where suitable.
- Conduct within-family or sibling analyses.
- Examine selection mechanisms and sample characteristics.

These procedures can identify some concerns, but a non-significant
association with measured confounders does not prove independence from
every measured and unmeasured confounder.

# Assumption 3: Exclusion restriction

## Scientific statement

The instrument must affect the outcome only through the exposure of
interest.

## Layman explanation

The genetic instrument must not take a side road to the outcome.

If a genetic variant is used to study LDL-C and coronary disease, its
effect on coronary disease should operate through LDL-C—not through a
separate pathway such as blood pressure that is independent of LDL-C.

## Horizontal pleiotropy

**Horizontal pleiotropy** occurs when a genetic variant affects the
outcome through a pathway that does not pass through the exposure of
interest.

Example:

- G affects LDL-C.
- G separately affects blood pressure.
- Blood pressure affects coronary disease.

The path through blood pressure bypasses LDL-C and can violate exclusion
restriction.

## Vertical pleiotropy

**Vertical pleiotropy** occurs when the variant affects a downstream
trait through the exposure pathway.

Example:

- G affects LDL-C.
- LDL-C affects atherosclerotic plaque.
- Plaque affects coronary disease.

This is a mediated chain. It does not violate exclusion restriction
because the path from G to the outcome passes through the exposure.

<div class="figure" style="text-align: center">

<img src="MR-Assumptions_files/figure-gfm/pleiotropy-figure-1.png" alt="Figure 3. Vertical and horizontal pleiotropy. Vertical pleiotropy follows the exposure pathway and is compatible with MR. Horizontal pleiotropy creates a separate route from the genetic instrument to the outcome and can violate exclusion restriction."  />
<p class="caption">

Figure 3. Vertical and horizontal pleiotropy. Vertical pleiotropy
follows the exposure pathway and is compatible with MR. Horizontal
pleiotropy creates a separate route from the genetic instrument to the
outcome and can violate exclusion restriction.
</p>

</div>

## Correlated and uncorrelated pleiotropy

Horizontal pleiotropy can be described further:

- **Uncorrelated pleiotropy:** pleiotropic effects are independent of
  the SNP–exposure effects. Some robust MR methods are designed for this
  pattern.
- **Correlated pleiotropy:** the same underlying biological process
  influences both the exposure and outcome. This is often more difficult
  because the instrument–exposure and pleiotropic effects are related.

## Linkage disequilibrium can mimic pleiotropy

A selected SNP may be correlated with another nearby causal variant:

- Variant 1 affects the exposure.
- Variant 2 affects the outcome through another pathway.
- Variant 1 and Variant 2 are in linkage disequilibrium.

The observed data can then look like one pleiotropic signal.
Colocalization analysis can help assess whether the exposure and outcome
associations in a region are compatible with the same causal variant.

# A fourth condition: correct causal direction

The classical IV framework is usually presented with three assumptions.
In practical MR, researchers must also consider whether the genetic
variants primarily influence the proposed exposure rather than a related
upstream trait.

For example, a variant associated with a biomarker may actually
influence disease through another biological trait, with the biomarker
appearing downstream. This is sometimes called **reverse causation at
the genetic level**, **trait misspecification** or incorrect causal
orientation.

Useful approaches include:

- Bidirectional MR.
- Steiger directionality tests.
- Biological annotation.
- Comparing the variance explained in alternative traits.
- Using instruments located in genes with well-understood functions.

These approaches add evidence but do not replace careful scientific
reasoning.

# Which assumptions can be tested?

| Assumption | Can it be examined? | Can it be proven from the study data alone? |
|:---|:---|:---|
| Relevance | Yes. Estimate SNP–exposure associations, variance explained and instrument strength | It can be strongly supported in the analysed population |
| Independence | Partly. Examine measured confounders, ancestry structure, family designs and selection | No. Independence from every unmeasured factor cannot be proven |
| Exclusion restriction | Partly. Use biology, heterogeneity, pleiotropy-robust methods, colocalization and negative controls | No. A hidden alternative pathway may remain |

MR sensitivity analyses should be viewed as **assumption checks under
additional assumptions**, not as mechanical proof that all instruments
are valid.

# Assumptions belong to a specific question

A variant is not universally a valid or invalid instrument. Validity
depends on:

- The exposure definition.
- The outcome definition.
- The population.
- The life stage.
- The statistical model.
- The other variants included.

A variant may be a reasonable instrument for LDL-C when studying
coronary disease but not for another exposure or outcome if it has a
relevant alternative pathway.

The correct statement is therefore:

> This variant is being proposed as an instrument for this
> exposure–outcome question in this population under these assumptions.

# From associations to a causal estimate

For one genetic variant, the simplest MR estimate is the **Wald ratio**:

> Estimated causal effect = SNP–outcome association divided by
> SNP–exposure association

This is the same logic introduced earlier, written without a display
equation so it renders reliably on GitHub.

## Worked numerical example

Suppose the same effect allele has the following associations:

| Association | Estimate | Meaning |
|:---|---:|:---|
| Effect allele with LDL-C | +0.20 mmol/L | Each additional effect allele is associated with 0.20 mmol/L higher LDL-C |
| Effect allele with log odds of coronary disease | +0.08 | The same allele is associated with higher coronary-disease odds |

The ratio estimate is:

> 0.08 divided by 0.20 = 0.40

The value 0.40 is the estimated change in log odds of coronary disease
per 1 mmol/L genetically predicted increase in LDL-C.

Converting from the log-odds scale gives an odds ratio of approximately
1.49. In simple language, the analysis estimates about 49% higher odds
of coronary disease per 1 mmol/L genetically predicted higher LDL-C,
assuming the IV assumptions hold.

## Why allele alignment matters

Both associations must refer to the same effect allele. If the exposure
association is reported for G but the outcome association is reported
for A, one effect must be reoriented before calculating the ratio.

Incorrect alignment can reverse the apparent direction of the causal
estimate.

## What the calculation does not establish

The division itself is easy. The scientific difficulty is deciding
whether:

- The instrument is strong enough.
- The same allele was used in both datasets.
- The exposure and outcome samples are suitable.
- Population structure was addressed.
- Pleiotropic pathways are plausible.
- The exposure scale and outcome scale are interpreted correctly.

A numerically correct ratio can still be causally misleading if the
assumptions are implausible.

# How violations can change the result

| Problem | Assumption threatened | Possible consequence |
|:---|:---|:---|
| SNP barely predicts exposure | Relevance | Imprecision and weak-instrument bias |
| Instrument differs across ancestry groups with different outcome risks | Independence | Population-confounded estimate |
| Parental genotype changes family environment | Independence and possibly exclusion | Genetic nurture or dynastic bias |
| SNP affects outcome through a second biological pathway | Exclusion restriction | Horizontal-pleiotropy bias |
| Exposure and outcome signals are caused by different variants in LD | Exclusion restriction interpretation | False attribution to the exposure pathway |
| Effect alleles are misaligned | Data harmonization, not an IV assumption | Reversed or otherwise incorrect estimate |
| Exposure GWAS includes outcome-related selection | Independence or selection conditions | Collider or selection bias |

Bias does not always move in the same direction. A violation may
inflate, attenuate or reverse an estimate. Therefore, one cannot assume
that every problem merely makes the result closer to zero.

# A practical assumption-assessment workflow

Before trusting an MR result, work through the following sequence.

## Step 1: Define the causal question

State the exposure, outcome, population, exposure unit and intended
interpretation.

## Step 2: Justify instrument selection

Report the GWAS source, association threshold, linkage-disequilibrium
clumping, ancestry and biological rationale.

## Step 3: Examine relevance

Report instrument strength and variance explained where possible. Avoid
treating an arbitrary threshold as absolute proof.

## Step 4: Harmonize exposure and outcome data

Align effect alleles, check allele frequencies, treat palindromic
variants carefully and verify measurement units.

## Step 5: Investigate independence

Consider population structure, family effects, assortative mating,
selection and measured confounder associations.

## Step 6: Investigate exclusion restriction

Review variant biology, known trait associations, heterogeneity,
pleiotropy-robust estimates and relevant colocalization evidence.

## Step 7: Compare multiple methods

Use methods with different assumptions, such as inverse-variance
weighted MR, weighted median, MR-Egger and weighted mode, where
appropriate. Agreement can be reassuring, but correlated biases can make
several methods agree incorrectly.

## Step 8: Perform sensitivity analyses

Depending on the question, examine leave-one-out results, heterogeneity,
directional pleiotropy, influential variants, directionality and sample
overlap.

## Step 9: Use cautious language

Conclusions should reflect the strength of the evidence and remaining
uncertainty. Prefer wording such as “supports a causal effect” over
“proves causation.”

# Common misunderstandings

## “Genome-wide significance makes a SNP valid”

No. It supports relevance but does not establish independence or
exclusion restriction.

## “F greater than 10 proves that weak-instrument bias is absent”

No. Ten is a conventional warning threshold. Weakness is continuous and
must be interpreted with design, sample overlap and number of
instruments.

## “Any pleiotropy invalidates MR”

No. Vertical pleiotropy follows the causal exposure pathway and is
compatible with MR. Horizontal pleiotropy is the main concern.

## “MR-Egger proves that pleiotropy is absent”

No. MR-Egger relies on its own assumptions and can have low power,
especially with few or weak instruments.

## “No association with measured confounders proves independence”

No. The analysis may be underpowered, measurements may be incomplete and
unmeasured confounders may remain.

## “A valid instrument explains most of the exposure”

No. Genetic instruments often explain a small proportion of exposure
variation. Validity and explanatory power are related to different
questions.

## “The three assumptions are properties of a SNP alone”

No. They apply to a particular instrument–exposure–outcome relationship
in a defined setting.

# Knowledge check

1.  What is an instrumental variable?
2.  What are G, X, Y and U in an MR diagram?
3.  State the relevance assumption in plain language.
4.  Why can a weak instrument be problematic?
5.  Does an F statistic just above 10 guarantee a strong instrument?
6.  Name three processes that can threaten independence.
7.  What does exclusion restriction prohibit?
8.  What is the difference between vertical and horizontal pleiotropy?
9.  Can independence and exclusion restriction be proven completely from
    the study data?
10. Why must SNP–exposure and SNP–outcome effects use the same effect
    allele?
11. If the SNP–outcome association is 0.08 and the SNP–exposure
    association is 0.20, what is the ratio estimate?
12. Why can several sensitivity methods agree even when an MR result is
    biased?

<details>

<summary>

<strong>Show suggested answers</strong>
</summary>

1.  A variable used to isolate exposure variation that can support
    causal estimation under specific assumptions.
2.  G is the genetic instrument, X the exposure, Y the outcome and U the
    confounders.
3.  The genetic instrument must predict or be associated with the
    exposure.
4.  It can reduce power, increase imprecision and introduce
    weak-instrument bias.
5.  No. Ten is a rule of thumb, and instrument weakness is continuous.
6.  Examples include population stratification, assortative mating,
    dynastic effects and selection bias.
7.  It prohibits any pathway from the instrument to the outcome that
    bypasses the exposure.
8.  Vertical pleiotropy proceeds through the exposure pathway;
    horizontal pleiotropy creates a separate route to the outcome.
9.  No. They can be investigated and made more credible, but hidden
    pathways or unmeasured factors may remain.
10. Otherwise, the numerator and denominator describe opposite genetic
    directions and the estimate may be reversed.
11. The ratio estimate is 0.40.
12. Different methods can share biases or their additional assumptions
    can fail in similar ways.

</details>

# Key points to remember

- MR is an instrumental-variable method; genetic data alone do not
  guarantee causality.
- Relevance requires the instrument to be associated with the exposure.
- Weak instruments cause more than low power: they can also bias
  estimates.
- Independence requires the instrument to be unrelated to
  exposure–outcome confounders.
- Exclusion restriction allows the instrument to affect the outcome only
  through the exposure.
- Vertical pleiotropy is compatible with MR; horizontal pleiotropy can
  violate exclusion restriction.
- A strong association with the exposure does not prove the other
  assumptions.
- Independence and exclusion restriction cannot be completely proven
  from observed data.
- Instrument validity belongs to a specific exposure–outcome question
  and population.
- The ratio calculation is simple; defending the assumptions is the
  difficult scientific work.

# References

1.  Angrist, J. D., Imbens, G. W., & Rubin, D. B. (1996). Identification
    of causal effects using instrumental variables. *Journal of the
    American Statistical Association, 91*(434), 444–455.
    <https://doi.org/10.1080/01621459.1996.10476902>

2.  Davey Smith, G., & Ebrahim, S. (2003). “Mendelian randomization”:
    Can genetic epidemiology contribute to understanding environmental
    determinants of disease? *International Journal of Epidemiology,
    32*(1), 1–22. <https://doi.org/10.1093/ije/dyg070>

3.  Davey Smith, G., & Hemani, G. (2014). Mendelian randomization:
    Genetic anchors for causal inference in epidemiological studies.
    *Human Molecular Genetics, 23*(R1), R89–R98.
    <https://doi.org/10.1093/hmg/ddu328>

4.  Burgess, S., & Thompson, S. G. (2011). Avoiding bias from weak
    instruments in Mendelian randomization studies. *International
    Journal of Epidemiology, 40*(3), 755–764.
    <https://doi.org/10.1093/ije/dyr036>

5.  Pierce, B. L., Ahsan, H., & VanderWeele, T. J. (2011). Power and
    instrument strength requirements for Mendelian randomization studies
    using multiple genetic variants. *International Journal of
    Epidemiology, 40*(3), 740–752. <https://doi.org/10.1093/ije/dyq151>

6.  Bowden, J., Davey Smith, G., Haycock, P. C., & Burgess, S. (2016).
    Consistent estimation in Mendelian randomization with some invalid
    instruments using a weighted median estimator. *Genetic
    Epidemiology, 40*(4), 304–314. <https://doi.org/10.1002/gepi.21965>

7.  Burgess, S., Bowden, J., Fall, T., Ingelsson, E., & Thompson, S. G.
    (2017). Sensitivity analyses for robust causal inference from
    Mendelian randomization analyses with multiple genetic variants.
    *Epidemiology, 28*(1), 30–42.
    <https://doi.org/10.1097/EDE.0000000000000559>

8.  Davies, N. M., Holmes, M. V., & Davey Smith, G. (2018). Reading
    Mendelian randomisation studies: A guide, glossary, and checklist
    for clinicians. *BMJ, 362*, k601. <https://doi.org/10.1136/bmj.k601>

9.  Richmond, R. C., & Davey Smith, G. (2022). Mendelian randomization:
    Concepts and scope. *Cold Spring Harbor Perspectives in Medicine,
    12*(1), a040501. <https://doi.org/10.1101/cshperspect.a040501>

10. Sanderson, E., Glymour, M. M., Holmes, M. V., et al. (2022).
    Mendelian randomization. *Nature Reviews Methods Primers, 2*, 6.
    <https://doi.org/10.1038/s43586-021-00092-5>

11. de Leeuw, C., Savage, J., Bucur, I. G., & Heskes, T. (2022).
    Understanding the assumptions underlying Mendelian randomization.
    *European Journal of Human Genetics, 30*, 653–660.
    <https://doi.org/10.1038/s41431-022-01038-5>

12. Swerdlow, D. I., Kuchenbaecker, K. B., Shah, S., et al. (2016).
    Selecting instruments for Mendelian randomization in the wake of
    genome-wide association studies. *International Journal of
    Epidemiology, 45*(5), 1600–1616.
    <https://doi.org/10.1093/ije/dyw088>

13. Lawlor, D. A. (2016). Commentary: Two-sample Mendelian
    randomization: Opportunities and challenges. *International Journal
    of Epidemiology, 45*(3), 908–915.
    <https://doi.org/10.1093/ije/dyw127>

------------------------------------------------------------------------

**Previous chapter:** Randomized controlled trials, natural experiments
and Mendelian randomization  
**Next chapter:** Designing an MR study: from a causal question to an
analysis plan
