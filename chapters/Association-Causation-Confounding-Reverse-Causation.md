Chapter 2: Association, Causation, Confounding and Reverse Causation
================

# Why this chapter matters

Mendelian randomization is used to investigate **causal questions**.
Before learning how MR works, we must understand what makes causation
difficult to establish.

Suppose a study finds that people with higher levels of a biomarker
develop more heart disease. Several explanations are possible:

1.  The biomarker causes heart disease.
2.  Early heart disease changes the biomarker.
3.  Another factor changes both the biomarker and heart-disease risk.
4.  The relationship is produced by the way participants were selected.
5.  Measurement error or chance produced the result.

The statistical association alone cannot tell us which explanation is
correct.

> **Central lesson:** Data can show that two variables move together.
> Establishing why they move together requires additional assumptions,
> suitable study designs and subject-matter knowledge.

## Learning objectives

After completing this chapter, you should be able to:

1.  Explain association and causation in plain language.
2.  Distinguish correlation from the broader idea of association.
3.  Describe the counterfactual idea behind a causal effect.
4.  Explain confounding and reverse causation.
5.  Distinguish a confounder from a mediator and a collider.
6.  Demonstrate how confounding can change an observed result.
7.  Explain why statistical adjustment does not solve every causal
    problem.
8.  Describe why these problems motivate Mendelian randomization.

# Association, correlation and causation

These three terms are related but do not mean the same thing.

## Association

Two variables are **associated** when the distribution of one variable
differs according to the value of the other.

Examples include:

- People with higher blood pressure experience more strokes.
- A genetic variant is more frequent among people with a disease.
- Average protein levels differ between cases and controls.

Association is a broad term. It does not specify why the variables are
related.

## Correlation

**Correlation** usually describes the strength and direction of a
numerical relationship between two variables.

For example, height and weight may be positively correlated: taller
people tend, on average, to weigh more. A correlation coefficient
summarizes this pattern, but it does not demonstrate that changing
height would directly change weight.

Therefore:

> Correlation is one way of measuring association, but not every
> association is expressed as a correlation.

## Causation

An exposure has a **causal effect** when changing that exposure would
change the outcome under an appropriate comparison.

For example, saying that LDL cholesterol causally affects coronary heart
disease means more than observing that LDL-C and disease occur together.
It means that changing LDL-C through a suitable intervention would be
expected to change coronary heart-disease risk, although the exact
effect may depend on the mechanism, timing and duration of that change.

# The counterfactual idea: “What would have happened otherwise?”

Causal reasoning involves comparing two possibilities:

- What happens when a person experiences the exposure.
- What would have happened to the same person, at the same time, if the
  exposure had been different.

The second possibility is called a **counterfactual outcome** because it
describes an alternative situation that did not actually occur.

Consider one person who smokes for 20 years and later develops lung
cancer. We observe the outcome under smoking, but we cannot
simultaneously observe what would have happened to that same person
during the same 20 years without smoking.

This is the fundamental difficulty of causal inference: for one
individual, we cannot observe both possible outcomes at the same time.

Researchers therefore compare groups of people. The challenge is making
those groups sufficiently comparable that the outcome difference can
reasonably be attributed to the exposure rather than to other
differences.

# Why an observed association may appear

Figure 1 shows four different structures that can produce relationships
in data. An arrow means that one variable influences another. The
diagrams do not prove the relationships; they make the assumed causal
explanation visible.

<div class="figure" style="text-align: center">

<img src="Association-Causation-Confounding-Reverse-Causation_files/figure-gfm/association-structures-1.png" alt="Figure 1. Four structures relevant to causal interpretation. X is the exposure, Y is the outcome, U is a common cause and S is a selection variable. Conditioning on the collider S can create an association between X and Y even when neither causes the other."  />
<p class="caption">

Figure 1. Four structures relevant to causal interpretation. X is the
exposure, Y is the outcome, U is a common cause and S is a selection
variable. Conditioning on the collider S can create an association
between X and Y even when neither causes the other.
</p>

</div>

The four structures have very different interpretations:

| Structure | Causal explanation | What an observed association could mean |
|:---|:---|:---|
| Direct causation | X influences Y | Changing X may change Y |
| Reverse causation | Y influences X | The assumed direction may be wrong |
| Confounding | U influences both X and Y | Some or all of the X–Y association may be due to U |
| Collider/selection | X and Y both influence selection S | Restricting or adjusting for S may create a misleading X–Y association |

# Confounding

A **confounder** is a common cause, or a suitable proxy for common
causes, of the exposure and outcome. It creates a pathway that mixes the
exposure’s possible causal effect with the influence of another
variable.

## A simple example

Suppose researchers observe that people who drink more coffee have more
heart disease. Smoking might be a confounder because:

- Smoking patterns may differ between higher- and lower-coffee groups.
- Smoking increases heart-disease risk.

The coffee groups may therefore differ in heart disease even if coffee
has no causal effect in the constructed example.

## Numerical demonstration: how confounding changes a result

The following imaginary dataset contains 200 people. It was deliberately
constructed so that coffee has **no effect** within either smoking
group.

| Coffee group | Smoking group | Participants | Heart-disease cases | Disease risk |
|:-------------|:--------------|-------------:|--------------------:|-------------:|
| Higher       | Smokers       |           80 |                  16 |          20% |
| Higher       | Non-smokers   |           20 |                   1 |           5% |
| Lower        | Smokers       |           20 |                   4 |          20% |
| Lower        | Non-smokers   |           80 |                   4 |           5% |

Constructed data demonstrating confounding by smoking.

Within each smoking group:

- Among smokers, disease risk is 20% in both coffee groups.
- Among non-smokers, disease risk is 5% in both coffee groups.

Coffee therefore has no association with disease after comparing people
with the same smoking status.

However, when smoking status is ignored:

- Higher-coffee group: 17 cases among 100 people = **17% risk**.
- Lower-coffee group: 8 cases among 100 people = **8% risk**.

The crude analysis makes higher coffee consumption look harmful because
the higher-coffee group contains many more smokers.

<div class="figure" style="text-align: center">

<img src="Association-Causation-Confounding-Reverse-Causation_files/figure-gfm/confounding-result-1.png" alt="Figure 2. Confounding can change an apparent result. In the combined data, the higher-coffee group appears to have greater disease risk. Within smokers and non-smokers separately, the two coffee groups have identical risks."  />
<p class="caption">

Figure 2. Confounding can change an apparent result. In the combined
data, the higher-coffee group appears to have greater disease risk.
Within smokers and non-smokers separately, the two coffee groups have
identical risks.
</p>

</div>

This example demonstrates that confounding can:

- Create an association when no causal effect exists.
- Make a true effect appear larger.
- Make a true effect appear smaller.
- Occasionally make an effect appear to operate in the opposite
  direction.

> **Important:** These coffee data are fictional and were created for
> teaching. They do not represent a claim about the causal effect of
> coffee.

# Confounder, mediator and collider are different

Researchers sometimes adjust for every available variable. This can be
inappropriate because variables have different causal roles.

## Confounder

A confounder is present before, or otherwise outside, the causal pathway
from exposure to outcome and influences both.

Example:

> Smoking may confound an observational relationship between coffee
> consumption and heart disease.

Appropriate control of a confounder can reduce bias.

## Mediator

A **mediator** lies on the causal pathway from exposure to outcome.

Example:

> High sodium intake → increased blood pressure → stroke

Here, blood pressure may mediate part of the effect of sodium intake on
stroke. If the research question concerns the **total effect** of
sodium, adjusting for blood pressure may remove part of the effect we
are trying to estimate.

## Collider

A **collider** is a common consequence of two variables.

Example:

> Disease severity → hospitalization ← access to health care

Hospitalization is influenced by both disease severity and access to
care. Studying only hospitalized people can create an association
between these causes, even if they were unrelated in the source
population.

This is why a variable should not be selected for adjustment merely
because it is statistically associated with the exposure or outcome. Its
causal role matters.

| Variable | Basic structure | Should it routinely be adjusted for? |
|:---|:---|:---|
| Confounder | U → X and U → Y | Often yes, when adjustment is appropriate and measurement is adequate |
| Mediator | X → M → Y | Not when estimating the total effect of X on Y |
| Collider | X → C ← Y | Usually no; adjustment may introduce collider bias |

# Reverse causation

**Reverse causation** occurs when the outcome influences the measured
exposure, although the study is interpreted as if the exposure
influenced the outcome.

## Example 1: physical activity and disease

An observational study may find that people with heart disease exercise
less. There are at least two possible directions:

- Low physical activity may increase disease risk.
- Early or undiagnosed disease may reduce a person’s ability to
  exercise.

Both directions may operate simultaneously.

## Example 2: biomarkers measured near diagnosis

A biomarker may differ between patients and healthy controls because the
disease changes inflammation, metabolism, appetite or medication use.
The altered biomarker could be:

- A cause of disease.
- A consequence of disease.
- A marker of another disease process.
- A combination of these.

Measuring the biomarker before diagnosis can reduce some concerns, but
slowly developing preclinical disease may already be present.

## Example 3: body weight and chronic illness

Low body weight may appear to predict mortality. However, an undiagnosed
chronic illness may cause both weight loss and later mortality. The
illness begins before its formal diagnosis, so simply excluding people
already diagnosed may not eliminate the problem.

# Other reasons an association can be misleading

## Selection bias

Selection bias occurs when inclusion in a study or analysis depends on
factors related to the exposure and outcome.

Examples include:

- Studying only hospitalized patients.
- Analysing only people who survived long enough to enter a study.
- Participation in a biobank being related to health and socioeconomic
  factors.
- Restricting an analysis to a group defined by a consequence of the
  exposure.

## Measurement error

Diet, physical activity, alcohol intake and smoking are difficult to
measure perfectly. A single questionnaire may not represent long-term
exposure. Laboratory assays can also contain technical variation.

Measurement error can weaken, exaggerate or otherwise distort an
association, depending on how the error occurs.

## Chance

Samples contain random variation. A small P value measures compatibility
with a statistical null model under specified assumptions; it does not
confirm a causal explanation.

## Model and analysis decisions

Different transformations, exclusions, covariates, outcome definitions
and statistical models can change results. These decisions should be
scientifically justified and, where possible, prespecified.

# Can conventional statistical adjustment solve confounding?

Regression models can adjust for measured variables, but adjustment has
limitations.

## Unmeasured confounding

A study cannot adjust for a factor that was not measured or recognized.

## Poorly measured confounding

Recording smoking as only “yes” or “no” may not adequately represent
duration and intensity. Some residual confounding may remain after
adjustment.

## Incorrect adjustment

Adjusting for a mediator can remove part of the causal effect. Adjusting
for a collider can introduce bias. Adding more variables is therefore
not automatically better.

## Model dependence

The adjusted estimate depends on how variables and relationships were
represented in the model. Incorrect functional forms, interactions or
time ordering may produce misleading results.

> **Practical rule:** Covariates should be chosen using biological
> knowledge, temporal ordering and an explicit causal model—not only
> automated variable selection or statistical significance.

# How these problems affect study results

| Problem | Possible change in the estimate | Possible mistaken conclusion |
|:---|:---|:---|
| Positive confounding | Estimate moves away from no effect | A harmless exposure appears harmful or beneficial |
| Negative confounding | Estimate moves toward or across no effect | A genuine causal effect appears weak, absent or reversed |
| Reverse causation | Direction is misidentified | A disease consequence is described as a cause |
| Collider bias | A new association is created after selection or adjustment | Two unrelated variables appear connected |
| Measurement error | Estimate and precision are distorted | A causal effect appears weaker or stronger than it is |
| Limited sample size | Estimate is unstable | A chance finding is overinterpreted |

The direction and size of bias cannot always be predicted from the final
result alone.

# Where Mendelian randomization enters

MR attempts to address some problems of ordinary observational research
by using inherited genetic variants as instruments for an exposure.

This can help because:

- Genetic variants are established before disease onset.
- Later disease generally cannot change inherited genotype.
- Genotype is not usually determined by later behaviour, medication or
  socioeconomic circumstances.

However, MR is not automatically free from confounding. Genetic
associations can still be affected by:

- Population stratification.
- Assortative mating.
- Family or dynastic effects.
- Linkage disequilibrium.
- Horizontal pleiotropy.
- Selection into the analysed sample.

The purpose of MR is therefore not to declare that “genes prove
causation.” Its purpose is to use a different design with different
sources of bias. When several methods with different weaknesses reach
similar conclusions, causal interpretation becomes more convincing. This
is called **triangulation**.

# Worked reasoning exercise

Consider the observation:

> People with higher circulating inflammatory protein levels have more
> coronary heart disease.

Before interpreting this causally, ask:

1.  **Temporality:** Were protein levels measured before disease
    developed?
2.  **Confounding:** Could smoking, obesity, infection or socioeconomic
    conditions influence both protein levels and disease?
3.  **Reverse causation:** Could early vascular disease increase
    inflammation?
4.  **Measurement:** Does one blood measurement represent long-term
    protein levels?
5.  **Selection:** Who entered the study, and could participation depend
    on health?
6.  **Intervention meaning:** Would directly lowering the protein
    reproduce the effect implied by the association?
7.  **Other evidence:** Do MR, randomized trials, experimental studies
    and biological findings support the same explanation?

This reasoning should occur before selecting a statistical method.

# Common misunderstandings

## “The association is strong, so it must be causal”

A strong association can be confounded, selected or produced by reverse
causation. Strength alone does not establish causality.

## “The exposure was measured before diagnosis, so reverse causation is impossible”

Preclinical disease may begin years before formal diagnosis and may
already influence the exposure.

## “We adjusted for many covariates, so confounding has been removed”

Unmeasured and poorly measured confounding can remain. Inappropriate
adjustment can also introduce bias.

## “The P value is extremely small, so the causal conclusion is certain”

A P value does not test whether confounding, reverse causation or
selection bias is absent.

## “MR removes all observational bias”

MR changes the design and sources of bias. It does not eliminate the
need for assumptions, diagnostics and careful interpretation.

# Knowledge check

1.  What is the difference between association and causation?
2.  What is a counterfactual outcome?
3.  In the constructed coffee example, why did the crude analysis look
    harmful?
4.  How does a mediator differ from a confounder?
5.  Why can adjusting for a collider create bias?
6.  Give one biomedical example of reverse causation.
7.  Why can reverse causation remain even when exposure is measured
    before diagnosis?
8.  Does adjusting for more variables always improve causal estimation?
9.  Which biases can still affect an MR study?
10. What does triangulation mean?

<details>

<summary>

<strong>Show suggested answers</strong>
</summary>

1.  Association means two variables are related in observed data.
    Causation means changing one would change the other under an
    appropriate comparison.
2.  It is the outcome that would have occurred under an alternative
    exposure condition that was not actually observed for that person.
3.  The higher-coffee group contained a larger proportion of smokers,
    and smokers had greater disease risk.
4.  A confounder influences both exposure and outcome; a mediator lies
    on the causal pathway from exposure to outcome.
5.  A collider is influenced by two variables. Restricting or adjusting
    for it can make its causes statistically associated.
6.  Early heart disease may reduce physical activity, making low
    activity appear to precede or cause the disease.
7.  Undiagnosed or preclinical disease may already have altered the
    exposure before formal diagnosis.
8.  No. Adjustment for mediators or colliders may introduce bias or
    change the causal effect being estimated.
9.  Examples include population stratification, assortative mating,
    dynastic effects, pleiotropy, linkage disequilibrium and selection
    bias.
10. It means combining evidence from approaches with different
    assumptions and sources of bias.

</details>

# Key points to remember

- Association describes a pattern in observed data; causation asks what
  would happen if the exposure changed.
- Counterfactual outcomes cannot both be observed for the same person at
  the same time.
- Confounding can create, hide, enlarge, reduce or reverse an observed
  relationship.
- Reverse causation occurs when the outcome influences the measured
  exposure.
- Confounders, mediators and colliders have different causal roles and
  should not be treated identically.
- Statistical adjustment cannot correct unmeasured factors or guarantee
  a causal interpretation.
- MR addresses some limitations of conventional observational studies
  but introduces its own assumptions and potential biases.
- Causal conclusions are strongest when supported by multiple
  complementary sources of evidence.

# References

1.  Hernán, M. A., & Robins, J. M. (2020). *Causal Inference: What If*.
    Chapman & Hall/CRC. Freely available from
    <https://miguelhernan.org/whatifbook>

2.  Greenland, S., Pearl, J., & Robins, J. M. (1999). Causal diagrams
    for epidemiologic research. *Epidemiology, 10*(1), 37–48.
    <https://doi.org/10.1097/00001648-199901000-00008>

3.  VanderWeele, T. J. (2019). Principles of confounder selection.
    *European Journal of Epidemiology, 34*(3), 211–219.
    <https://doi.org/10.1007/s10654-019-00494-6>

4.  Schisterman, E. F., Cole, S. R., & Platt, R. W. (2009).
    Overadjustment bias and unnecessary adjustment in epidemiologic
    studies. *Epidemiologic Reviews, 31*(1), 163–175.
    <https://doi.org/10.1093/epirev/mxp006>

5.  Cole, S. R., Platt, R. W., Schisterman, E. F., et al. (2010).
    Illustrating bias due to conditioning on a collider. *International
    Journal of Epidemiology, 39*(2), 417–420.
    <https://doi.org/10.1093/ije/dyp334>

6.  Lawlor, D. A., Tilling, K., & Davey Smith, G. (2016). Triangulation
    in aetiological epidemiology. *International Journal of
    Epidemiology, 45*(6), 1866–1886.
    <https://doi.org/10.1093/ije/dyw314>

7.  Munafò, M. R., & Davey Smith, G. (2018). Robust research needs many
    lines of evidence. *Nature, 553*(7689), 399–401.
    <https://doi.org/10.1038/d41586-018-01023-3>

8.  Davey Smith, G., & Ebrahim, S. (2003). “Mendelian randomization”:
    Can genetic epidemiology contribute to understanding environmental
    determinants of disease? *International Journal of Epidemiology,
    32*(1), 1–22. <https://doi.org/10.1093/ije/dyg070>

9.  Sanderson, E., Glymour, M. M., Holmes, M. V., et al. (2022).
    Mendelian randomization. *Nature Reviews Methods Primers, 2*, 6.
    <https://doi.org/10.1038/s43586-021-00092-5>

------------------------------------------------------------------------

**Previous chapter:** Introduction to Mendelian Randomization  
**Next chapter:** Mendelian inheritance and natural genetic variation
