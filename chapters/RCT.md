Chapter 4: Randomized Controlled Trials, Natural Experiments and
Mendelian Randomization
================

# Why compare these study designs?

Suppose people with lower LDL cholesterol develop less coronary heart
disease. This observation is important, but it does not by itself prove
that lowering LDL will prevent disease.

People with lower LDL may also differ in age, diet, medication use,
healthcare access or many other characteristics. These additional
differences can distort the observed association.

Researchers therefore use designs that create, or take advantage of, a
source of variation that is less connected to these confounders:

1.  A **randomized controlled trial (RCT)** assigns an intervention by a
    random process.
2.  A **natural experiment** uses an external event or rule that changes
    exposure for some people but not others.
3.  **Mendelian randomization (MR)** uses inherited genetic variants
    related to an exposure.

All three can strengthen causal reasoning. However, they answer
different versions of a question and rely on different assumptions.

## Learning objectives

After completing this chapter, you should be able to:

1.  Explain why random assignment helps control confounding.
2.  Describe the main components of an RCT.
3.  Explain what a natural experiment is.
4.  Describe why MR is sometimes called a natural experiment.
5.  Compare the exposure contrasts created by RCTs and MR.
6.  Explain intention-to-treat and per-protocol effects in simple
    language.
7.  Recognize why RCT and MR estimates may have different magnitudes.
8.  Use triangulation to combine evidence from different designs.

# The counterfactual problem

A causal question compares two possible situations for the same person:

- What would happen if the person received an intervention?
- What would happen at the same time if that same person did not receive
  it?

Only one situation can actually occur. We cannot observe both outcomes
for the same person at the same time. This is the **counterfactual
problem**.

Research designs solve this problem by finding a comparison group that
can represent the missing alternative. The credibility of a causal
conclusion depends heavily on how that comparison group was formed.

# Randomized controlled trials

In an RCT, eligible participants are assigned by chance to two or more
groups. A simple two-group trial may compare:

- **Intervention group:** receives the treatment being evaluated.
- **Control group:** receives placebo, usual care or another treatment.

If the sample is sufficiently large and randomization is implemented
correctly, known and unknown baseline characteristics should be balanced
**on average** between the groups.

Randomization does not make every participant identical. It makes group
assignment independent of participants’ baseline characteristics in
expectation.

<div class="figure" style="text-align: center">

<img src="RCT_files/figure-gfm/design-comparison-figure-1.png" alt="Figure 1. Three sources of exposure variation. An RCT uses investigator-controlled random assignment. A natural experiment uses an external event or rule. MR uses inherited genetic variation associated with an exposure. Each design requires its own validity assumptions."  />
<p class="caption">

Figure 1. Three sources of exposure variation. An RCT uses
investigator-controlled random assignment. A natural experiment uses an
external event or rule. MR uses inherited genetic variation associated
with an exposure. Each design requires its own validity assumptions.
</p>

</div>

## Why randomization reduces confounding

Imagine that age affects both treatment choice and disease risk. In an
ordinary observational study, treated people might be older than
untreated people. Their higher disease risk could then be caused partly
by age rather than treatment.

In an RCT, the randomization process does not use age to assign
treatment. Age should therefore be similarly distributed between groups
on average, along with measured and unmeasured baseline factors.

Any systematic difference in outcomes after assignment can then be
attributed more credibly to the assigned intervention, subject to
problems such as loss to follow-up, non-adherence and missing data.

## Randomization balances groups on average

A common misunderstanding is that randomization guarantees perfect
balance. It does not. Chance imbalances can occur, especially in small
trials.

The correct idea is:

> Before randomization, every eligible participant has a known
> probability of entering each group, and baseline characteristics
> cannot systematically determine assignment.

Researchers should report baseline characteristics, but tests of
baseline statistical significance are generally not needed to prove that
a properly implemented randomization was random.

# Essential components of an RCT

## Eligibility criteria

These rules define who can join the trial. Strict criteria can improve
safety and create a clear study population, but may reduce
generalizability to patients seen in routine practice.

## Allocation sequence

The sequence determines the assigned group. It should be generated using
a genuine random process.

## Allocation concealment

The next assignment should not be predictable before a participant
enters the trial. Concealment prevents recruiters from consciously or
unconsciously influencing enrolment.

## Blinding

Participants, clinicians, outcome assessors or analysts may be kept
unaware of treatment assignment. Blinding can reduce differences in
behaviour, care, outcome assessment and analysis.

Blinding and allocation concealment are not the same:

| Concept | When it operates | Main problem addressed |
|:---|:---|:---|
| Allocation concealment | Before and during enrolment | Manipulation or prediction of assignment |
| Blinding | After assignment | Differential behaviour, care or outcome assessment |

## Follow-up and outcome measurement

Groups should be followed in comparable ways, and outcomes should be
defined before analysis. If many participants are lost differently
between groups, the benefit of initial randomization can be weakened.

# Intention-to-treat and treatment received

Random assignment does not guarantee that everyone follows the assigned
treatment.

## Intention-to-treat analysis

An **intention-to-treat (ITT)** analysis compares participants according
to their original assignment, regardless of whether they fully followed
treatment.

It answers approximately:

> What is the effect of being assigned this treatment strategy under the
> conditions of the trial?

ITT preserves the protection created by randomization.

## Per-protocol analysis

A **per-protocol** analysis attempts to compare participants who
followed the protocol sufficiently well.

It asks a different question:

> What might the treatment effect be among people who adhere to the
> protocol?

However, adherence is not randomly assigned. People who adhere may
differ in health, motivation or behaviour. A simple comparison based
only on treatment received can therefore reintroduce confounding.
Specialized causal methods are often required.

# Strengths and limitations of RCTs

## Main strengths

- Random assignment can balance measured and unmeasured baseline
  confounders.
- The intervention, dose and comparison group can be clearly defined.
- Outcomes and follow-up can be planned in advance.
- An RCT can directly evaluate benefits and harms of a specific
  intervention.

## Important limitations

- Some interventions are unethical to assign, such as smoking or severe
  obesity.
- Trials can be expensive and slow.
- Rare outcomes may require very large samples.
- Follow-up may be too short for diseases that develop over decades.
- Participants may not represent the broader population.
- Non-adherence, treatment switching and loss to follow-up can dilute or
  bias results.
- An RCT usually evaluates a particular treatment, dose, population and
  follow-up period—not every possible way of changing the exposure.

# Natural experiments

A **natural experiment** occurs when an external process changes
exposure for some people but not others in a way that resembles random
or as-if-random assignment.

Possible sources include:

- A new law introduced in one region but not another.
- An eligibility threshold based on date of birth or a test score.
- A sudden policy change.
- Geographic variation in access caused by an external rule.
- A lottery or administrative allocation system.

The researcher does not control the event. Instead, the researcher
studies the groups created by it.

## Example: a smoking-ban policy

Suppose one region introduces a workplace smoking ban while a comparable
region does not. Researchers may compare changes in respiratory or
cardiovascular outcomes before and after the policy.

The causal conclusion depends on whether other changes occurred at the
same time, whether the comparison region was suitable and whether people
changed behaviour or moved between regions.

Therefore, a natural experiment is not automatically valid simply
because the event occurred outside the researcher’s control.

# Is MR a natural experiment?

MR is often described as a natural experiment because genetic
inheritance creates variation that was not assigned by the researcher.

The analogy is useful:

| RCT element | MR analogue |
|:---|:---|
| Random treatment assignment | Inheritance of exposure-associated allele(s) |
| Assigned treatment | Genetically influenced difference in exposure |
| Treatment group versus control group | More versus fewer exposure-increasing alleles |
| Difference in outcome | Genetic association with the outcome |

But the analogy has limits. In MR:

- The researcher does not choose the genetic contrast.
- A variant may affect several biological pathways.
- Ancestry and family processes can be associated with genotype.
- The exposure difference may begin before birth and persist across
  life.
- The genetic effect on exposure is often very small.
- The estimate usually concerns the exposure, not a named drug.

MR should therefore be regarded as an instrumental-variable design based
on genetic variation—not as a literal clinical trial performed by
nature.

# The three core MR assumptions

For a genetic variant to support a causal interpretation, three
assumptions are required.

## 1. Relevance

The genetic variant must be associated with the exposure.

**Simple meaning:** the instrument must actually move, predict or proxy
the exposure.

## 2. Independence

The genetic variant should not be associated with confounders of the
exposure–outcome relationship.

**Simple meaning:** the genetic groups should not differ systematically
in another cause of the outcome.

## 3. Exclusion restriction

The variant should affect the outcome only through the exposure being
studied, not through a separate pathway.

**Simple meaning:** there should be no valid side road from the
instrument to the outcome that bypasses the exposure.

These assumptions cannot all be proven directly from the data. They must
be defended using biological knowledge, study design, instrument
selection and sensitivity analyses.

# Why RCT and MR estimates may differ

An RCT and an MR study may investigate the same exposure and outcome but
still estimate different quantities.

<div class="figure" style="text-align: center">

<img src="RCT_files/figure-gfm/exposure-timeline-figure-1.png" alt="Figure 2. Simplified exposure timing. A genetic influence may operate across much of life, whereas a clinical trial usually changes an exposure later and for a shorter period. Different exposure durations can produce different effect magnitudes even when both findings support causality."  />
<p class="caption">

Figure 2. Simplified exposure timing. A genetic influence may operate
across much of life, whereas a clinical trial usually changes an
exposure later and for a shorter period. Different exposure durations
can produce different effect magnitudes even when both findings support
causality.
</p>

</div>

## Timing and duration

Genetic variants may influence an exposure from early life. A trial
might lower the same exposure for only three to five years in later
adulthood.

For cumulative exposures such as LDL-C, a longer exposure difference can
produce a larger difference in disease risk.

## Biological mechanism

An MR instrument may alter the exposure through one biological pathway,
while a drug acts through another. If either pathway has additional
effects, the estimates may differ.

## Population

MR may use a broad population sample, whereas an RCT may enrol patients
with a particular disease stage, age range or risk profile.

## Treatment adherence

Genetic inheritance is fixed, but the exposure associated with genotype
is not perfectly constant. In trials, participants may stop treatment or
switch groups, reducing the observed ITT contrast.

## Scale of the estimate

MR results are commonly scaled to a one-unit genetically predicted
difference in exposure. Trial results compare assigned treatment
strategies. These are not automatically interchangeable numbers.

## Non-linearity and critical periods

A one-unit exposure change may not have the same effect at every
starting level or age. A harmful exposure may also matter especially
during a particular developmental period. Standard MR often estimates an
average lifetime-related effect and may not identify these details.

# Real-life example: LDL cholesterol and coronary disease

LDL-C provides a useful example because evidence comes from several
independent designs.

## Observational evidence

People with higher LDL-C tend to have more atherosclerotic
cardiovascular disease. This establishes association, but observational
evidence alone remains vulnerable to confounding and reverse causation.

## Genetic evidence

Variants in several genes influence LDL-related biology. MR studies show
that variants associated with lower LDL-C are also associated with lower
coronary disease risk.

Because the genetic exposure difference may operate for decades, the
risk difference per unit lower LDL-C can appear larger than in a short
trial.

## Randomized-trial evidence

Trials of statins and other LDL-lowering therapies show that
interventions that lower LDL-C reduce cardiovascular events.

## Combined interpretation

These findings do not mean that an MR estimate is a direct prediction of
the benefit of starting a particular drug today. Instead, the
consistency across epidemiology, genetics, biology and clinical trials
provides strong evidence that LDL plays a causal and cumulative role in
atherosclerotic disease.

<div class="figure" style="text-align: center">

<img src="RCT_files/figure-gfm/triangulation-figure-1.png" alt="Figure 3. Evidence triangulation for LDL-C and coronary disease. Each design has different strengths and possible biases. Agreement across independent approaches strengthens the causal conclusion more than reliance on a single study."  />
<p class="caption">

Figure 3. Evidence triangulation for LDL-C and coronary disease. Each
design has different strengths and possible biases. Agreement across
independent approaches strengthens the causal conclusion more than
reliance on a single study.
</p>

</div>

# Triangulation: do not ask one design to do everything

**Triangulation** means examining the same causal question using methods
with different sources of bias.

For example:

- Observational studies can describe disease patterns in real
  populations.
- MR can test whether genetically influenced exposure differences are
  related to outcomes.
- RCTs can test a specific intervention over a defined period.
- Laboratory studies can clarify biological mechanisms.

Agreement is most informative when the likely biases are different.
Repeating several studies with the same weakness does not provide the
same protection.

Disagreement is also useful. It may reveal differences in exposure
timing, intervention mechanism, population, outcome definition,
non-linearity or bias.

# How study design affects the result

| Feature | Observational study | RCT | Mendelian randomization |
|:---|:---|:---|:---|
| Source of exposure difference | Behaviour, environment, disease or treatment choice | Investigator-assigned intervention | Inherited genetic variation |
| Main causal advantage | Large, realistic population data | Random assignment of intervention | Reduced susceptibility to conventional confounding and reverse causation |
| Typical time window | Measured follow-up period | Usually months to years | Often reflects long-term or lifelong genetic influence |
| Main estimate | Association after modelling | Effect of assignment or protocol-defined intervention | Effect per genetically predicted exposure difference under assumptions |
| Major threats | Confounding, reverse causation, selection | Non-adherence, missingness, short follow-up, limited generalizability | Weak instruments, pleiotropy, population structure, selection |
| Best interpretation | What is associated with what? | What happens if this intervention is assigned here? | Does genetically proxied exposure influence the outcome? |

The label “causal” should never be based only on the name of the design.
It depends on whether the relevant assumptions are credible in the
actual study.

# Worked reasoning example

Imagine three studies of body mass index (BMI) and type 2 diabetes:

1.  A cohort finds that people with higher BMI have more diabetes.
2.  An MR study finds that genetic liability to higher BMI increases
    diabetes risk.
3.  A weight-loss trial finds that an intervention reduces body weight
    and improves glucose-related outcomes over two years.

These studies are complementary, but their numerical estimates need not
match.

Ask:

- Did the cohort adequately address confounding and reverse causation?
- Do the genetic variants satisfy the MR assumptions?
- Does genetic liability represent body size across the whole life
  course?
- What exact intervention did the trial assign?
- How much weight changed, for how long and in which population?
- Was diabetes itself measured, or only an intermediate marker such as
  glucose?

The defensible conclusion comes from understanding the target of each
design, not from choosing whichever estimate is largest or most
statistically significant.

# Common misunderstandings

## “An RCT removes every possible bias”

No. Randomization protects against baseline confounding, but poor
allocation, missing outcomes, non-adherence, measurement error and
selective reporting can still threaten validity.

## “A natural experiment is automatically random”

No. Researchers must show that exposure allocation was plausibly
independent of other causes of the outcome.

## “MR is exactly the same as an RCT”

No. Both use a source of variation intended to be independent of
confounders, but genetic variants are not assigned treatments and MR
relies on additional genetic assumptions.

## “A larger MR effect means an RCT is wrong”

No. MR may represent a longer exposure period. The two studies may be
estimating different causal quantities.

## “A non-significant trial proves that the exposure is not causal”

No. The trial may have insufficient power, a short duration, weak
exposure change, poor adherence or an intervention that affects more
than the intended target.

## “If MR supports causality, the treatment will definitely work”

No. Target validation and treatment validation are different. A drug
must reach the relevant tissue, change the target sufficiently and avoid
harmful off-target effects.

# Knowledge check

1.  What is the counterfactual problem?
2.  Why does random assignment reduce confounding?
3.  Does randomization guarantee identical baseline groups?
4.  What is the difference between allocation concealment and blinding?
5.  Why does intention-to-treat analysis preserve randomization?
6.  What makes an event a useful natural experiment?
7.  In what sense is MR similar to an RCT?
8.  Name the three core MR assumptions.
9.  Give two reasons why MR and RCT estimates may differ.
10. What does triangulation mean?

<details>

<summary>

<strong>Show suggested answers</strong>
</summary>

1.  We cannot observe the same person’s outcome both with and without an
    exposure at the same time.
2.  Assignment is not determined by baseline causes of the outcome, so
    these factors should balance between groups on average.
3.  No. Chance imbalances can occur, particularly in small trials.
4.  Concealment prevents foreknowledge of assignment before enrolment;
    blinding limits knowledge of assignment after allocation.
5.  It compares people in their originally randomized groups rather than
    regrouping them using post-randomization behaviour.
6.  The external event or rule must create a credible exposure contrast
    that is not explained by other causes of the outcome.
7.  Both use a source of exposure variation intended to be independent
    of conventional confounders.
8.  Relevance, independence and exclusion restriction.
9.  Timing, duration, biological mechanism, population, adherence,
    exposure scale and non-linearity are possible reasons.
10. It means combining evidence from methods with different strengths
    and sources of bias.

</details>

# Key points to remember

- Causal inference requires a credible comparison for the unobserved
  counterfactual outcome.
- RCTs create exposure variation through investigator-controlled random
  assignment.
- Natural experiments use external rules or events that may approximate
  random assignment.
- MR uses inherited genetic variation as an instrument for an exposure.
- Randomization balances confounders on average; it does not make
  individuals identical.
- Intention-to-treat analysis preserves the original randomized
  comparison.
- MR is analogous to an RCT, but it is not a clinical trial conducted by
  nature.
- MR and RCT estimates may differ because they represent different
  timing, duration, mechanisms and populations.
- A genetic result supporting a causal target does not guarantee that
  every drug affecting that target will be effective or safe.
- Evidence is strongest when independent designs with different biases
  reach compatible conclusions.

# References

1.  Fisher, R. A. (1935). *The Design of Experiments*. Edinburgh: Oliver
    and Boyd.

2.  Sibbald, B., & Roland, M. (1998). Understanding controlled trials:
    Why are randomised controlled trials important? *BMJ,
    316*(7126), 201. <https://doi.org/10.1136/bmj.316.7126.201>

3.  Schulz, K. F., Altman, D. G., & Moher, D. (2010). CONSORT 2010
    statement: Updated guidelines for reporting parallel group
    randomised trials. *BMJ, 340*, c332.
    <https://doi.org/10.1136/bmj.c332>

4.  Hernán, M. A., & Robins, J. M. (2020). *Causal Inference: What If*.
    Boca Raton: Chapman & Hall/CRC.
    <https://www.hsph.harvard.edu/miguel-hernan/causal-inference-book/>

5.  Davey Smith, G., & Ebrahim, S. (2003). “Mendelian randomization”:
    Can genetic epidemiology contribute to understanding environmental
    determinants of disease? *International Journal of Epidemiology,
    32*(1), 1–22. <https://doi.org/10.1093/ije/dyg070>

6.  Davey Smith, G., & Hemani, G. (2014). Mendelian randomization:
    Genetic anchors for causal inference in epidemiological studies.
    *Human Molecular Genetics, 23*(R1), R89–R98.
    <https://doi.org/10.1093/hmg/ddu328>

7.  Richmond, R. C., & Davey Smith, G. (2022). Mendelian randomization:
    Concepts and scope. *Cold Spring Harbor Perspectives in Medicine,
    12*(1), a040501. <https://doi.org/10.1101/cshperspect.a040501>

8.  Sanderson, E., Glymour, M. M., Holmes, M. V., et al. (2022).
    Mendelian randomization. *Nature Reviews Methods Primers, 2*, 6.
    <https://doi.org/10.1038/s43586-021-00092-5>

9.  Ference, B. A., Ginsberg, H. N., Graham, I., et al. (2017).
    Low-density lipoproteins cause atherosclerotic cardiovascular
    disease. 1. Evidence from genetic, epidemiologic, and clinical
    studies. *European Heart Journal, 38*(32), 2459–2472.
    <https://doi.org/10.1093/eurheartj/ehx144>

10. Ference, B. A., Holmes, M. V., & Davey Smith, G. (2021). Using
    Mendelian randomization to improve the design of randomized trials.
    *Cold Spring Harbor Perspectives in Medicine, 11*(7), a040980.
    <https://doi.org/10.1101/cshperspect.a040980>

11. Frieden, T. R. (2017). Evidence for health decision making—beyond
    randomized, controlled trials. *New England Journal of Medicine,
    377*(5), 465–475. <https://doi.org/10.1056/NEJMra1614394>

------------------------------------------------------------------------

**Previous chapter:** Mendelian inheritance and natural genetic
variation  
**Next chapter:** Instrumental variables and the three assumptions of
Mendelian randomization
