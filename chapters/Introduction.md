Chapter 1: Introduction to Mendelian Randomization
================

<script type="text/javascript" async
    src="https://polyfill.io/v3/polyfill.min.js?features=es6">
</script>

<script type="text/javascript" async
    src="https://cdnjs.cloudflare.com/ajax/libs/mathjax/3.2.0/es5/tex-mml-chtml.js">
</script>

# Why begin with causation?

Health research often finds that two things occur together. For example:

- People with higher low-density lipoprotein cholesterol (LDL-C)
  experience more coronary heart disease.
- People who exercise regularly tend to have better cardiovascular
  health.
- People with a particular biomarker may have a higher risk of disease.

These observations are valuable, but they do not automatically show that
changing the exposure will change the outcome. An **association** tells
us that two variables are related. A **causal effect** means that
changing one variable would produce a change in the other, provided
everything else relevant remained comparable.

Mendelian randomization (MR) is one approach for investigating whether
an exposure may have a causal effect on an outcome. It uses genetic
variants as **instrumental variables**—genetic clues that can sometimes
help separate causation from ordinary association.

> **Central question:** If we could change the exposure, would the
> outcome also change?

## Learning objectives

After completing this chapter, you should be able to:

1.  Distinguish association from causation.
2.  Explain confounding and reverse causation in simple language.
3.  Describe the basic idea of Mendelian randomization.
4.  Identify the genetic instrument, exposure and outcome in an MR
    question.
5.  Explain why MR can be useful when a randomized controlled trial is
    difficult.
6.  State what an MR result can and cannot establish.

# Association is not necessarily causation

Suppose a study finds that people who carry cigarette lighters have a
higher risk of lung cancer. It would be unreasonable to conclude that
carrying a lighter causes cancer. Smoking is connected to both lighter
carrying and lung cancer.

In this example:

- **Exposure being observed:** carrying a lighter
- **Outcome:** lung cancer
- **Confounder:** smoking

A **confounder** is a third factor associated with both the exposure and
the outcome. It can create an apparent exposure–outcome relationship or
distort a genuine one.

The same problem occurs in more realistic biomedical studies. Diet,
physical activity, income, access to health care, medication use and
disease severity may all influence observed relationships.

<div class="figure" style="text-align: center">

<img src="Introduction_files/figure-gfm/observational-problems-1.png" alt="Figure 1. Two common problems in observational research: confounding and reverse causation. These diagrams are simplified and show the direction of the proposed influences."  />
<p class="caption">

Figure 1. Two common problems in observational research: confounding and
reverse causation. These diagrams are simplified and show the direction
of the proposed influences.
</p>

</div>

## Reverse causation

**Reverse causation** occurs when the assumed direction is wrong.

Imagine that people with early heart disease exercise less. A study may
find that low physical activity is associated with heart disease and
conclude:

> Low physical activity caused the disease.

That may be partly correct, but the disease itself may also have reduced
the person’s ability to exercise:

> Early disease caused lower physical activity.

Observational data alone may have difficulty separating these
directions.

# What is Mendelian randomization?

Mendelian randomization uses one or more genetic variants to investigate
the causal effect of an exposure on an outcome.

The basic idea contains three components:

1.  **Genetic instrument (G):** a genetic variant associated with the
    exposure.
2.  **Exposure (X):** the potentially causal factor, such as LDL-C,
    blood pressure or body mass index.
3.  **Outcome (Y):** the disease or trait that may be affected, such as
    coronary heart disease or type 2 diabetes.

The central pathway is:

> Genetic variant → Exposure → Outcome

Genetic variants are established before most diseases develop and are
not changed by later lifestyle or disease. Under specific assumptions,
their associations with an exposure and an outcome can therefore provide
evidence about causal direction.

<div class="figure" style="text-align: center">

<img src="Introduction_files/figure-gfm/mr-core-diagram-1.png" alt="Figure 2. Basic Mendelian randomization framework. A valid genetic instrument affects the outcome through the exposure and is not connected to exposure--outcome confounders. The crossed pathways represent relationships that must be absent for the instrument to be valid."  />
<p class="caption">

Figure 2. Basic Mendelian randomization framework. A valid genetic
instrument affects the outcome through the exposure and is not connected
to exposure–outcome confounders. The crossed pathways represent
relationships that must be absent for the instrument to be valid.
</p>

</div>

MR is sometimes described as a **natural experiment** because genetic
variants are inherited rather than assigned according to a person’s
later behaviour or disease status. However, the phrase must be used
carefully. MR is not automatically protected from all bias, and it is
not identical to a randomized controlled trial.

# A real-life example: LDL cholesterol and coronary heart disease

Consider the question:

> Does higher LDL cholesterol increase the risk of coronary heart
> disease?

In an ordinary observational study, LDL-C may be related to diet,
exercise, medication, diabetes, socioeconomic conditions and access to
health care. These factors may also influence coronary heart disease.

An MR study can use genetic variants that are reliably associated with
LDL-C. Researchers then examine whether the LDL-C-raising versions of
those variants are also associated with coronary heart disease.

The reasoning is:

1.  Certain inherited variants are associated with slightly higher or
    lower LDL-C.
2.  If LDL-C is causally related to coronary heart disease,
    LDL-C-raising variants should, on average, also be associated with
    higher disease risk.
3.  The size and consistency of these genetic associations can be
    combined to estimate a causal effect.

This does not mean that an individual carrying one LDL-C-raising allele
is destined to develop heart disease. MR compares small average
differences across many people and often across multiple variants.

## A simplified numerical illustration

Assume that one genetic variant has the following associations:

- Each copy of the effect allele is associated with a **0.20 mmol/L
  increase in LDL-C**.
- The same allele is associated with a **0.08 increase in the log odds
  of coronary heart disease**.

For a single genetic instrument, the causal estimate can be approximated
with the Wald ratio:

For a single genetic instrument, the causal estimate can be calculated
using the **Wald ratio**:

$$\widehat{\beta}_{MR}
=
\frac{\beta_{G \rightarrow Y}}
     {\beta_{G \rightarrow X}}
=
\frac{0.08}{0.20}
=
0.40$$

where:

- $\beta_{G \rightarrow Y}$ is the genetic variant’s effect on the
  outcome.
- $\beta_{G \rightarrow X}$ is the genetic variant’s effect on the
  exposure.
- $\widehat{\beta}_{MR}$ is the estimated causal effect.

This represents an estimated increase of 0.40 in the log odds of
coronary heart disease per 1 mmol/L genetically predicted increase in
LDL-C. For a binary outcome, we can exponentiate the estimate:

$$\text{Odds Ratio} = \exp(0.40) \approx 1.49$$

The corresponding odds ratio is approximately 1.49. In plain language,
the estimated odds are about 49% higher per 1 mmol/L genetically
predicted increase in LDL-C in this simplified example.

> **Important:** The numbers above are created only to explain the
> calculation. They are not results from a published LDL-C study.

# Why use Mendelian randomization?

MR can be useful in several situations.

## 1. When an experiment would be unethical

We cannot randomly assign people to long-term smoking or harmful alcohol
consumption merely to observe whether disease develops. Genetic variants
related to aspects of these exposures may sometimes provide indirect
causal evidence, although behavioural exposures often require especially
careful interpretation.

## 2. When the relevant exposure acts over many years

Some diseases develop over decades. Maintaining a randomized exposure
difference for that long may be impractical. Genetic instruments may
represent small differences in exposure operating over a substantial
part of life.

## 3. When prioritizing interventions or drug targets

MR can help assess whether a biomarker is likely to participate in a
causal pathway or is merely associated with disease. Drug-target MR,
often using variants located near a gene encoding a potential target,
can contribute evidence about likely target effects and possible
unintended consequences.

## 4. When randomized trials and observational studies disagree

MR provides an additional source of evidence. Agreement between
well-conducted observational studies, MR analyses, randomized trials and
biological experiments is generally more convincing than reliance on one
design alone. This strategy is called **triangulation of evidence**.

# What can MR investigate?

Possible questions include:

| Exposure | Outcome | Example question |
|:---|:---|:---|
| LDL cholesterol | Coronary heart disease | Does lifelong higher LDL-C increase coronary disease risk? |
| Blood pressure | Stroke | Does higher blood pressure increase stroke risk? |
| Body mass index | Type 2 diabetes | Does higher adiposity increase diabetes risk? |
| Smoking heaviness | Lung cancer | Does greater smoking exposure increase lung cancer risk? |
| Circulating protein level | Disease outcome | Could a protein be involved in a causal disease pathway? |

Not every exposure has suitable genetic instruments. A measurable
exposure–outcome association alone is not enough to justify an MR
analysis.

# What MR can and cannot tell us

## MR can contribute evidence about

- Whether an exposure is likely to have a causal effect on an outcome.
- The likely direction of that effect.
- The approximate magnitude of the effect under specified assumptions.
- Whether an observational association may reflect confounding or
  reverse causation.
- Whether a biomarker or drug target deserves further investigation.

## MR cannot automatically

- Prove causality without assumptions.
- Guarantee that the selected genetic variants are valid instruments.
- Replace every randomized controlled trial.
- Predict exactly what will happen to a particular patient.
- Show that changing an exposure for a short period will reproduce the
  effect of lifelong genetic differences.
- Remove bias caused by population structure, assortative mating,
  selection, measurement problems or horizontal pleiotropy.

# How problems can change an MR result

An apparently significant MR result can still be misleading. Later
chapters will examine each problem in detail.

| Problem | What happens | Possible effect on the result |
|:---|:---|:---|
| Weak instrument | Variant has only a small or uncertain association with the exposure | Estimate becomes imprecise and may be biased |
| Horizontal pleiotropy | Variant affects the outcome through another pathway | Effect may be wrongly attributed to the exposure |
| Linkage disequilibrium | Correlated variants are treated as independent evidence | Evidence may be overcounted |
| Allele mismatch | Exposure and outcome effects refer to opposite alleles | Direction of an SNP effect may be reversed |
| Population stratification | Genetic ancestry is related to both allele frequencies and outcome risk | Genetic association may be confounded |
| Sample overlap | Some participants occur in both exposure and outcome GWAS | Weak-instrument bias and uncertainty may be affected |
| Selection bias | Participation depends on variables related to exposure or outcome | Associations may be distorted in the selected sample |

This is why a proper MR study includes instrument checks, allele
harmonization, multiple estimation methods, sensitivity analyses and
careful reporting.

# MR is not the same as GWAS or genetic prediction

These approaches use genetic data for different purposes.

| Approach | Main question |
|:---|:---|
| GWAS | Which genetic variants are associated with a trait or disease? |
| Polygenic prediction | How well can many variants predict an individual’s trait or risk? |
| Mendelian randomization | Is an exposure likely to causally affect an outcome? |

MR commonly uses results from GWAS, but its aim is causal inference
rather than variant discovery or individual risk prediction.

# Preview of the complete MR workflow

A typical two-sample MR analysis follows this sequence:

1.  Define a clear causal question.
2.  Select an appropriate exposure GWAS.
3.  Identify genetic variants associated with the exposure.
4.  Remove or account for correlated variants.
5.  Assess instrument strength.
6.  Obtain the variant–outcome associations.
7.  Harmonize exposure and outcome alleles.
8.  Estimate the causal effect.
9.  Perform sensitivity and diagnostic analyses.
10. Interpret the complete pattern of evidence.
11. Report data sources, decisions, limitations and code.

The later practical chapters will perform every step rather than
treating MR as a single software command.

# Common misunderstandings

## “Genes are randomized, so every MR analysis is unbiased”

No. Mendelian inheritance provides useful natural variation, but an MR
analysis remains dependent on instrument validity, study design and data
quality.

## “A significant MR P value proves causality”

No. Statistical significance does not demonstrate that all MR
assumptions hold. The effect estimate, confidence interval, instrument
strength, biological pathways and sensitivity analyses must be
considered together.

## “A non-significant result proves that the exposure has no effect”

No. The analysis may have limited statistical power, weak instruments,
measurement differences or an imprecise estimate. The confidence
interval helps show which effect sizes remain compatible with the data.

## “An MR estimate is exactly the effect of a treatment”

Not necessarily. MR often represents differences in an exposure acting
over many years. A drug may change the exposure at a different age, for
a shorter duration, by a different biological mechanism or to a
different degree.

# Knowledge check

1.  What is the difference between association and causation?
2.  In the lighter–lung cancer example, what is the confounder?
3.  What are the three main components of a basic MR question?
4.  Why is reverse causation less likely for inherited genetic variants?
5.  Does a statistically significant MR result prove causality?
6.  Why might an MR estimate differ from the effect of a short-term
    treatment?

<details>

<summary>

<strong>Show suggested answers</strong>
</summary>

1.  Association means that two variables vary together; causation means
    that changing one would produce a change in the other under an
    appropriate comparison.
2.  Smoking.
3.  Genetic instrument, exposure and outcome.
4.  Disease developing later in life cannot travel backward in time and
    alter the inherited genotype, although other forms of bias can still
    occur.
5.  No. The conclusion also depends on the validity of the instruments
    and the assumptions of the analysis.
6.  Genetic differences may influence an exposure across much of life,
    whereas treatment may begin later, last for less time or operate
    through a different mechanism.

</details>

# Key points to remember

- Association alone does not establish causation.
- Confounding and reverse causation can produce misleading observational
  relationships.
- MR uses genetic variants as instrumental variables to investigate
  causal questions.
- The basic framework contains a genetic instrument, exposure and
  outcome.
- MR resembles a natural experiment but is not automatically equivalent
  to an RCT.
- A convincing conclusion requires valid instruments, suitable data,
  sensitivity analyses and careful interpretation.
- MR contributes one part of a broader body of causal evidence.

# References

1.  Davey Smith, G., & Ebrahim, S. (2003). “Mendelian randomization”:
    Can genetic epidemiology contribute to understanding environmental
    determinants of disease? *International Journal of Epidemiology,
    32*(1), 1–22. <https://doi.org/10.1093/ije/dyg070>

2.  Lawlor, D. A., Harbord, R. M., Sterne, J. A. C., Timpson, N., &
    Davey Smith, G. (2008). Mendelian randomization: Using genes as
    instruments for making causal inferences in epidemiology.
    *Statistics in Medicine, 27*(8), 1133–1163.
    <https://doi.org/10.1002/sim.3034>

3.  Davey Smith, G., & Hemani, G. (2014). Mendelian randomization:
    Genetic anchors for causal inference in epidemiological studies.
    *Human Molecular Genetics, 23*(R1), R89–R98.
    <https://doi.org/10.1093/hmg/ddu328>

4.  Davies, N. M., Holmes, M. V., & Davey Smith, G. (2018). Reading
    Mendelian randomisation studies: A guide, glossary, and checklist
    for clinicians. *BMJ, 362*, k601. <https://doi.org/10.1136/bmj.k601>

5.  Sanderson, E., Glymour, M. M., Holmes, M. V., et al. (2022).
    Mendelian randomization. *Nature Reviews Methods Primers, 2*, 6.
    <https://doi.org/10.1038/s43586-021-00092-5>

6.  Swanson, S. A., Tiemeier, H., Ikram, M. A., & Hernán, M. A. (2017).
    Nature as a trialist? Deconstructing the analogy between Mendelian
    randomization and randomized trials. *Epidemiology, 28*(5), 653–659.
    <https://doi.org/10.1097/EDE.0000000000000699>

7.  Skrivankova, V. W., Richmond, R. C., Woolf, B. A. R., et al. (2021).
    Strengthening the reporting of observational studies in epidemiology
    using Mendelian randomization: The STROBE-MR statement. *JAMA,
    326*(16), 1614–1621. <https://doi.org/10.1001/jama.2021.18236>

8.  Ference, B. A., Holmes, M. V., & Smith, G. D. (2021). Using
    Mendelian randomization to improve the design of randomized trials.
    *Cold Spring Harbor Perspectives in Medicine, 11*(7), a040980.
    <https://doi.org/10.1101/cshperspect.a040980>

------------------------------------------------------------------------

**Next chapter:** Association, causation, confounding and reverse
causation
