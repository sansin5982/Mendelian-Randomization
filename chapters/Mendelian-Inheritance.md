Chapter 3: Mendelian Inheritance and Natural Genetic Variation
================

# Why does MR have “Mendelian” in its name?

Mendelian randomization uses inherited genetic differences to
investigate causal questions. Its name refers to principles of
inheritance first described through Gregor Mendel’s experiments.

The most relevant ideas are:

1.  **Segregation:** the two copies of a genetic locus separate when egg
    or sperm cells are formed, so a parent transmits one copy to each
    child.
2.  **Independent assortment:** variants on different chromosomes are
    generally transmitted independently.

These processes create genetic variation among individuals. If a genetic
variant reliably influences an exposure, people who inherit different
versions of the variant may have slightly different levels of that
exposure across life.

MR uses this variation as a natural source of comparison.

However, “Mendelian randomization” does **not** mean that every genetic
variant is perfectly randomized in every study. Linkage disequilibrium,
genetic ancestry, assortative mating and family-level effects can
produce systematic genetic differences. These limitations will be
introduced in this chapter and examined more deeply later.

# Essential genetic vocabulary

MR papers use several genetic terms repeatedly.

| Term | Simple meaning | MR relevance |
|:---|:---|:---|
| Chromosome | A long DNA molecule containing many genomic regions | Variants on the same chromosome may be inherited together |
| Locus | A position or region in the genome | A variant is located at a particular locus |
| Allele | One possible DNA version at a locus | The effect allele is the allele whose association is reported |
| Genotype | The pair of alleles carried by an individual at a locus | Often converted into an effect-allele count of 0, 1 or 2 |
| Genetic variant | A DNA difference among individuals | MR uses selected variants as instrumental variables |
| SNP | A single-nucleotide polymorphism: a one-base DNA difference | The most common type of instrument in MR studies |
| Effect allele | The allele to which the reported beta or odds ratio refers | Exposure and outcome effects must be aligned to the same allele |
| Allele frequency | The proportion of chromosome copies carrying an allele | Helps describe populations and resolve some harmonization problems |

## Alleles and genotypes

Consider a SNP with two alleles: **A** and **G**. Because most human
autosomal chromosomes occur in pairs, an individual can have one of
three genotypes:

- **AA**
- **AG**
- **GG**

If G is defined as the effect allele, these genotypes contain:

| Genotype | Number of G effect alleles | Dosage code |
|:--------:|:--------------------------:|:-----------:|
|    AA    |             0              |      0      |
|    AG    |             1              |      1      |
|    GG    |             2              |      2      |

This 0–1–2 coding is central to GWAS summary statistics and MR.

# The law of segregation

An individual usually carries two copies of each autosomal locus: one
inherited from the mother and one from the father. During the formation
of egg or sperm cells, the two copies separate. Each reproductive cell
receives one copy.

Suppose one parent has genotype **AG**:

- Some of that parent’s reproductive cells carry A.
- Others carry G.
- Each child receives only one of the two alleles from that parent.

Under ordinary Mendelian transmission, an AG parent has approximately a
50% probability of transmitting A and a 50% probability of transmitting
G at that locus. This is a probability for each conception, not a
guarantee that exactly half of a small number of children will receive
each allele.

<div class="figure" style="text-align: center">

<img src="Mendelian-Inheritance_files/figure-gfm/segregation-figure-1.png" alt="Figure 1. Simplified law of segregation. Each heterozygous parent carries alleles A and G but transmits only one allele through each reproductive cell. A child receives one allele from each parent. The four displayed offspring genotypes are possible outcomes, not four children that every family must have."  />
<p class="caption">

Figure 1. Simplified law of segregation. Each heterozygous parent
carries alleles A and G but transmits only one allele through each
reproductive cell. A child receives one allele from each parent. The
four displayed offspring genotypes are possible outcomes, not four
children that every family must have.
</p>

</div>

## Why segregation matters for MR

If one allele is associated with a slightly higher exposure level,
siblings who inherit different alleles may differ slightly in
genetically influenced exposure.

For example, imagine that the G allele is associated with higher LDL-C.
Among many offspring of heterozygous parents, some inherit G and some do
not. This variation is established at conception, before adult diet,
medication use or coronary heart disease.

That timing is one reason inherited variants can be useful for causal
inference.

# Independent assortment

Independent assortment means that allele transmission at one locus
generally does not determine allele transmission at a locus on another
chromosome.

For example, inheriting a particular allele on chromosome 1 does not
normally determine which allele is inherited at a locus on chromosome 8.

This produces many possible combinations of inherited variants.

## Important limitation

Independent assortment should not be interpreted as:

> Every variant in the genome is independent of every other variant.

Variants located near one another on the same chromosome may be
transmitted together. Even variants farther apart can show
population-level correlation for historical or demographic reasons. This
correlation is called **linkage disequilibrium**.

# Recombination: chromosomes are reshuffled

Before egg and sperm cells are formed, paired parental chromosomes can
exchange corresponding DNA segments. This process is called
**recombination** or crossing over.

As a result, the chromosome transmitted to a child is usually a mosaic
containing segments inherited through earlier generations.

Recombination:

- Creates new combinations of alleles.
- Breaks down some associations between variants across generations.
- Occurs more frequently between loci that are farther apart, although
  local recombination rates vary.
- Does not guarantee independence between nearby variants.

The word **randomization** in MR is related to segregation and
assortment, but these biological processes operate within the structure
of chromosomes and populations.

# Linkage and linkage disequilibrium

## Physical linkage

Two loci are **linked** when they are located on the same chromosome.
Closely located loci have a greater chance of being transmitted together
because recombination is less likely to occur between them.

## Linkage disequilibrium

**Linkage disequilibrium (LD)** is a population-level correlation
between alleles at different loci. If two variants are in strong LD,
knowing the allele at one locus provides information about the likely
allele at the other.

In layman terms, variants in LD behave like members of a travelling
group: they are not identical, but they are often observed together.

<div class="figure" style="text-align: center">

<img src="Mendelian-Inheritance_files/figure-gfm/assortment-linkage-figure-1.png" alt="Figure 2. Independent assortment versus linkage. Loci on different chromosomes generally assort independently. Nearby loci on the same chromosome may be inherited together, although recombination can separate them."  />
<p class="caption">

Figure 2. Independent assortment versus linkage. Loci on different
chromosomes generally assort independently. Nearby loci on the same
chromosome may be inherited together, although recombination can
separate them.
</p>

</div>

## Why LD matters in MR

Suppose ten selected SNPs are strongly correlated because they represent
the same underlying genetic signal. Treating them as ten independent
instruments would overcount the evidence.

MR studies therefore commonly perform **LD clumping** to retain
approximately independent variants. The chosen LD reference population
should match the ancestry of the GWAS as closely as possible because LD
patterns differ across populations.

LD can also complicate biological interpretation. A selected SNP may not
itself alter the exposure. It may be associated with the exposure
because it tags another causal variant nearby.

# Dominance is not the main foundation of MR

Mendel is also associated with dominant and recessive inheritance. These
concepts are useful for many single-gene traits, but they are not the
main reason MR works.

Most common exposures used in MR—such as LDL-C, blood pressure, body
mass index or protein levels—are influenced by many variants with small
effects. GWAS commonly use an **additive model**, coding genotype as 0,
1 or 2 copies of an effect allele.

Under a simple additive model:

- Moving from 0 to 1 effect allele changes the expected exposure by
  approximately one unit of the SNP effect.
- Moving from 1 to 2 effect alleles changes it by approximately another
  unit of the same size.

## A simple dosage example

Suppose each G allele is associated with an average LDL-C increase of
0.05 mmol/L.

| Genotype | G-allele dosage | Expected genetic contribution relative to AA |
|:--------:|:---------------:|:--------------------------------------------:|
|    AA    |        0        |                 0.00 mmol/L                  |
|    AG    |        1        |                 +0.05 mmol/L                 |
|    GG    |        2        |                 +0.10 mmol/L                 |

These are average population associations. They do not mean that every
person with GG will have exactly 0.10 mmol/L higher LDL-C than every
person with AA. Diet, age, medication, other variants and measurement
variation still matter.

<div class="figure" style="text-align: center">

<img src="Mendelian-Inheritance_files/figure-gfm/dosage-figure-1.png" alt="Figure 3. Simplified additive genotype model. Each additional G effect allele is associated with the same average increase in the exposure. Real GWAS estimates describe population averages, not deterministic values for individuals."  />
<p class="caption">

Figure 3. Simplified additive genotype model. Each additional G effect
allele is associated with the same average increase in the exposure.
Real GWAS estimates describe population averages, not deterministic
values for individuals.
</p>

</div>

# From inherited variant to measurable exposure

For MR, a genetic variant is useful only when it is associated with the
exposure of interest.

Consider a simplified example:

> Genetic variant → altered LDL-related biology → average difference in
> LDL-C

The variant does not need to determine LDL-C completely. It may shift
the average slightly. In large GWAS samples, even small average
differences can be estimated precisely.

The GWAS usually reports:

- The effect allele.
- The other allele.
- The estimated effect of each additional effect allele on the exposure.
- The standard error.
- The P value.
- Often, effect-allele frequency and sample size.

MR later combines this SNP–exposure association with the association of
the same allele with the outcome.

# Genetic variants are proxies, not treatments

A genetic instrument is best understood as a **proxy** for differences
in an exposure.

For example, an LDL-C-associated variant may represent a small
difference operating for much of life. It is not the same as assigning a
cholesterol-lowering drug at age 60.

The genetic comparison and clinical intervention may differ in:

- Biological mechanism.
- Age at which the exposure changes.
- Duration of exposure.
- Magnitude of change.
- Tissue or cell type affected.
- Effects on other biological pathways.

Therefore, an MR result may support a causal role for an exposure
without directly predicting the exact effect of a specific treatment.

# In what sense is inheritance “random”?

## Within a family

For two siblings, the allele transmitted from a heterozygous parent at a
locus contains a chance component. Before conception, we generally
cannot predict which of that parent’s two alleles a particular child
will inherit.

This within-family process most closely reflects Mendelian segregation.

## Across unrelated people

In a population sample, genotype can be associated with ancestry,
geography, family environment or parental characteristics. Therefore,
comparing unrelated carriers and non-carriers is not automatically
equivalent to randomized treatment assignment.

The phrase **random allocation at conception** is a helpful
introduction, but scientifically it requires qualification.

# Why population-level genetic differences can be systematic

## Population stratification

Allele frequencies and disease risks can differ across ancestry groups.
If ancestry is not adequately controlled, a variant may appear related
to an outcome because both vary across population subgroups.

## Assortative mating

Mating is not completely random. People may be more likely to have
children with partners who resemble them in education, height, smoking
behaviour or other characteristics. Over generations, this can create
relationships between genetic variants and environmental or social
factors.

## Dynastic or parental effects

Parental genotype can influence the environment provided to a child. For
example, parental variants associated with education or behaviour may
affect family circumstances, which can influence the child’s outcome
independently of the child’s own exposure.

## Linkage disequilibrium

A selected variant may be correlated with another variant that affects
the outcome through a different pathway.

## Horizontal pleiotropy

One variant may influence multiple traits through separate pathways. If
a variant affects the outcome by a route other than the exposure being
studied, a central MR assumption may be violated.

## Selection

Participation in a biobank or survival until recruitment may depend on
health, behaviour or social factors. Conditioning on participation can
create associations even when inheritance itself occurred before those
factors.

# Can these problems be reduced?

Researchers can use several strategies:

- Restrict analyses to a relatively homogeneous ancestry group while
  acknowledging reduced generalizability.
- Adjust GWAS analyses for genetic principal components.
- Use ancestry-matched LD reference data.
- Replicate results in different populations.
- Examine associations between instruments and measured confounders.
- Use sensitivity analyses for pleiotropy.
- Conduct within-family or sibling analyses when suitable data are
  available.

Within-family designs compare relatives and can reduce confounding from
population structure, assortative mating and some family-level effects.
They may, however, have lower statistical power and are not a universal
solution.

# What MR borrows from Mendel—and what it does not

| Concept | Relevant to MR? | Explanation |
|:---|:--:|:---|
| Segregation of alleles | Yes | Creates chance variation in which allele is transmitted from a heterozygous parent |
| Independent assortment | Yes, with qualification | Most applicable across chromosomes; nearby variants may be correlated through LD |
| Recombination | Yes | Reshuffles chromosome segments and influences LD patterns |
| Dominant/recessive appearance | Usually not central | Most GWAS/MR analyses use additive effect-allele dosage |
| Genetic determination of an exposure | No | Instruments usually explain only a small part of exposure variation |
| Perfect randomization across unrelated people | No | Population structure and family processes can create systematic associations |

# Worked reasoning example

Suppose a GWAS reports that each copy of allele G at a SNP is associated
with 0.05 mmol/L higher LDL-C.

Ask the following questions:

1.  Which allele is the effect allele?
2.  Is the reported effect per allele or for a different genetic model?
3.  Was the association estimated in an ancestry group relevant to the
    planned MR study?
4.  Is the variant independent of the other selected instruments?
5.  Could it be tagging another nearby variant through LD?
6.  Is it associated with other traits that might affect the outcome?
7.  Does the outcome dataset report effects for the same allele?

The first three questions describe the SNP–exposure association. The
remaining questions begin evaluating whether it can function as a
credible instrument.

# Common misunderstandings

## “Mendel’s law means all SNPs are independent”

No. Nearby variants on the same chromosome may be correlated through LD.

## “A risk allele always causes disease in its carrier”

No. In common-disease genetics, an allele usually changes average
probability by a small amount. It is not a deterministic diagnosis.

## “Dominant alleles are better MR instruments”

No. Instrument suitability depends on association with the exposure and
validity of the MR assumptions, not on whether an allele is classically
dominant.

## “A SNP associated with an exposure must be the causal variant”

No. It may tag a nearby causal variant through LD.

## “Genotype cannot be confounded because it is fixed at conception”

Fixity prevents later disease from changing inherited genotype, but
genotype can still be associated with ancestry, family environment,
selection and correlated genetic effects.

## “The genetic estimate is identical to a drug effect”

No. Genetic and pharmacological changes can differ in timing, duration,
magnitude and biological mechanism.

# Knowledge check

1.  What is the difference between an allele and a genotype?
2.  What does the law of segregation state?
3.  Does an AG parent always transmit A to exactly half of four
    children?
4.  Why are variants on different chromosomes more likely to be
    inherited independently?
5.  What is linkage disequilibrium?
6.  Why can using several SNPs in strong LD overcount evidence?
7.  If G is the effect allele, what dosages are assigned to AA, AG and
    GG?
8.  Is dominance the main genetic principle used in most MR analyses?
9.  Why is a genetic instrument described as a proxy rather than a
    treatment?
10. Name three processes that can disturb the simple randomization
    analogy.

<details>

<summary>

<strong>Show suggested answers</strong>
</summary>

1.  An allele is one DNA version at a locus; a genotype is the pair of
    alleles carried by an individual at that locus.
2.  The two allele copies separate during formation of reproductive
    cells, and one is transmitted from each parent to a child.
3.  No. Each conception has an approximate 50% transmission probability,
    but a small family need not show an exact 50:50 split.
4.  Their transmission is governed by different chromosome pairs during
    meiosis.
5.  LD is a population-level correlation between alleles at different
    loci.
6.  The SNPs may represent repeated measurements of the same underlying
    genetic signal rather than independent instruments.
7.  AA = 0, AG = 1 and GG = 2.
8.  No. Most common-trait GWAS and MR analyses use additive allele
    dosage.
9.  The variant shifts the average exposure but is not an assigned
    intervention and may act over a different period or pathway.
10. Examples include population stratification, assortative mating,
    dynastic effects, LD, pleiotropy and selection bias.

</details>

# Key points to remember

- MR is grounded mainly in segregation and assortment of inherited
  alleles.
- Each parent transmits one allele at an autosomal locus to a child.
- Independent assortment does not mean that every SNP is independent.
- Nearby variants may be correlated through linkage disequilibrium.
- Most GWAS and MR analyses code genotype additively as 0, 1 or 2 effect
  alleles.
- Genetic instruments usually shift an exposure slightly; they do not
  determine it completely.
- A genetic variant is a proxy for exposure differences, not a clinical
  treatment.
- Inheritance contains a chance component within families, but
  population-level genetic comparisons can still be biased.
- Population stratification, assortative mating, dynastic effects, LD,
  pleiotropy and selection must be considered.

# References

1.  Mendel, G. (1866). Versuche über Pflanzen-Hybriden \[Experiments on
    plant hybridization\]. *Verhandlungen des naturforschenden Vereines
    in Brünn, 4*, 3–47. English translation available from
    <http://www.mendelweb.org/Mendel.html>

2.  Davey Smith, G., & Ebrahim, S. (2003). “Mendelian randomization”:
    Can genetic epidemiology contribute to understanding environmental
    determinants of disease? *International Journal of Epidemiology,
    32*(1), 1–22. <https://doi.org/10.1093/ije/dyg070>

3.  Lawlor, D. A., Harbord, R. M., Sterne, J. A. C., Timpson, N., &
    Davey Smith, G. (2008). Mendelian randomization: Using genes as
    instruments for making causal inferences in epidemiology.
    *Statistics in Medicine, 27*(8), 1133–1163.
    <https://doi.org/10.1002/sim.3034>

4.  Davey Smith, G., & Hemani, G. (2014). Mendelian randomization:
    Genetic anchors for causal inference in epidemiological studies.
    *Human Molecular Genetics, 23*(R1), R89–R98.
    <https://doi.org/10.1093/hmg/ddu328>

5.  Evans, D. M., & Davey Smith, G. (2015). Mendelian randomization: New
    applications in the coming age of hypothesis-free causality. *Annual
    Review of Genomics and Human Genetics, 16*, 327–350.
    <https://doi.org/10.1146/annurev-genom-090314-050016>

6.  Slatkin, M. (2008). Linkage disequilibrium—understanding the
    evolutionary past and mapping the medical future. *Nature Reviews
    Genetics, 9*(6), 477–485. <https://doi.org/10.1038/nrg2361>

7.  Brumpton, B., Sanderson, E., Heilbron, K., et al. (2020). Avoiding
    dynastic, assortative mating, and population stratification biases
    in Mendelian randomization through within-family analyses. *Nature
    Communications, 11*, 3519.
    <https://doi.org/10.1038/s41467-020-17117-4>

8.  Richmond, R. C., & Davey Smith, G. (2022). Mendelian randomization:
    Concepts and scope. *Cold Spring Harbor Perspectives in Medicine,
    12*(1), a040501. <https://doi.org/10.1101/cshperspect.a040501>

9.  Sanderson, E., Glymour, M. M., Holmes, M. V., et al. (2022).
    Mendelian randomization. *Nature Reviews Methods Primers, 2*, 6.
    <https://doi.org/10.1038/s43586-021-00092-5>

------------------------------------------------------------------------

**Previous chapter:** Association, Causation, Confounding and Reverse
Causation  
**Next chapter:** Randomized controlled trials, natural experiments and
Mendelian randomization
