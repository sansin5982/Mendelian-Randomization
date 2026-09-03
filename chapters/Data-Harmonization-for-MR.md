Chapter 8: Data Harmonization for MR
================

# Why harmonization is essential

Two-sample Mendelian randomization combines two associations for each
genetic variant:

- The SNP–exposure association.
- The SNP–outcome association.

Both associations must describe the effect of the **same allele**. If
the exposure result describes allele G but the outcome result describes
allele A, combining the numbers without correction can reverse the
estimated causal direction.

**Data harmonization** is the process of placing exposure and outcome
associations on a common genetic orientation and compatible measurement
scale.

Harmonization sounds like data cleaning, but it is part of causal
analysis. A single incorrect allele direction can distort a single-SNP
estimate. With multiple instruments, several errors can create
heterogeneity, cancel real effects or manufacture a misleading result.

# The central rule

For every retained variant:

> The exposure beta and outcome beta must refer to the same effect
> allele.

Suppose the exposure dataset reports:

| SNP   | Effect allele | Other allele | Exposure beta |
|:------|:-------------:|:------------:|--------------:|
| rs101 |       G       |      A       |          0.10 |

The beta means that each additional G allele is associated with a
0.10-unit increase in the exposure.

If the outcome dataset also uses G as the effect allele, its outcome
beta can be used directly. If the outcome dataset uses A, the sign of
its beta must be reversed so that it describes G.

# Four common allele situations

DNA has two complementary strands. The complementary bases are:

| Base | Complement |
|:----:|:----------:|
|  A   |     T      |
|  T   |     A      |
|  C   |     G      |
|  G   |     C      |

Exposure and outcome data can therefore represent the same biallelic
variant in several ways.

## 1. Direct match

Exposure: G/A  
Outcome: G/A

Both datasets use G as the effect allele. Retain the outcome beta
unchanged.

## 2. Alleles swapped

Exposure: G/A  
Outcome: A/G

The outcome dataset reports the effect of A. Multiply the outcome beta
by −1 to express the effect of G.

For an odds ratio, take its reciprocal instead. In most MR workflows,
odds ratios are first converted to log odds, after which sign reversal
is appropriate.

## 3. Strand complement, aligned

Exposure: A/C  
Outcome: T/G

T/G is the complementary representation of A/C. After complementing the
outcome alleles, the effect allele is aligned. Retain the outcome beta
unchanged.

## 4. Strand complement, swapped

Exposure: G/T  
Outcome: A/C

The complement of outcome A/C is T/G, which is reversed relative to
exposure G/T. Complement the alleles and reverse the outcome beta.

If the allele pairs cannot be reconciled by direct matching, swapping or
complementing, the variant is an unresolved mismatch and should be
removed and investigated.

<div class="figure" style="text-align: center">

<img src="Data-Harmonization-for-MR_files/figure-gfm/allele-situations-figure-1.png" alt="Figure 1. Four allele-alignment situations. The outcome effect is retained when its effect allele represents the exposure effect allele and reversed when it represents the other allele. A true mismatch cannot be repaired by changing the sign."  />
<p class="caption">

Figure 1. Four allele-alignment situations. The outcome effect is
retained when its effect allele represents the exposure effect allele
and reversed when it represents the other allele. A true mismatch cannot
be repaired by changing the sign.
</p>

</div>

# When should a beta be reversed?

Suppose the outcome dataset reports beta = −0.06 for allele A relative
to G. The exposure dataset uses G as the effect allele.

The aligned outcome beta for G is:

> −1 × −0.06 = +0.06

When the effect allele changes, also transform the effect-allele
frequency:

> Aligned EAF = 1 − original EAF

For example, if A has frequency 0.30, G has frequency approximately 0.70
in the same population.

Do not reverse:

- The standard error.
- The P value.
- The sample size.

The uncertainty is the same regardless of which allele direction is
used.

# Palindromic SNPs

A palindromic SNP has one of these allele pairs:

- A/T or T/A
- C/G or G/C

These pairs look the same after taking strand complements:

- Complement of A/T is T/A.
- Complement of C/G is G/C.

Therefore, allele letters alone may not reveal whether the datasets use
the same strand and effect allele.

## How allele frequency helps

Suppose:

- Exposure effect allele A has frequency 0.11.
- Outcome effect allele A has frequency 0.91.

The large frequency difference suggests that the outcome A may represent
the opposite physical allele orientation. The outcome beta and frequency
may need reversal.

Now suppose both frequencies are near 0.50. A and T are almost equally
common, so frequency provides little help. Removing the variant may be
safer.

Many implementations use a minor-allele-frequency threshold near 0.42 to
label high-frequency palindromic variants as ambiguous. This is a
software rule, not a biological law. The threshold and harmonization
setting must be reported.

<div class="figure" style="text-align: center">

<img src="Data-Harmonization-for-MR_files/figure-gfm/palindromic-frequency-figure-1.png" alt="Figure 2. Why allele frequency helps with palindromic SNPs. Frequency near 0.10 versus 0.90 can reveal opposite orientation. Frequencies near 0.50 are difficult to distinguish, making the SNP ambiguous."  />
<p class="caption">

Figure 2. Why allele frequency helps with palindromic SNPs. Frequency
near 0.10 versus 0.90 can reveal opposite orientation. Frequencies near
0.50 are difficult to distinguish, making the SNP ambiguous.
</p>

</div>

## Frequency disagreement is not always a strand problem

Effect-allele frequencies can differ because:

- Exposure and outcome samples have different ancestry.
- One dataset has a metadata error.
- Alleles were labelled differently.
- The variant identifier maps to a different build or multi-allelic
  site.
- A proxy rather than the index SNP was used.
- Sampling variation is substantial for a rare variant.

Frequency helps diagnose alignment; it should not be used to force every
questionable SNP into the analysis.

# Harmonization is not genome-build conversion

GRCh37 and GRCh38 can assign different coordinates to the same variant.
Harmonizing alleles does not translate genomic positions between builds.

Before merging by chromosome and position:

1.  Confirm the build of both datasets.
2.  Convert one dataset when necessary using an appropriate liftover
    procedure.
3.  Revalidate chromosome, position, reference allele and alternative
    allele.
4.  Treat failed or multi-mapping conversions cautiously.

Matching rsIDs may reduce coordinate problems but does not remove the
need to check variant identity, particularly for merged or deprecated
identifiers.

# Harmonization is not proxy selection

If an exposure instrument is missing from the outcome GWAS, a correlated
proxy may be used according to the protocol.

Proxy selection occurs **before** final allele harmonization. A proxy
requires:

- Strong LD with the target SNP.
- An ancestry-matched reference panel.
- Knowledge of the correlated allele phase.
- Clear documentation of target and proxy identifiers.

The proxy’s effect allele must be oriented so that it represents the
same genetic direction as the target instrument. Simply substituting the
proxy row by rsID is insufficient.

# Harmonize phenotype scales as well as alleles

Correct allele alignment cannot repair incompatible effect scales.

Check whether the exposure association is reported in:

- Natural units.
- Standard-deviation units.
- Log-transformed units.
- Rank-based inverse-normal transformed units.
- Units after medication adjustment.

Check whether the outcome association is:

- A linear-regression beta.
- A log odds ratio.
- An odds ratio.
- A log hazard ratio.
- A risk difference.

MR software commonly expects regression coefficients and standard
errors. If an outcome is reported as an odds ratio, convert it to log
odds before analysis and confirm that its standard error is on the
compatible scale.

# A simplified base-R harmonization example

The following fictional datasets demonstrate the logic. They are
intentionally small enough to inspect by eye.

``` r
exposure <- data.frame(
  SNP = paste0("rs", 101:107),
  effect_allele.exposure = c("G", "C", "A", "G", "A", "C", "A"),
  other_allele.exposure  = c("A", "T", "C", "T", "T", "G", "C"),
  eaf.exposure  = c(0.32, 0.41, 0.23, 0.36, 0.48, 0.12, 0.27),
  beta.exposure = c(0.10, 0.08, -0.12, 0.06, 0.09, 0.11, 0.07),
  se.exposure   = c(0.02, 0.02, 0.03, 0.02, 0.02, 0.03, 0.02)
)

outcome <- data.frame(
  SNP = paste0("rs", 101:107),
  effect_allele.outcome = c("G", "T", "T", "A", "T", "G", "A"),
  other_allele.outcome  = c("A", "C", "G", "C", "A", "C", "G"),
  eaf.outcome  = c(0.31, 0.59, 0.24, 0.64, 0.51, 0.88, 0.28),
  beta.outcome = c(0.04, -0.03, 0.05, -0.02, -0.01, -0.06, 0.03),
  se.outcome   = c(0.01, 0.01, 0.02, 0.01, 0.02, 0.02, 0.01)
)

dat <- merge(exposure, outcome, by = "SNP")
dat
```

    ##     SNP effect_allele.exposure other_allele.exposure eaf.exposure beta.exposure
    ## 1 rs101                      G                     A         0.32          0.10
    ## 2 rs102                      C                     T         0.41          0.08
    ## 3 rs103                      A                     C         0.23         -0.12
    ## 4 rs104                      G                     T         0.36          0.06
    ## 5 rs105                      A                     T         0.48          0.09
    ## 6 rs106                      C                     G         0.12          0.11
    ## 7 rs107                      A                     C         0.27          0.07
    ##   se.exposure effect_allele.outcome other_allele.outcome eaf.outcome
    ## 1        0.02                     G                    A        0.31
    ## 2        0.02                     T                    C        0.59
    ## 3        0.03                     T                    G        0.24
    ## 4        0.02                     A                    C        0.64
    ## 5        0.02                     T                    A        0.51
    ## 6        0.03                     G                    C        0.88
    ## 7        0.02                     A                    G        0.28
    ##   beta.outcome se.outcome
    ## 1         0.04       0.01
    ## 2        -0.03       0.01
    ## 3         0.05       0.02
    ## 4        -0.02       0.01
    ## 5        -0.01       0.02
    ## 6        -0.06       0.02
    ## 7         0.03       0.01

## A teaching harmonization function

The function below handles basic biallelic SNPs. It is included to make
the transformations visible. For a real project, use a validated package
and inspect its output rather than treating this short teaching function
as production software.

``` r
complement <- function(a) {
  unname(c(A = "T", T = "A", C = "G", G = "C")[a])
}

harmonize_one <- function(ea_exp, oa_exp, eaf_exp,
                          beta_out, ea_out, oa_out, eaf_out,
                          pal_threshold = 0.42,
                          frequency_tolerance = 0.10) {

  palindromic <- paste(sort(c(ea_exp, oa_exp)), collapse = "") %in%
    c("AT", "CG")

  if (ea_exp == ea_out && oa_exp == oa_out) {
    action <- "direct_match"
    aligned_beta <- beta_out
    aligned_eaf <- eaf_out
  } else if (ea_exp == oa_out && oa_exp == ea_out) {
    action <- "alleles_swapped"
    aligned_beta <- -beta_out
    aligned_eaf <- 1 - eaf_out
  } else if (ea_exp == complement(ea_out) &&
             oa_exp == complement(oa_out)) {
    action <- "strand_complement"
    aligned_beta <- beta_out
    aligned_eaf <- eaf_out
  } else if (ea_exp == complement(oa_out) &&
             oa_exp == complement(ea_out)) {
    action <- "complement_and_swap"
    aligned_beta <- -beta_out
    aligned_eaf <- 1 - eaf_out
  } else {
    return(data.frame(
      action = "allele_mismatch", beta.outcome.aligned = NA_real_,
      eaf.outcome.aligned = NA_real_, palindromic = palindromic,
      ambiguous = TRUE, keep = FALSE
    ))
  }

  high_frequency_palindrome <-
    palindromic && min(eaf_exp, 1 - eaf_exp) > pal_threshold

  frequency_disagreement <-
    is.na(eaf_exp) || is.na(aligned_eaf) ||
    abs(eaf_exp - aligned_eaf) > frequency_tolerance

  ambiguous <- high_frequency_palindrome ||
    (palindromic && frequency_disagreement)

  data.frame(
    action = if (ambiguous) "ambiguous_palindrome" else action,
    beta.outcome.aligned = if (ambiguous) NA_real_ else aligned_beta,
    eaf.outcome.aligned = if (ambiguous) NA_real_ else aligned_eaf,
    palindromic = palindromic,
    ambiguous = ambiguous,
    keep = !ambiguous
  )
}
```

## Apply the function row by row

``` r
harmonized_rows <- lapply(seq_len(nrow(dat)), function(i) {
  harmonize_one(
    dat$effect_allele.exposure[i],
    dat$other_allele.exposure[i],
    dat$eaf.exposure[i],
    dat$beta.outcome[i],
    dat$effect_allele.outcome[i],
    dat$other_allele.outcome[i],
    dat$eaf.outcome[i]
  )
})

harmonization_result <- cbind(dat, do.call(rbind, harmonized_rows))

harmonization_result[, c(
  "SNP", "effect_allele.exposure", "other_allele.exposure",
  "effect_allele.outcome", "other_allele.outcome",
  "beta.outcome", "action", "beta.outcome.aligned", "keep"
)]
```

    ##     SNP effect_allele.exposure other_allele.exposure effect_allele.outcome
    ## 1 rs101                      G                     A                     G
    ## 2 rs102                      C                     T                     T
    ## 3 rs103                      A                     C                     T
    ## 4 rs104                      G                     T                     A
    ## 5 rs105                      A                     T                     T
    ## 6 rs106                      C                     G                     G
    ## 7 rs107                      A                     C                     A
    ##   other_allele.outcome beta.outcome               action beta.outcome.aligned
    ## 1                    A         0.04         direct_match                 0.04
    ## 2                    C        -0.03      alleles_swapped                 0.03
    ## 3                    G         0.05    strand_complement                 0.05
    ## 4                    C        -0.02  complement_and_swap                 0.02
    ## 5                    A        -0.01 ambiguous_palindrome                   NA
    ## 6                    C        -0.06      alleles_swapped                 0.06
    ## 7                    G         0.03      allele_mismatch                   NA
    ##    keep
    ## 1  TRUE
    ## 2  TRUE
    ## 3  TRUE
    ## 4  TRUE
    ## 5 FALSE
    ## 6  TRUE
    ## 7 FALSE

The expected teaching outcomes are:

- `rs101`: direct match; retain the outcome beta.
- `rs102`: alleles swapped; reverse the outcome beta.
- `rs103`: strand complement; retain the beta after complementing
  alleles.
- `rs104`: complement and swap; reverse the outcome beta.
- `rs105`: high-frequency palindromic SNP; remove as ambiguous.
- `rs106`: low-frequency palindromic SNP; frequency supports a swapped
  orientation.
- `rs107`: unresolved allele mismatch; remove and investigate.

The function uses a frequency-tolerance rule for teaching. Real software
may implement more detailed logic, and ancestry mismatch can make any
fixed frequency tolerance unreliable.

# Using TwoSampleMR

For an analysis using the `TwoSampleMR` package, the central function
is:

``` r
library(TwoSampleMR)

harmonized_dat <- harmonise_data(
  exposure_dat = exposure_dat,
  outcome_dat = outcome_dat,
  action = 2
)
```

Common `action` choices are:

| Action | General behaviour |
|:--:|:---|
| 1 | Assume all alleles are already on the forward strand |
| 2 | Use allele frequencies to infer palindromic orientation where possible |
| 3 | Correct non-palindromic strand issues and discard palindromic SNPs |

Package behaviour and defaults can change. Record the package version,
read the documentation for that version and inspect the harmonized table
instead of accepting it blindly.

Important output flags commonly include whether a SNP is palindromic,
ambiguous, removed or retained for MR.

# Quality checks after harmonization

## Confirm the final effect allele

For every retained SNP, ensure the aligned outcome effect refers to
`effect_allele.exposure`.

## Compare effect-allele frequencies

Plot or summarize exposure versus aligned outcome frequencies. Large
unexplained differences can indicate:

- Strand or allele errors.
- Population mismatch.
- Wrong variant identity.
- Proxy-orientation mistakes.
- Metadata problems.

<div class="figure" style="text-align: center">

<img src="Data-Harmonization-for-MR_files/figure-gfm/frequency-qc-figure-1.png" alt="Figure 3. Effect-allele-frequency QC after harmonization. Retained variants should generally follow the diagonal when the populations are comparable. Large deviations require investigation rather than automatic deletion or forced alignment."  />
<p class="caption">

Figure 3. Effect-allele-frequency QC after harmonization. Retained
variants should generally follow the diagonal when the populations are
comparable. Large deviations require investigation rather than automatic
deletion or forced alignment.
</p>

</div>

## Check signs before and after alignment

List all variants whose outcome beta was reversed. Confirm that reversal
followed the allele relationship rather than the desired causal
direction.

## Review removed variants

For each removed SNP, record whether the reason was:

- Missing from outcome data.
- Unresolved allele mismatch.
- Ambiguous palindrome.
- Incompatible or multi-allelic representation.
- Poor proxy.
- Duplicate association.
- Missing beta or standard error.

## Look for duplicate exposure–outcome sets

Repositories may contain multiple GWAS versions for the same trait.
Harmonizing every version can create duplicate analyses. Choose datasets
deliberately and record identifiers and versions.

## Preserve row counts

Record the number of SNPs:

1.  Selected as exposure instruments.
2.  Found directly in the outcome dataset.
3.  Replaced by proxies.
4.  Matched before harmonization.
5.  Flipped.
6.  Removed as ambiguous.
7.  Retained for MR.

# A harmonization audit table

The final audit table should contain at least:

| Field                          | Why retain it?                           |
|:-------------------------------|:-----------------------------------------|
| Target SNP                     | Original instrument identity             |
| Outcome SNP                    | Direct SNP or proxy actually used        |
| Exposure EA/OA                 | Original exposure orientation            |
| Outcome EA/OA before alignment | Allows checking of the transformation    |
| Exposure and outcome EAF       | Supports frequency comparison            |
| Original outcome beta          | Preserves the source value               |
| Aligned outcome beta           | Value used for MR                        |
| Action                         | Direct, swapped, complemented or removed |
| Palindromic flag               | Identifies special handling              |
| Ambiguous flag                 | Explains exclusion                       |
| Proxy LD and phase             | Documents proxy orientation              |
| Removal reason                 | Creates a complete audit trail           |

Never overwrite the original outcome beta without retaining a copy.

# End-to-end harmonization protocol

## Before merging

- Confirm exposure and outcome phenotype definitions.
- Confirm effect scales and standard errors.
- Record genome builds.
- Standardize chromosome labels and variant identifiers.
- Convert alleles to uppercase.
- Validate that alleles are A, C, G or T for ordinary biallelic SNPs.
- Check duplicate and multi-allelic records.

## During matching

- Match direct instruments first.
- Investigate missing variants before selecting proxies.
- Apply the pre-specified proxy rule.
- Preserve target-to-proxy mapping and LD phase.

## During allele alignment

- Detect direct matches.
- Detect swapped alleles and reverse outcome beta and EAF.
- Detect strand complements.
- Flag palindromic pairs.
- Use allele frequencies only when informative and populations are
  comparable.
- Remove unresolved mismatches and ambiguous palindromes.

## After alignment

- Confirm both effects refer to the exposure effect allele.
- Compare aligned allele frequencies.
- Review every beta reversal.
- Check retained and removed SNP counts.
- Save original, merged and harmonized tables.
- Export a human-readable exclusion log.

# How harmonization errors affect MR results

| Error | Possible result |
|:---|:---|
| One outcome beta has the wrong sign | SNP-specific causal estimate points in the wrong direction |
| Many signs are wrong | Overall effect may be attenuated, reversed or highly heterogeneous |
| OR treated as log OR | Incorrect effect scale and uncertainty |
| Different genome builds merged by position | Wrong variants may be paired or instruments may be lost |
| Proxy phase ignored | Proxy association may represent the opposite target allele |
| Ambiguous palindrome forced into analysis | Effect direction may be incorrect |
| Original values overwritten | Error cannot be audited or reproduced |

Harmonization errors do not always make results obviously extreme. They
may create a plausible-looking but incorrect estimate.

# Common misunderstandings

## “The same rsID guarantees aligned effects”

No. The two files may report effects for opposite alleles.

## “The positive beta must be the exposure-increasing direction”

No. Direction depends on the reported effect allele and phenotype
coding.

## “All palindromic SNPs must be removed”

No. Some can be aligned using informative allele frequencies, although
conservative removal may be pre-specified.

## “Matching allele frequencies proves correct alignment”

No. Similar frequencies are supportive but not definitive, especially
near 0.50.

## “Flipping the beta also means flipping the SE”

No. Reverse the beta sign and EAF orientation, but the SE remains
positive and unchanged.

## “Liftover is part of allele harmonization”

No. Genome-build conversion is a separate coordinate-mapping step
followed by allele validation.

## “Automated harmonization does not need inspection”

No. Incorrect input metadata can make software consistently perform the
wrong transformation.

# Knowledge check

1.  What is the central rule of MR harmonization?
2.  If outcome alleles are swapped relative to exposure alleles, what
    happens to the outcome beta?
3.  Does the standard error change when the effect allele is reversed?
4.  What happens to EAF when the effect allele is reversed?
5.  What are the two palindromic allele pairs?
6.  Why are palindromic variants near frequency 0.50 difficult to
    orient?
7.  Name three causes of allele-frequency disagreement other than strand
    error.
8.  Why is genome-build conversion separate from harmonization?
9.  What information is required when using a proxy SNP?
10. Why must odds ratios often be log-transformed before MR?
11. What should happen to an unresolved allele mismatch?
12. Why should original and aligned outcome betas both be retained?
13. What does `action = 2` generally do in
    `TwoSampleMR::harmonise_data()`?
14. Name five counts that should be reported after harmonization.

<details>

<summary>

<strong>Show suggested answers</strong>
</summary>

1.  Exposure and outcome effects for every retained SNP must refer to
    the same effect allele.
2.  Its sign is reversed.
3.  No. The standard error remains positive and unchanged.
4.  It becomes one minus the original EAF.
5.  A/T and C/G.
6.  Both alleles are similarly frequent, so frequency does not reveal
    which strand orientation was used.
7.  Population ancestry differences, metadata errors, wrong build or
    variant identity, proxy use and sampling variation are examples.
8.  It maps genomic coordinates between reference assemblies; allele
    harmonization aligns reported genetic effects.
9.  Target and proxy IDs, LD value and measure, reference population and
    correlated allele phase.
10. Many MR methods operate on regression coefficients; the logarithm
    converts an OR to the log-odds coefficient.
11. Remove it from the primary analysis and investigate the source data.
12. It makes every transformation auditable and reversible.
13. It attempts to infer palindromic orientation using allele-frequency
    information.
14. Examples include selected instruments, direct matches, proxies,
    flipped variants, ambiguous removals and final retained SNPs.

</details>

# Key points to remember

- Harmonization makes exposure and outcome effects refer to the same
  allele.
- Reverse the outcome beta when the outcome effect allele represents the
  exposure’s other allele.
- Do not reverse the standard error or P value.
- Transform EAF to one minus EAF when changing the effect allele.
- A/T and C/G SNPs are palindromic and may require frequency
  information.
- High-frequency palindromic variants can remain ambiguous.
- Genome-build conversion, proxy selection and phenotype-scale
  conversion are separate tasks.
- A proxy requires LD strength, reference ancestry and allele-phase
  information.
- Automated output must be inspected for metadata and orientation
  problems.
- Preserve original values, aligned values, decisions and exclusion
  reasons.
- A plausible-looking MR result can still be wrong because of
  harmonization errors.

# References

1.  Hartwig, F. P., Davies, N. M., Hemani, G., & Davey Smith, G. (2017).
    Two-sample Mendelian randomization: avoiding the downsides of a
    powerful, widely applicable but potentially fallible technique.
    *International Journal of Epidemiology, 45*(6), 1717–1726.
    <https://doi.org/10.1093/ije/dyx028>

2.  Hemani, G., Zheng, J., Elsworth, B., et al. (2018). The MR-Base
    platform supports systematic causal inference across the human
    phenome. *eLife, 7*, e34408. <https://doi.org/10.7554/eLife.34408>

3.  Burgess, S., Davey Smith, G., Davies, N. M., et al. (2023).
    Guidelines for performing Mendelian randomization investigations:
    update for summer 2023. *Wellcome Open Research, 4*, 186.
    <https://doi.org/10.12688/wellcomeopenres.15555.3>

4.  Haycock, P. C., Burgess, S., Nounu, A., et al. (2023). Design and
    quality control of large-scale two-sample Mendelian randomization
    studies. *International Journal of Epidemiology, 52*(5), 1498–1513.
    <https://doi.org/10.1093/ije/dyad018>

5.  MacArthur, J. A. L., Buniello, A., Harris, L. W., et al. (2021).
    Workshop proceedings: GWAS summary statistics standards and sharing.
    *Cell Genomics, 1*(1), 100004.
    <https://doi.org/10.1016/j.xgen.2021.100004>

6.  Buniello, A., MacArthur, J. A. L., Cerezo, M., et al. (2019). The
    NHGRI-EBI GWAS Catalog of published genome-wide association studies,
    targeted arrays and summary statistics 2019. *Nucleic Acids
    Research, 47*(D1), D1005–D1012.
    <https://doi.org/10.1093/nar/gky1120>

7.  Skrivankova, V. W., Richmond, R. C., Woolf, B. A. R., et al. (2021).
    Strengthening the Reporting of Observational Studies in Epidemiology
    Using Mendelian Randomization: The STROBE-MR Statement. *JAMA,
    326*(16), 1614–1621. <https://doi.org/10.1001/jama.2021.18236>

8.  Sanderson, E., Glymour, M. M., Holmes, M. V., et al. (2022).
    Mendelian randomization. *Nature Reviews Methods Primers, 2*, 6.
    <https://doi.org/10.1038/s43586-021-00092-5>

9.  Bowden, J., Del Greco M, F., Minelli, C., Davey Smith, G.,
    Sheehan, N. A., & Thompson, J. R. (2017). A framework for the
    investigation of pleiotropy in two-sample summary data Mendelian
    randomization. *Statistics in Medicine, 36*(11), 1783–1802.
    <https://doi.org/10.1002/sim.7221>

10. Purcell, S., Neale, B., Todd-Brown, K., et al. (2007). PLINK: a tool
    set for whole-genome association and population-based linkage
    analyses. *American Journal of Human Genetics, 81*(3), 559–575.
    <https://doi.org/10.1086/519795>

------------------------------------------------------------------------

**Previous chapter:** GWAS data and genetic instruments  
**Next chapter:** Estimating causal effects with one and multiple
genetic variants
