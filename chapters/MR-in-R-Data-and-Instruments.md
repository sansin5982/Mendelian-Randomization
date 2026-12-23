Chapter 16: Hands-on MR in R (1): The Data and Instrument Strength
================

# What this hands-on part is about

The earlier chapters explained the ideas behind Mendelian randomization (MR). The next five chapters put them to work on **real published data**, step by step, using only base R. No packages to install.

We follow one question all the way through:

> *Does LDL cholesterol cause coronary heart disease (CHD), and does HDL cholesterol protect against it?*

This is a good question to learn on because we already know the answer from drug trials. Statins and other LDL-lowering drugs reduce heart attacks. Drugs that raise HDL have failed to do so. So we can check whether MR reaches the right answer, and see the warning signs when it is about to reach a wrong one.

| Chapter | Question | Tool |
|---|---|---|
| 16 | What is in the data? Are the genetic variants good instruments? | F-statistic |
| 17 | What does one variant say about cause and effect? | Wald ratio |
| 18 | What do all variants say together? Do they agree? | IVW, Cochran's Q, I² |
| 19 | Can we trust the result if some variants are invalid? | MR-Egger, weighted median, leave-one-out |
| 20 | How do we report it, and how can AI help check our work? | Reporting, AI as a checker |

Each chapter starts with a short code block that loads the data, so any chapter can be run on its own.

# The data

We use real GWAS summary statistics for **28 genetic variants** linked to blood lipids, from Waterworth et al. (2010), *Arteriosclerosis, Thrombosis, and Vascular Biology* 30:2264–2276. The same numbers ship with the R package `MendelianRandomization`. For each variant we have three things:

- its effect on **LDL cholesterol**,
- its effect on **HDL cholesterol**,
- its effect on the **risk of CHD**.

That is all MR needs. We never see a single patient's record, only these summary numbers. This is why MR on summary statistics is so widely used: the numbers are public, and anyone can repeat the analysis.


``` r
# Read the data straight from this book's GitHub repository.
# read.csv() reads a comma-separated file into a table (a "data frame").
url <- "https://raw.githubusercontent.com/sansin5982/Mendelian-Randomization/main/data/lipids_chd_28variants.csv"
lip <- read.csv(url)

# How many rows (variants) and columns?
dim(lip)
```

```
## [1] 28 11
```

``` r
# Look at the first 6 variants.
head(lip)
```

```
##   variant gene_region effect_allele other_allele  eaf ldl_beta ldl_se hdl_beta
## 1      V1                         T            C 0.77    0.026  0.004    0.002
## 2      V2      CELSR2             T            C 0.21   -0.044  0.004    0.005
## 3      V3        APOB             A            C 0.19   -0.038  0.004    0.003
## 4      V4                         T            C 0.62   -0.023  0.003    0.001
## 5      V5                         G            A 0.50   -0.017  0.003    0.011
## 6      V6                         T            C 0.94   -0.031  0.006    0.031
##   hdl_se chd_logodds chd_se
## 1  0.004      0.0677 0.0286
## 2  0.004     -0.1625 0.0300
## 3  0.004     -0.1054 0.0310
## 4  0.003     -0.0619 0.0243
## 5  0.003     -0.0834 0.0222
## 6  0.006     -0.1278 0.0667
```

# What each column means

Before any analysis we need to know exactly what each number is. Misreading one column, for example mixing up which allele an effect belongs to, would turn every later result upside down.

| Column | Meaning |
|---|---|
| `variant` | Variant label (V1 to V28) |
| `gene_region` | Gene region, where confirmed from the paper (V2 CELSR2, V3 APOB, V9 APOE-C1-C4-C2) |
| `effect_allele`, `other_allele` | The two versions of the DNA letter. Every effect is **per copy of the effect allele** |
| `eaf` | Effect allele frequency: how common the effect allele is |
| `ldl_beta`, `ldl_se` | Effect of one copy on LDL cholesterol, and its standard error |
| `hdl_beta`, `hdl_se` | Effect of one copy on HDL cholesterol, and its standard error |
| `chd_logodds`, `chd_se` | Effect of one copy on CHD risk (log odds ratio), and its standard error |

A **standard error (SE)** tells us how precise an estimate is. A small SE means the study pinned the effect down well.

## The log scale

In the original study, lipid levels were **natural-log transformed** before analysis. That sounds technical, but it has a friendly meaning: for small values, a beta on the log scale is close to a **percentage change**.

$$
\text{\% change in LDL} = (e^{\beta} - 1) \times 100
$$

The CHD effect is a **log odds ratio**, so $$e^{\beta}$$ turns it back into an odds ratio per copy of the allele.

**Worked by hand for V9** (the APOE region). Its LDL beta is $$0.059$$ and its CHD log odds is $$0.157$$:

$$
(e^{0.059} - 1) \times 100 = (1.0608 - 1) \times 100 = 6.1\% \text{ higher LDL per copy}
$$

$$
e^{0.157} = 1.17 \text{, so the odds of CHD are 17\% higher per copy}
$$


``` r
# Pick out the row for V9.
v9 <- lip[lip$variant == "V9", ]

# Turn the betas into numbers people understand:
#   exp(beta) - 1, times 100  -> % change in LDL
#   exp(log odds)             -> odds ratio for CHD
round(c(LDL_percent_change = (exp(v9$ldl_beta) - 1) * 100,
        CHD_odds_ratio     = exp(v9$chd_logodds)), 2)
```

```
## LDL_percent_change     CHD_odds_ratio 
##               6.08               1.17
```

In words: each copy of the G allele at the APOE region raises LDL by about **6.1%** and raises the odds of CHD by about **17%**. The paper reports the same odds ratio, 1.17 (95% CI 1.10 to 1.24), for this variant.

Notice what this already hints at. The same variant raises LDL *and* raises heart disease. If nothing else links the variant to CHD, LDL is the obvious go-between. The rest of this part is about testing that "if".

# Instrument strength: the F-statistic

## Why strength matters

MR treats each variant as a **genetic instrument**: a natural experiment that nudges the exposure (here, LDL) up or down at conception, like a coin toss nobody chose. The first MR assumption, **relevance**, says the variant must actually move the exposure, and clearly.

A weak instrument is like a blurred photograph. You can still guess what is in it, but you might be confidently wrong. In MR, weak instruments give unstable estimates that are pulled towards the ordinary (confounded) association. So before using a variant, we measure how strong it is.

## The formula

$$
F = \left( \frac{\beta_{\text{exposure}}}{SE_{\text{exposure}}} \right)^2
$$

The rule of thumb is **F > 10** for a strong instrument.

**Worked by hand for V9:**

$$
F = \left( \frac{0.059}{0.004} \right)^2 = 14.75^2 = 217.6
$$

Far above 10. V9 is a very strong instrument for LDL.

**And for V2** (CELSR2): $$F = (0.044 / 0.004)^2 = 11^2 = 121$$. Also strong. (The sign of beta does not matter here, because squaring removes it.)


``` r
# F-statistic for every variant, for LDL and for HDL.
# R works on whole columns at once, so one line does all 28 variants.
lip$F_ldl <- (lip$ldl_beta / lip$ldl_se)^2
lip$F_hdl <- (lip$hdl_beta / lip$hdl_se)^2

# Count how many pass F >= 10. table() counts TRUE and FALSE.
table(LDL_strong = lip$F_ldl >= 10)
```

```
## LDL_strong
## FALSE  TRUE 
##    16    12
```

``` r
table(HDL_strong = lip$F_hdl >= 10)
```

```
## HDL_strong
## FALSE  TRUE 
##    11    17
```


``` r
# Colours we use throughout: teal = strong, grey = weak, red = the F = 10 line.
col_teal <- "#0E7C7B"; col_grey <- "#9CA3AF"; col_red <- "#B91C1C"

# Sort the variants from strongest to weakest, so the bar chart reads left to right.
o <- order(lip$F_ldl, decreasing = TRUE)

# las = 2 turns the variant names on the x-axis sideways so they fit.
par(mar = c(5, 5, 3, 1), las = 2)

# One bar per variant. log = "y" puts the y-axis on a log scale, because F ranges
# from below 1 to over 200. pmax(..., 0.1) stops a zero F from breaking the log scale.
barplot(pmax(lip$F_ldl[o], 0.1), names.arg = lip$variant[o], log = "y", border = NA,
        col = ifelse(lip$F_ldl[o] >= 10, col_teal, col_grey),
        ylab = "F-statistic (log scale)", main = "Instrument strength for LDL cholesterol",
        cex.names = 0.75)

# The dashed red line marks F = 10, the usual cut-off.
abline(h = 10, col = col_red, lwd = 2, lty = 2)
legend("topright", c("Strong (F >= 10)", "Weak (F < 10)", "F = 10"),
       fill = c(col_teal, col_grey, NA), border = NA, lty = c(NA, NA, 2),
       col = c(NA, NA, col_red), lwd = c(NA, NA, 2), bty = "n")
```

![plot of chunk f-plot](MR-in-R-Data-and-Instruments_files/figure-gfm/f-plot-1.png)

**12 of the 28 variants are strong for LDL**, and 17 for HDL. Why so many weak ones? These 28 were chosen because they affect *any* lipid. Some mainly move HDL or triglycerides, so they barely move LDL. That is normal, and it is why we check strength for each exposure separately.

# Check yourself with AI: AI as a biology assistant

AI chatbots explain biology in seconds, but they can also state wrong facts with full confidence. The rule for research: **AI suggests, you verify against a database and your own data.**

**Step 1.** Ask any AI chatbot:

> *What do the APOE, APOB and CELSR2 gene regions do, and which blood lipid does each mainly affect? Answer in 3 lines.*

**Step 2.** Check each claim in the **GWAS Catalog** (<https://www.ebi.ac.uk/gwas>): search the gene name and look at the traits listed.

**Step 3.** Compare with our own data. For the three named regions, which lipid does each variant move most strongly?


``` r
# Keep only the variants with a named gene region (gene_region is not empty "").
check <- lip[lip$gene_region != "", c("variant", "gene_region", "F_ldl", "F_hdl")]

# Round the F values to 1 decimal so the table is easy to read.
check$F_ldl <- round(check$F_ldl, 1)
check$F_hdl <- round(check$F_hdl, 1)
check
```

```
##   variant   gene_region F_ldl F_hdl
## 2      V2        CELSR2 121.0   1.6
## 3      V3          APOB  90.2   0.6
## 9      V9 APOE-C1-C4-C2 217.6  27.6
```

**No AI access?** Audit this example answer instead. It was **written for this exercise and contains two deliberate errors**. Find them using the table above.

> *"APOE helps carry cholesterol in the blood and is strongly linked to LDL cholesterol and to Alzheimer's disease. APOB is the main protein of LDL particles. CELSR2 mainly raises HDL cholesterol, and APOB variants have no effect on LDL."*

<details markdown="1">
<summary><b>Show the answer</b></summary>

The two errors:

1. **CELSR2 mainly affects LDL, not HDL.** V2 has F = 121 for LDL but only 1.6 for HDL.
2. **APOB variants clearly affect LDL.** V3 has F = 90 for LDL.

The statements about APOE and the APOB protein are correct. The lesson: the data in front of you is the final judge, not the AI's confidence.

</details>

# Summary

| Idea | Meaning | Our result |
|---|---|---|
| Instrument | A variant used as nature's coin toss | 28 lipid variants |
| Relevance (F > 10) | The variant must clearly move the exposure | 12 strong for LDL, 17 for HDL |
| Log scale | Lipid betas are close to % change | V9: +6.1% LDL per allele |

**Next chapter:** turning one variant's numbers into a causal estimate.
