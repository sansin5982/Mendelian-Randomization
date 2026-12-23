Chapter 18: Hands-on MR in R (3): Combining Variants with IVW, and Heterogeneity
================

*This chapter runs on its own: the first code block loads the data.*


``` r
# Load the 28 lipid variants (Waterworth et al. 2010) from this book's repository.
url <- "https://raw.githubusercontent.com/sansin5982/Mendelian-Randomization/main/data/lipids_chd_28variants.csv"
lip <- read.csv(url)

# 10% higher lipid = +log(1.1) on the log scale (see Chapter 17).
k <- log(1.1)

# Colours: blue for LDL, orange for HDL, red for the fitted line.
col_ldl <- "#2563EB"; col_hdl <- "#D97706"; col_line <- "#B91C1C"; ink <- "#1F2937"
```

# Why combine variants?

Chapter 17 gave one estimate per variant. Some are precise, some are noisy. We want one overall answer, but we should not give a noisy variant the same say as a precise one.

Think of 28 examiners marking the same exam. Those who mark consistently should count for more than those whose marks jump around. The **inverse-variance weighted (IVW)** estimate does exactly that: it is a weighted average of the Wald ratios, where precise variants get more weight. It is the same idea as a meta-analysis of 28 small studies.

# IVW by hand

## The formula

The weight of each variant is one over the variance of its Wald ratio:

$$
w_j = \frac{1}{SE_j^2} = \left( \frac{\beta_{Xj}}{SE_{Yj}} \right)^2
$$

and the IVW estimate is the weighted average:

$$
\hat\theta_{IVW} = \frac{\sum_j w_j \, \hat\theta_j}{\sum_j w_j}
$$

where $$\hat\theta_j$$ is the Wald ratio of variant $$j$$. A little algebra turns this into a form that needs no Wald ratios at all:

$$
\hat\theta_{IVW} = \frac{\sum_j \beta_{Xj} \beta_{Yj} / SE_{Yj}^2}{\sum_j \beta_{Xj}^2 / SE_{Yj}^2}
$$

## Worked by hand on three strong variants

Before using all 28, let us do it on the three named variants, V2, V3 and V9.

| Variant | $$\beta_X$$ | $$\beta_Y$$ | $$SE_Y$$ | Wald ratio $$\beta_Y/\beta_X$$ | Weight $$(\beta_X/SE_Y)^2$$ |
|---|---|---|---|---|---|
| V2 | −0.044 | −0.1625 | 0.0300 | 3.693 | 2.151 |
| V3 | −0.038 | −0.1054 | 0.0310 | 2.774 | 1.503 |
| V9 | 0.059 | 0.1570 | 0.0306 | 2.661 | 3.718 |

$$
\hat\theta_{IVW} = \frac{(2.151 \times 3.693) + (1.503 \times 2.774) + (3.718 \times 2.661)}{2.151 + 1.503 + 3.718}
= \frac{22.005}{7.371} = 2.985
$$

V9 has the biggest weight, so the answer is pulled closest to its ratio.


``` r
# The three named variants only.
s3 <- lip[lip$variant %in% c("V2", "V3", "V9"), ]

# Wald ratios and weights, exactly as in the table above.
ratio3 <- s3$chd_logodds / s3$ldl_beta
w3     <- (s3$ldl_beta / s3$chd_se)^2

# Weighted average: sum of (weight x ratio) divided by sum of weights.
sum(w3 * ratio3) / sum(w3)
```

```
## [1] 2.985193
```

## Now all 28 variants


``` r
# Wald ratios and weights for all 28 variants.
ratio <- lip$chd_logodds / lip$ldl_beta
w     <- (lip$ldl_beta / lip$chd_se)^2

# Version 1: the weighted average of the Wald ratios.
sum(w * ratio) / sum(w)
```

```
## [1] 2.834214
```

``` r
# Version 2: the simplified formula. Same answer, no ratios needed.
sum(lip$ldl_beta * lip$chd_logodds / lip$chd_se^2) / sum(lip$ldl_beta^2 / lip$chd_se^2)
```

```
## [1] 2.834214
```

Both give **2.834**. There is a third way to see IVW that helps with the plots later: it is the slope of a **weighted regression line through the origin**, with each variant's CHD effect on the y-axis and its LDL effect on the x-axis. In R: `lm(by ~ bx - 1, weights = 1 / byse^2)`. The `- 1` removes the intercept, which forces the line through zero.

# IVW as a reusable function

We want the same calculation for LDL and HDL, plus its uncertainty, so we wrap it in a function. Writing a function once means we cannot make a typo the second time.

The function gives two standard errors:

- **Fixed effect:** assumes every variant estimates exactly the same causal effect, with differences due only to chance.
- **Random effects:** allows real differences between variants. If they disagree more than chance explains, the SE is made bigger to match. This is the safer default, and the one we report.


``` r
ivw <- function(bx, by, byse) {
  # bx = effects on the exposure, by = effects on the outcome, byse = SEs of by
  w      <- 1 / byse^2                              # inverse-variance weights
  est    <- sum(w * bx * by) / sum(w * bx^2)        # the IVW estimate (simplified formula)
  se_fix <- 1 / sqrt(sum(w * bx^2))                 # fixed-effect SE

  # sigma = how spread out the variants are around the line, compared with chance.
  # sigma above 1 means more spread than chance would give.
  sigma  <- summary(lm(by ~ bx - 1, weights = w))$sigma
  se_ran <- se_fix * max(1, sigma)                  # random effects: inflate the SE, never shrink it

  # Cochran's Q and I-squared (explained in the next section).
  Q  <- sum(w * (by - est * bx)^2)
  df <- length(by) - 1

  # Return everything as a named vector, with odds ratios per 10% higher lipid.
  c(estimate = est, se_fixed = se_fix, se_random = se_ran,
    OR10  = exp(est * k),
    lower = exp((est - 1.96 * se_ran) * k),
    upper = exp((est + 1.96 * se_ran) * k),
    p     = 2 * pnorm(-abs(est / se_ran)),
    Q = Q, df = df, Q_p = 1 - pchisq(Q, df), I2 = max(0, (Q - df) / Q))
}

# Run it for LDL and for HDL, and stack the two results into one table.
res <- rbind(LDL = ivw(lip$ldl_beta, lip$chd_logodds, lip$chd_se),
             HDL = ivw(lip$hdl_beta, lip$chd_logodds, lip$chd_se))
round(res, 4)
```

```
##     estimate se_fixed se_random   OR10  lower  upper     p        Q df Q_p
## LDL   2.8342   0.2759    0.5298 1.3101 1.1867 1.4464 0e+00  99.5304 27   0
## HDL  -2.3754   0.2966    0.6777 0.7974 0.7026 0.9050 5e-04 140.9022 27   0
##         I2
## LDL 0.7287
## HDL 0.8084
```

**Reading the results:**

- **LDL:** OR **1.31 (95% CI 1.19 to 1.45)** per 10% higher LDL, p < 0.001. Each 10% higher genetically predicted LDL raises the odds of CHD by about 31%.
- **HDL:** OR **0.80 (0.70 to 0.91)**, p < 0.001. On its face, 10% higher HDL lowers the odds by 20%. Chapter 19 tests whether this survives.
- The random-effects SE is about **twice** the fixed-effect SE (0.530 vs 0.276 for LDL). The variants disagree more than chance alone would explain. The next section measures how much.

# Heterogeneity: do the variants agree?

IVW quietly assumes that every variant measures the same causal effect. If some variants also affect CHD through other routes (pleiotropy), their Wald ratios will scatter far from the rest. So we check how much they disagree.

## Cochran's Q

Q adds up how far each variant's estimate sits from the IVW estimate, weighted by precision:

$$
Q = \sum_j w_j \left( \hat\theta_j - \hat\theta_{IVW} \right)^2
$$

If all variants measured the same effect, Q would be about equal to its **degrees of freedom**, the number of variants minus 1.

**By hand on our three variants** (IVW = 2.985):

$$
Q = 2.151 (3.693 - 2.985)^2 + 1.503 (2.774 - 2.985)^2 + 3.718 (2.661 - 2.985)^2
= 1.078 + 0.067 + 0.391 = 1.54
$$

With 3 variants, df = 2. Q = 1.54 is below 2, so these three agree well.

## I²

$$I^2$$ turns Q into a share: how much of the spread is real disagreement rather than chance.

$$
I^2 = \frac{Q - df}{Q}
$$

(set to 0 if negative). **0 to 25% is low, around 50% moderate, above 75% high.**


``` r
# The heterogeneity columns from our results table.
round(res[, c("Q", "df", "Q_p", "I2")], 4)
```

```
##            Q df Q_p     I2
## LDL  99.5304 27   0 0.7287
## HDL 140.9022 27   0 0.8084
```

For all 28 variants:

$$
I^2_{\text{LDL}} = \frac{99.53 - 27}{99.53} = 0.73
\qquad
I^2_{\text{HDL}} = \frac{140.90 - 27}{140.90} = 0.81
$$

**Both are high.** The variants do not all estimate the same effect. Possible reasons are pleiotropy, or a true effect that differs between biological pathways. High heterogeneity is a warning sign. It does not tell us the answer is wrong, but it tells us to run the sensitivity checks in Chapter 19, especially for HDL.

# The MR scatter plot

The scatter plot is the standard MR picture. Each point is a variant: its effect on the lipid (x) against its effect on CHD (y). The crosses are 95% confidence intervals, and bigger points are more precise. **The slope of the red line is the IVW estimate.** If the lipid causes CHD, the points should lie along a line through the origin.


``` r
# Two panels side by side: LDL on the left, HDL on the right.
par(mfrow = c(1, 2), mar = c(5, 5, 3, 1), las = 1)

for (lp in c("LDL", "HDL")) {
  # Pick the right columns for this lipid, e.g. "ldl_beta" and "ldl_se".
  bx   <- lip[[paste0(tolower(lp), "_beta")]]
  bxse <- lip[[paste0(tolower(lp), "_se")]]
  by   <- lip$chd_logodds
  byse <- lip$chd_se
  cl   <- if (lp == "LDL") col_ldl else col_hdl

  # Empty plot, wide enough to fit every confidence interval.
  plot(bx, by, type = "n",
       xlim = range(c(bx - 1.96 * bxse, bx + 1.96 * bxse)),
       ylim = range(c(by - 1.96 * byse, by + 1.96 * byse)),
       xlab = paste("Variant effect on log", lp), ylab = "Variant effect on CHD (log odds)",
       main = paste(lp, "cholesterol -> coronary heart disease"))
  abline(h = 0, v = 0, lty = 3, col = "grey60")        # zero lines

  # Horizontal and vertical 95% CI bars (faded with adjustcolor so points stand out).
  segments(bx - 1.96 * bxse, by, bx + 1.96 * bxse, by, col = adjustcolor(cl, 0.35))
  segments(bx, by - 1.96 * byse, bx, by + 1.96 * byse, col = adjustcolor(cl, 0.35))

  # The points: bigger = more precise CHD estimate (smaller SE).
  points(bx, by, pch = 21, bg = cl, col = "white", cex = 0.8 + 1.6 * (1 / byse) / max(1 / byse))

  # The IVW line through the origin: intercept 0, slope = IVW estimate.
  abline(0, res[lp, "estimate"], col = col_line, lwd = 3)
  legend("topleft", sprintf("IVW: OR %.2f per 10%% higher %s", res[lp, "OR10"], lp),
         col = col_line, lwd = 3, bty = "n")
}
```

![plot of chunk scatter](MR-in-R-IVW-and-Heterogeneity_files/figure-gfm/scatter-1.png)

**LDL:** the points follow the line fairly well, sloping upwards. **HDL:** the line slopes down, but the points scatter widely around it, and several HDL-raising variants sit far from the line. That spread is the high I² we just measured.

# The two results side by side


``` r
par(mfrow = c(1, 1), mar = c(5, 8, 3, 2), las = 1)

# One square per lipid at its odds ratio; LDL on the top row (y = 2), HDL below (y = 1).
plot(res[, "OR10"], 2:1, log = "x", xlim = c(0.6, 1.7), ylim = c(0.5, 2.5),
     yaxt = "n", xaxt = "n", ylab = "", pch = 15, cex = 2, col = c(col_ldl, col_hdl),
     xlab = "Odds ratio for CHD per 10% higher lipid (log scale)", main = "IVW causal estimates")

# The 95% confidence intervals.
segments(res[, "lower"], 2:1, res[, "upper"], 2:1, lwd = 4, col = c(col_ldl, col_hdl))

axis(1, at = c(0.6, 0.8, 1, 1.25, 1.5))
abline(v = 1, lty = 2, col = ink)                      # no effect
axis(2, at = 2:1, labels = c("LDL-C", "HDL-C"))

# Write the numbers above each estimate.
text(res[, "OR10"], 2:1 + 0.25, cex = 0.9,
     sprintf("OR %.2f (95%% CI %.2f to %.2f)", res[, "OR10"], res[, "lower"], res[, "upper"]))
```

![plot of chunk or-plot](MR-in-R-IVW-and-Heterogeneity_files/figure-gfm/or-plot-1.png)

**One assumption to remember in two-sample MR:** the lipid effects and the CHD effects should come from *different* people drawn from the *same* population. If the two samples overlap a lot, results can drift back towards the ordinary, confounded association.

# Check yourself with AI: test AI-written code against a known answer

AI can write code in seconds, but **code that runs is not code that is right**. A function passes only if it reproduces a known result. We now have one: the IVW estimate for LDL is **2.834**.

**Step 1.** Ask any AI chatbot:

> *Write an R function in base R that computes the inverse-variance weighted (IVW) Mendelian randomization estimate from vectors bx, by and byse.*

**Step 2.** Paste its function below in place of `ivw_from_ai`, run it on our data, and compare with 2.834.

**No AI access?** Test this example. It was **written for this exercise and contains one deliberate bug**.


``` r
# A function "written by AI". Run it and see whether it passes.
ivw_from_ai <- function(bx, by, byse) {
  w <- 1 / byse                                   # weights
  sum(w * bx * by) / sum(w * bx^2)
}

ai_result  <- ivw_from_ai(lip$ldl_beta, lip$chd_logodds, lip$chd_se)
our_result <- res["LDL", "estimate"]
round(c(AI = ai_result, course = our_result), 3)
```

```
##     AI course 
##  2.693  2.834
```

``` r
# all.equal() checks whether two numbers match (allowing tiny rounding differences).
# isTRUE() turns its answer into a clean TRUE or FALSE. unname() drops the label.
isTRUE(all.equal(ai_result, unname(our_result)))
```

```
## [1] FALSE
```

<details markdown="1">
<summary><b>Show the answer</b></summary>

It **fails**: it gives 2.693 instead of 2.834. The bug is the weight. It uses `1 / byse`, but inverse-**variance** weighting needs `1 / byse^2`, because variance = SE². The code runs without any error message, which is exactly why testing against a known answer matters.

**Lesson:** before using any script, AI-written or not, check that it reproduces a published or hand-calculated result.

</details>

# Summary

| Idea | Meaning | Our result |
|---|---|---|
| IVW | Precision-weighted average of Wald ratios | LDL OR 1.31 (1.19 to 1.45) per 10% higher |
| Fixed vs random effects | Random effects allows real differences between variants | Random SE about 2× fixed |
| Heterogeneity | Do the variants agree? Q and I² | I² 73% (LDL), 81% (HDL): high |
| HDL | Looks protective by IVW | OR 0.80 (0.70 to 0.91), tested in Chapter 19 |

**Next chapter:** what if some variants are invalid? Three methods that relax IVW's assumption.
