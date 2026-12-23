Chapter 17: Hands-on MR in R (2): One Variant, One Causal Estimate
================

*This chapter runs on its own: the first code block loads the data.*


``` r
# Load the 28 lipid variants (Waterworth et al. 2010) from this book's repository.
url <- "https://raw.githubusercontent.com/sansin5982/Mendelian-Randomization/main/data/lipids_chd_28variants.csv"
lip <- read.csv(url)

# F-statistic for LDL, from Chapter 16: (beta / SE)^2.
lip$F_ldl <- (lip$ldl_beta / lip$ldl_se)^2

# Colours used in the plots.
col_teal <- "#0E7C7B"; col_grey <- "#9CA3AF"
```

# The idea: the Wald ratio

We now have a strong variant, V9, that raises LDL and also raises CHD risk. If V9 affects CHD **only through LDL**, then we can work out how much CHD risk comes from each unit of LDL. That is a causal estimate, from one gene.

Think of a salary rise you did not choose. Suppose a 6% salary rise always leads to a 16% bigger house budget. Then each 1% of salary is worth about 2.7% of house budget. The gene is that salary rise: it was handed out at conception, not chosen, so it is not tangled up with lifestyle the way ordinary cholesterol levels are.

## The formula

If a variant changes the exposure by $$\beta_X$$ and the outcome by $$\beta_Y$$:

$$
\text{Wald ratio} = \frac{\beta_Y}{\beta_X}
\qquad\qquad
SE \approx \frac{SE_Y}{\lvert \beta_X \rvert}
$$

- $$\beta_X$$ = the variant's effect on LDL (`ldl_beta`)
- $$\beta_Y$$ = the variant's effect on CHD (`chd_logodds`)
- $$SE_Y$$ = the standard error of the CHD effect (`chd_se`)

The SE formula is the simple "first-order" version. It treats $$\beta_X$$ as known exactly, which is reasonable when the instrument is strong.

# Worked by hand for V9

$$
\text{Wald ratio} = \frac{0.157}{0.059} = 2.661
\qquad
SE = \frac{0.0306}{0.059} = 0.519
$$

So each one-unit increase in log LDL raises the log odds of CHD by 2.661.

## Making the number readable

"One unit of log LDL" means LDL multiplied by $$e = 2.72$$, a 172% increase. Nobody's LDL changes that much, so the raw number is hard to picture. We rescale to something clinical: **10% higher LDL**.

A 10% rise on the log scale is $$\log(1.1) = 0.0953$$. So:

$$
\text{OR per 10\% higher LDL} = e^{2.661 \times 0.0953} = e^{0.2536} = 1.29
$$

And the 95% confidence interval, built on the log scale and then turned back:

$$
\text{lower} = e^{(2.661 - 1.96 \times 0.519) \times 0.0953} = e^{0.1567} = 1.17
$$

$$
\text{upper} = e^{(2.661 + 1.96 \times 0.519) \times 0.0953} = e^{0.3506} = 1.42
$$


``` r
v9 <- lip[lip$variant == "V9", ]

# Wald ratio = effect on CHD / effect on LDL, and its first-order SE.
wald    <- v9$chd_logodds / v9$ldl_beta
wald_se <- v9$chd_se / abs(v9$ldl_beta)
round(c(wald = wald, se = wald_se), 3)
```

```
##  wald    se 
## 2.661 0.519
```

``` r
# k = how much "10% higher" is on the log scale.
k <- log(1.1)

# Odds ratio per 10% higher LDL, with its 95% CI.
round(c(OR_per_10pct = exp(wald * k),
        lower        = exp((wald - 1.96 * wald_se) * k),
        upper        = exp((wald + 1.96 * wald_se) * k)), 3)
```

```
## OR_per_10pct        lower        upper 
##        1.289        1.170        1.420
```

**Using V9 alone, each 10% higher LDL raises the odds of CHD by about 29%** (OR 1.29, 95% CI 1.17 to 1.42).

# One estimate from every strong variant

One variant is one witness. A single witness can be wrong, for example if V9 also affected CHD through some route other than LDL (that is called **pleiotropy**). If LDL truly causes CHD, then *every* valid variant should point the same way, even though each one acts through different biology.

So we compute a Wald ratio for every strong variant and line them up.


``` r
# Wald ratio and its SE for all 28 variants at once.
lip$ratio    <- lip$chd_logodds / lip$ldl_beta
lip$ratio_se <- lip$chd_se / abs(lip$ldl_beta)

# Keep the 12 strong instruments (F >= 10) and sort them by their estimate.
s <- lip[lip$F_ldl >= 10, ]
s <- s[order(s$ratio), ]

# Odds ratio per 10% higher LDL, with lower and upper 95% limits.
s$OR10 <- exp(s$ratio * k)
s$lo   <- exp((s$ratio - 1.96 * s$ratio_se) * k)
s$hi   <- exp((s$ratio + 1.96 * s$ratio_se) * k)

# "clear" = the confidence interval does not include 1 (no effect).
clear <- s$lo > 1 | s$hi < 1
n <- nrow(s)

par(mar = c(5, 10, 3, 2), las = 1)

# type = "n" sets up the axes without drawing points yet.
plot(s$OR10, 1:n, log = "x", xlim = range(c(s$lo, s$hi)), yaxt = "n", ylab = "", type = "n",
     xlab = "Odds ratio for CHD per 10% higher LDL (log scale)",
     main = "One causal estimate per strong variant")
abline(v = 1, lty = 2)                           # the "no effect" line

# The confidence interval for each variant: teal if clear, grey if not.
segments(s$lo, 1:n, s$hi, 1:n, lwd = 3, col = ifelse(clear, col_teal, col_grey))

# The estimate as a dot. Bigger dot = stronger instrument.
points(s$OR10, 1:n, pch = 21, bg = ifelse(clear, col_teal, col_grey), col = "white",
       cex = 1 + 2 * sqrt(s$F_ldl / max(s$F_ldl)))

# Label each row with the variant, and its gene region where known.
axis(2, at = 1:n, cex.axis = 0.75,
     labels = ifelse(s$gene_region == "", s$variant, paste0(s$variant, " (", s$gene_region, ")")))
legend("bottomright", c("95% CI excludes 1", "95% CI includes 1", "Point size = strength"),
       pch = c(21, 21, NA), pt.bg = c(col_teal, col_grey, NA), col = "white", bty = "n", cex = 0.85)
```

![plot of chunk wald-all](MR-in-R-Wald-Ratio_files/figure-gfm/wald-all-1.png)

``` r
sum(s$OR10 > 1)   # how many point towards harm
```

```
## [1] 11
```

``` r
sum(clear)        # how many have a CI that excludes 1
```

```
## [1] 8
```

**11 of the 12 strong variants point towards LDL increasing CHD risk, and 8 have confidence intervals that exclude 1.** These variants sit in different genes and work through different biology, yet they tell the same story. That agreement is the first sign of a real causal effect.

# Summary

| Idea | Meaning | Our result |
|---|---|---|
| Wald ratio | Outcome effect ÷ exposure effect | V9: 2.661 per unit log LDL |
| Rescaling | Report per 10% higher LDL, not per log unit | V9: OR 1.29 (1.17 to 1.42) |
| Consistency | Valid variants should agree | 11 of 12 point towards harm |

**Next chapter:** combining all variants into one estimate, and checking whether they truly agree.
