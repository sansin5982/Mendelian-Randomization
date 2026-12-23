Chapter 19: Hands-on MR in R (4): Sensitivity Analyses
================

*This chapter runs on its own: the first code block loads the data.*


``` r
# Load the 28 lipid variants (Waterworth et al. 2010) from this book's repository.
url <- "https://raw.githubusercontent.com/sansin5982/Mendelian-Randomization/main/data/lipids_chd_28variants.csv"
lip <- read.csv(url)

k <- log(1.1)                                    # 10% higher lipid on the log scale

# One colour per method, used in every plot of this chapter.
col_ivw <- "#2563EB"; col_egg <- "#D97706"; col_wm <- "#15803D"; col_pt <- "#6B7280"; ink <- "#1F2937"
```

# Why we need more than IVW

IVW gives a valid answer only if **every** variant is a valid instrument: it must affect CHD only through the lipid. Chapter 18 found high heterogeneity, a hint that some variants break this rule. A variant that affects CHD through another route is called **pleiotropic**.

We cannot know for sure which variants are valid. So instead we ask: *does the answer change if we relax the assumption?* We use three methods, each with a different weakness:

| Method | Gives a valid answer when… | Idea |
|---|---|---|
| **IVW** | **All** variants are valid | Weighted average of Wald ratios |
| **MR-Egger** | Pleiotropic effects are unrelated to instrument strength (the "InSIDE" assumption) | Regression line **with an intercept**; the intercept measures average pleiotropy |
| **Weighted median** | At least **half the weight** comes from valid variants | The middle Wald ratio, weighted by precision |

Think of three witnesses, each with a different blind spot. If all three tell the same story, you believe it. If one tells a very different story, you look harder.

# MR-Egger: allowing an intercept

## The idea

IVW is a regression line forced through the origin. That makes sense if a variant with no effect on LDL has no effect on CHD either. But if variants also shift CHD through other routes, then even at zero LDL effect, the CHD effect would sit above or below zero on average.

MR-Egger lets the line have an **intercept**:

$$
\beta_{Yj} = \beta_0 + \theta \, \beta_{Xj}
$$

- $$\theta$$ (the slope) is the causal estimate, corrected for pleiotropy.
- $$\beta_0$$ (the intercept) is the **average pleiotropic effect**. If it is clearly different from zero, there is **directional pleiotropy**.

## One important step: orientation

An intercept only makes sense if every variant is coded in the same direction. So first we flip each variant so that its effect on the lipid is positive. Flipping means changing the sign of **both** its lipid effect and its CHD effect, which is the same as just counting the other allele. Nothing about the biology changes.

For example, V2 has LDL beta $$-0.044$$ and CHD effect $$-0.1625$$. After flipping: $$+0.044$$ and $$+0.1625$$.

# Weighted median: the middle witness

## The idea

Sort the 28 Wald ratios from smallest to largest, and give each its IVW weight. Then walk along them, adding up the weights, until you reach half the total. The ratio sitting there is the **weighted median**.

Why is this robust? A median ignores how extreme the outliers are. Even if almost half the weight comes from invalid variants, the middle stays with the valid ones.

## Worked by hand for LDL

Here is the middle part of the sorted list (weights scaled to add up to 1). The column $$p$$ is the running total at each variant's midpoint: the total of all weights before it, plus half its own weight.

| Variant | Wald ratio | Weight | Running total $$p$$ |
|---|---|---|---|
| V1 | 2.604 | 0.063 | 0.200 |
| **V9** | **2.661** | **0.283** | **0.373** |
| **V4** | **2.691** | **0.068** | **0.549** |
| V3 | 2.774 | 0.114 | 0.640 |

The 50% point falls between V9 ($$p = 0.373$$) and V4 ($$p = 0.549$$). We go the right share of the way from one to the other:

$$
\text{share} = \frac{0.5 - 0.373}{0.549 - 0.373} = \frac{0.127}{0.176} = 0.72
$$

$$
\text{weighted median} = 2.661 + 0.72 \times (2.691 - 2.661) = 2.661 + 0.022 = 2.683
$$

There is no simple formula for its standard error, so we use a **bootstrap**: we re-draw every variant's effects 1000 times from their own uncertainty, recompute the weighted median each time, and take the spread of those 1000 answers as the SE.

# The three methods as R functions

Each function takes the variant effects and returns an estimate and its SE. Read the comments line by line; every step matches a formula above.


``` r
# ---- IVW (random effects), the same as Chapter 18 ----
ivw_est <- function(bx, by, byse) {
  w     <- 1 / byse^2
  est   <- sum(w * bx * by) / sum(w * bx^2)
  sigma <- summary(lm(by ~ bx - 1, weights = w))$sigma
  c(est = est, se = max(1, sigma) / sqrt(sum(w * bx^2)))
}

# ---- MR-Egger ----
egger <- function(bx, by, byse) {
  # Orientation: flip every variant so its exposure effect is positive.
  s  <- sign(bx)              # +1 or -1 for each variant
  bx <- abs(bx)               # exposure effects, now all positive
  by <- by * s                # flip the outcome effect the same way

  # Weighted regression WITH an intercept (no "- 1" this time).
  fit   <- lm(by ~ bx, weights = 1 / byse^2)
  cf    <- summary(fit)$coefficients
  sigma <- summary(fit)$sigma

  # Standard errors on the random-effects scale, as for IVW: never smaller than fixed effect.
  se <- unname(cf[, 2] / sigma * max(1, sigma))

  c(slope = cf[2, 1], slope_se = se[2],
    intercept = cf[1, 1], intercept_se = se[1],
    intercept_p = 2 * pnorm(-abs(cf[1, 1] / se[1])))
}

# ---- Weighted median: the point estimate ----
wmedian_point <- function(bx, by, byse) {
  b <- by / bx                          # Wald ratios
  w <- (bx / byse)^2                    # their IVW weights
  o <- order(b); b <- b[o]              # sort the ratios from smallest to largest
  w <- w[o] / sum(w)                    # weights in the same order, scaled to add up to 1
  p <- cumsum(w) - 0.5 * w              # running total at each variant's midpoint
  j <- max(which(p < 0.5))              # the last variant below 50%
  # Go the right share of the way to the next variant (the "share" in the hand calculation).
  b[j] + (b[j + 1] - b[j]) * (0.5 - p[j]) / (p[j + 1] - p[j])
}

# ---- Weighted median: estimate plus bootstrap SE ----
wmedian <- function(bx, bxse, by, byse, nboot = 1000) {
  # rnorm() draws new values around each beta, using its own SE.
  # replicate() repeats this nboot times and keeps the weighted median each time.
  boot <- replicate(nboot, wmedian_point(rnorm(length(bx), bx, bxse),
                                         rnorm(length(by), by, byse), byse))
  c(est = wmedian_point(bx, by, byse), se = sd(boot))
}

# ---- Run all three and make one tidy table ----
run_all <- function(bx, bxse, by, byse) {
  i <- ivw_est(bx, by, byse)
  e <- egger(bx, by, byse)
  m <- wmedian(bx, bxse, by, byse)
  t <- data.frame(method   = c("IVW", "MR-Egger", "Weighted median"),
                  estimate = c(i["est"], e["slope"], m["est"]),
                  se       = c(i["se"], e["slope_se"], m["se"]))
  # Odds ratio per 10% higher lipid, 95% CI and p-value for each method.
  t$OR10  <- exp(t$estimate * k)
  t$lower <- exp((t$estimate - 1.96 * t$se) * k)
  t$upper <- exp((t$estimate + 1.96 * t$se) * k)
  t$p     <- 2 * pnorm(-abs(t$estimate / t$se))
  list(table = t, egger = e)
}
```

# Do the three methods agree?


``` r
# The bootstrap uses random numbers. set.seed() fixes them, so you get
# exactly the same SE every time you run this.
set.seed(2026)

ldl <- run_all(lip$ldl_beta, lip$ldl_se, lip$chd_logodds, lip$chd_se)
hdl <- run_all(lip$hdl_beta, lip$hdl_se, lip$chd_logodds, lip$chd_se)

# Stack LDL and HDL into one table and round the numbers.
tab <- rbind(cbind(lipid = "LDL", ldl$table), cbind(lipid = "HDL", hdl$table))
tab[, 3:8] <- round(tab[, 3:8], 3)
tab
```

```
##   lipid          method estimate    se  OR10 lower upper     p
## 1   LDL             IVW    2.834 0.530 1.310 1.187 1.446 0.000
## 2   LDL        MR-Egger    3.253 0.770 1.363 1.181 1.574 0.000
## 3   LDL Weighted median    2.683 0.415 1.291 1.195 1.395 0.000
## 4   HDL             IVW   -2.375 0.678 0.797 0.703 0.905 0.000
## 5   HDL        MR-Egger   -0.492 1.057 0.954 0.783 1.163 0.642
## 6   HDL Weighted median   -1.822 0.640 0.841 0.746 0.947 0.004
```

**LDL: all three agree.** Per 10% higher LDL: IVW OR **1.31** (1.19 to 1.45), MR-Egger **1.36** (1.18 to 1.57), weighted median **1.29** (1.20 to 1.40). All clearly above 1. The weighted median of 2.683 matches our hand calculation.

**HDL: they do not.** IVW OR **0.80** (0.70 to 0.91) and weighted median **0.84** (0.75 to 0.95) suggest protection, but **MR-Egger gives 0.95 (0.78 to 1.16)**, which includes 1.

# The MR-Egger intercept: a test for pleiotropy


``` r
round(rbind(LDL = ldl$egger, HDL = hdl$egger), 4)
```

```
##       slope slope_se intercept intercept_se intercept_p
## LDL  3.2529   0.7701   -0.0115       0.0152      0.4505
## HDL -0.4917   1.0570   -0.0431       0.0194      0.0261
```

- **LDL:** intercept −0.012, **p = 0.45**. No evidence of directional pleiotropy.
- **HDL:** intercept −0.043, **p = 0.026**. Evidence that HDL variants affect CHD through other routes. A likely route: many HDL variants also change triglycerides or LDL. So the IVW "protective" estimate for HDL is probably biased.

# Picture: all three lines on the scatter plot


``` r
par(mfrow = c(1, 2), mar = c(5, 5, 3, 1), las = 1)

for (lp in c("LDL", "HDL")) {
  bx <- lip[[paste0(tolower(lp), "_beta")]]
  by <- lip$chd_logodds

  # Orient the points the same way MR-Egger does, so all three lines fit the same picture.
  s <- sign(bx); bx <- abs(bx); by <- by * s
  r <- if (lp == "LDL") ldl else hdl

  plot(bx, by, pch = 21, bg = col_pt, col = "white", cex = 1.3,
       xlab = paste("Variant effect on log", lp, "(oriented)"),
       ylab = "Variant effect on CHD (log odds)",
       main = paste(lp, "cholesterol -> CHD: three methods"))
  abline(h = 0, lty = 3, col = "grey60")

  # abline(intercept, slope): IVW and weighted median go through 0; MR-Egger has its own intercept.
  abline(0, r$table$estimate[1], col = col_ivw, lwd = 3)
  abline(r$egger["intercept"], r$egger["slope"], col = col_egg, lwd = 3, lty = 2)
  abline(0, r$table$estimate[3], col = col_wm, lwd = 3, lty = 4)
  legend("topleft", c("IVW", "MR-Egger", "Weighted median"),
         col = c(col_ivw, col_egg, col_wm), lwd = 3, lty = c(1, 2, 4), bty = "n")
}
```

![plot of chunk three-lines](MR-in-R-Sensitivity-Analyses_files/figure-gfm/three-lines-1.png)

For LDL the three lines nearly overlap. For HDL the MR-Egger line (orange, dashed) starts below zero and is almost flat: once pleiotropy is allowed for, very little causal slope is left.

# Picture: the sensitivity forest plot


``` r
# Six rows: LDL methods at y = 7, 6, 5 and HDL methods at y = 3, 2, 1 (a gap at 4).
y    <- c(7:5, 3:1)
cols <- rep(c(col_ivw, col_egg, col_wm), 2)

# Wide right margin (9) to write the numbers there.
par(mfrow = c(1, 1), mar = c(5, 12, 3, 9), las = 1)
plot(tab$OR10, y, log = "x", xlim = c(0.65, 1.7), ylim = c(0.5, 7.5), yaxt = "n", xaxt = "n",
     ylab = "", pch = 15, cex = 1.8, col = cols,
     xlab = "Odds ratio for CHD per 10% higher lipid (log scale)",
     main = "Sensitivity analyses: do the methods agree?")
segments(tab$lower, y, tab$upper, y, lwd = 4, col = cols)     # 95% CIs
axis(1, at = c(0.7, 0.8, 0.9, 1, 1.2, 1.4, 1.6))
abline(v = 1, lty = 2, col = ink)                             # no effect
abline(h = 4, col = "grey80")                                 # line between LDL and HDL
axis(2, at = y, labels = paste(tab$lipid, "|", tab$method), cex.axis = 0.9)

# mtext() writes in the margin: the OR and CI for each row, on the right (side = 4).
mtext(sprintf("%.2f (%.2f-%.2f)", tab$OR10, tab$lower, tab$upper),
      side = 4, at = y, las = 1, line = 0.5, cex = 0.8)
```

![plot of chunk forest](MR-in-R-Sensitivity-Analyses_files/figure-gfm/forest-1.png)

# Leave-one-out and the funnel plot

Two more checks, for two different worries.

**Worry 1: is one single variant driving everything?** *Leave-one-out* repeats IVW 28 times, each time dropping one variant. If one variant drives the result, removing it will move the estimate a lot.

**Worry 2: is the pleiotropy one-sided?** The *funnel plot* shows each variant's estimate against its precision. Without directional pleiotropy, points spread evenly on both sides of the overall estimate, narrowing as precision rises, like an upside-down funnel. Only strong instruments are shown, because weak ones give wild ratios.


``` r
# sapply() loops over variants 1 to 28. For each i, bx[-i] means "all variants except i".
loo <- function(bx, by, byse) sapply(seq_along(bx), function(i) ivw_est(bx[-i], by[-i], byse[-i])["est"])

# Convert each leave-one-out estimate to an OR per 10% higher lipid.
loo_ldl <- exp(loo(lip$ldl_beta, lip$chd_logodds, lip$chd_se) * k)
loo_hdl <- exp(loo(lip$hdl_beta, lip$chd_logodds, lip$chd_se) * k)

# The smallest and largest OR seen when one variant is removed.
round(rbind(LDL = range(loo_ldl), HDL = range(loo_hdl)), 3)
```

```
##      [,1]  [,2]
## LDL 1.284 1.320
## HDL 0.757 0.822
```


``` r
# Funnel plot for LDL: strong instruments only.
st    <- (lip$ldl_beta / lip$ldl_se)^2 >= 10
ratio <- lip$chd_logodds[st] / lip$ldl_beta[st]     # Wald ratios
prec  <- abs(lip$ldl_beta[st]) / lip$chd_se[st]     # precision = 1 / SE of the ratio
ivw_l <- ldl$table$estimate[1]                       # the overall IVW estimate

par(mfrow = c(1, 2), mar = c(5, 5, 3, 1), las = 1)
plot(ratio, prec, pch = 21, cex = 1.5, col = "white",
     bg = ifelse(ratio > ivw_l, col_egg, col_ivw),
     xlab = "Wald ratio (LDL -> CHD)", ylab = "Precision (1 / SE)",
     main = "Funnel plot: LDL, strong variants")
abline(v = ivw_l, col = ink, lwd = 2)
legend("topright", c("Above IVW", "Below IVW"), pch = 21,
       pt.bg = c(col_egg, col_ivw), col = "white", bty = "n")

# Leave-one-out for HDL: one dot per removed variant.
plot(loo_hdl, 1:28, pch = 21, bg = col_egg, col = "white", cex = 1.3, yaxt = "n", ylab = "",
     xlim = c(0.7, 1.05), xlab = "HDL: OR per 10% higher, one variant removed",
     main = "Leave-one-out: HDL")
axis(2, at = 1:28, labels = lip$variant, cex.axis = 0.55)
abline(v = 1, lty = 2, col = ink)
```

![plot of chunk funnel-loo](MR-in-R-Sensitivity-Analyses_files/figure-gfm/funnel-loo-1.png)

**No single variant drives the results.** With one variant removed, LDL stays between **1.28 and 1.32**, and HDL between **0.76 and 0.82**. So HDL's problem is not one bad variant. It is **pleiotropy spread across many variants**, which leave-one-out cannot detect but MR-Egger can. The LDL funnel has points on both sides of the IVW line.

# Summary

| Check | What it asks | LDL | HDL |
|---|---|---|---|
| MR-Egger slope | Causal effect, allowing pleiotropy | OR 1.36 (1.18 to 1.57) | OR 0.95 (0.78 to 1.16) |
| MR-Egger intercept | Is there directional pleiotropy? | No (p = 0.45) | Yes (p = 0.026) |
| Weighted median | Robust if half the weight is valid | OR 1.29 (1.20 to 1.40) | OR 0.84 (0.75 to 0.95) |
| Leave-one-out | Does one variant drive it? | No | No |
| **Verdict** | | **Robust** | **Not robust** |

**Next chapter:** reporting these results honestly, and using AI to check the write-up.
