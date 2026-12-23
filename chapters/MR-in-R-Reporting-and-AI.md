Chapter 20: Hands-on MR in R (5): Reporting the Results, with AI as a Checker
================

*This chapter runs on its own: the first code block loads the data and recomputes the Chapter 19 results.*


``` r
# Load the 28 lipid variants (Waterworth et al. 2010) from this book's repository.
url <- "https://raw.githubusercontent.com/sansin5982/Mendelian-Randomization/main/data/lipids_chd_28variants.csv"
lip <- read.csv(url)
k <- log(1.1)                                    # 10% higher lipid on the log scale

# The same three methods as Chapter 19 (see that chapter for the line-by-line explanation).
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

# Recompute the results with the same random seed, so the numbers match Chapter 19.
set.seed(2026)
ldl <- run_all(lip$ldl_beta, lip$ldl_se, lip$chd_logodds, lip$chd_se)
hdl <- run_all(lip$hdl_beta, lip$hdl_se, lip$chd_logodds, lip$chd_se)
tab <- rbind(cbind(lipid = "LDL", ldl$table), cbind(lipid = "HDL", hdl$table))
tab[, 3:8] <- round(tab[, 3:8], 3)
```

# Why reporting needs its own chapter

An MR analysis is only as useful as its write-up. Readers cannot rerun your code in their heads. They rely on your paragraph to tell them what was done, what was found, and how sure we can be. Two things go wrong again and again: **numbers copied wrongly**, and **claims stronger than the evidence**. Both are easy to miss, and both are exactly what a good reviewer catches.

The standard checklist for writing up MR studies is **STROBE-MR** (Skrivankova et al. 2021, *JAMA*). It asks you to state, among other things, the data sources, how instruments were chosen, the main method, the sensitivity analyses, and the assumptions that could fail.

This chapter uses AI in two roles: as a **critical reviewer** of our results, and as a **draft writer** whose paragraph we audit.

# Check yourself with AI: AI as a critical reviewer

A good reviewer looks for alternative explanations and overstated claims. AI can play that role quickly, **as long as you check each of its points against your results**.

**Step 1.** Print the results table below and give it to any AI chatbot with this prompt:

> *Act as a critical journal reviewer. Here are Mendelian randomization results for LDL and HDL cholesterol on coronary heart disease (IVW, MR-Egger with intercept, weighted median, I²). List the three most important weaknesses and say which conclusions are not justified.*

**Step 2.** For each point the AI makes, check whether our data actually supports it.


``` r
# Keep the columns a reviewer needs: odds ratio, CI and p-value per method.
review_table <- tab[, c("lipid", "method", "OR10", "lower", "upper", "p")]

# Add the MR-Egger intercept p-value for each lipid (the same for all 3 rows of a lipid).
review_table$egger_intercept_p <- c(rep(round(ldl$egger["intercept_p"], 3), 3),
                                    rep(round(hdl$egger["intercept_p"], 3), 3))

# Add I-squared from Chapter 18 (0.73 for LDL, 0.81 for HDL).
review_table$I2 <- c(rep(0.73, 3), rep(0.81, 3))
review_table
```

```
##   lipid          method  OR10 lower upper     p egger_intercept_p   I2
## 1   LDL             IVW 1.310 1.187 1.446 0.000             0.451 0.73
## 2   LDL        MR-Egger 1.363 1.181 1.574 0.000             0.451 0.73
## 3   LDL Weighted median 1.291 1.195 1.395 0.000             0.451 0.73
## 4   HDL             IVW 0.797 0.703 0.905 0.000             0.026 0.81
## 5   HDL        MR-Egger 0.954 0.783 1.163 0.642             0.026 0.81
## 6   HDL Weighted median 0.841 0.746 0.947 0.004             0.026 0.81
```

<details markdown="1">
<summary><b>Show what a good critique should catch</b></summary>

Check the AI's answer against this list:

1. **HDL causality is not supported.** The MR-Egger intercept p = 0.026, and the MR-Egger estimate includes 1.
2. **High heterogeneity** (I² 73% and 81%) means not all variants are valid instruments.
3. **The variants affect several lipids.** Many HDL variants also change LDL or triglycerides. *Multivariable MR*, which estimates each lipid's effect while holding the others fixed, would separate them.
4. **Instrument strength:** 16 of the 28 variants are weak instruments for LDL.
5. **Population:** the effects come from European-ancestry studies and may not transfer to other populations, including South Asians.

If the AI missed a point, or claimed something our data does not show, that is the lesson: **use AI to widen your search for weaknesses, not to decide them.**

</details>

# Check yourself with AI: audit an AI-drafted results paragraph

**Step 1.** Ask an AI to draft the results paragraph from the table above, following the STROBE-MR guideline.

**Step 2.** Check **every number** against your R output, and mark any claim the data does not support.

**No AI access?** Audit this draft. It was **written for this exercise and contains three deliberate errors**.

> *"Using 28 genetic variants, genetically predicted LDL cholesterol was associated with higher CHD risk (IVW OR 1.41 per 10% higher LDL, 95% CI 1.19–1.45), consistent across MR-Egger and weighted median. Genetically predicted HDL cholesterol was protective (IVW OR 0.80, 95% CI 0.70–0.91), confirming HDL as a causal protective factor. There was no evidence of pleiotropy."*

<details markdown="1">
<summary><b>Show the answer</b></summary>

The three errors:

1. **Wrong number.** The IVW OR for LDL is **1.31**, not 1.41. A quick check catches it: 1.41 does not even fit inside its own confidence interval (1.19 to 1.45 should contain the estimate near its middle).
2. **Overstated claim.** HDL is **not** confirmed as protective. MR-Egger finds directional pleiotropy and its estimate includes 1.
3. **False statement.** There **was** evidence of pleiotropy, for HDL (MR-Egger intercept p = 0.026).

</details>

# The corrected paragraph

> *Using 28 lipid-associated genetic variants (Waterworth et al. 2010), genetically predicted LDL cholesterol increased the risk of coronary heart disease: IVW OR 1.31 per 10% higher LDL (95% CI 1.19–1.45), with consistent estimates from MR-Egger (1.36, 1.18–1.57) and the weighted median (1.29, 1.20–1.40), and no evidence of directional pleiotropy (MR-Egger intercept p = 0.45). For HDL cholesterol, the IVW estimate suggested protection (OR 0.80, 0.70–0.91), but MR-Egger detected directional pleiotropy (intercept p = 0.026) and gave an estimate consistent with no effect (0.95, 0.78–1.16). Heterogeneity was high for both lipids (I² 73% and 81%). These results support a causal role of LDL, but not of HDL, in coronary heart disease.*

Notice what makes it trustworthy: every number matches the R output, each claim is only as strong as the weakest method allows, and the warning signs (pleiotropy, heterogeneity) are stated, not hidden.

# The whole hands-on part in one table

| Chapter | Question | Method | Answer |
|---|---|---|---|
| 16 | Are the variants good instruments? | F-statistic | 12 strong instruments for LDL |
| 17 | What does one variant say? | Wald ratio | V9 alone: OR 1.29 per 10% higher LDL |
| 18 | What do all variants say together? | IVW, Q, I² | LDL OR 1.31 (1.19 to 1.45); HDL 0.80, with high I² |
| 19 | Can we trust it? | MR-Egger, weighted median, leave-one-out | LDL robust; HDL not (pleiotropy, p = 0.026) |
| 20 | How do we report it? | STROBE-MR, AI as a checker | The corrected paragraph above |

**The final message:** LDL cholesterol causes coronary heart disease. The protective-looking HDL association is not supported once pleiotropy is taken into account. This matches what large drug trials later found: raising HDL with drugs such as CETP inhibitors did not reduce heart attacks.

# References

1. Waterworth DM, Ricketts SL, Song K, et al. Genetic variants influencing circulating lipid levels and risk of coronary artery disease. *Arterioscler Thromb Vasc Biol.* 2010;30(11):2264-2276.
2. Burgess S, Butterworth A, Thompson SG. Mendelian randomization analysis with multiple genetic variants using summarized data. *Genet Epidemiol.* 2013;37(7):658-665.
3. Bowden J, Davey Smith G, Burgess S. Mendelian randomization with invalid instruments: effect estimation and bias detection through Egger regression. *Int J Epidemiol.* 2015;44(2):512-525.
4. Bowden J, Davey Smith G, Haycock PC, Burgess S. Consistent estimation in Mendelian randomization with some invalid instruments using a weighted median estimator. *Genet Epidemiol.* 2016;40(4):304-314.
5. Burgess S, Thompson SG. Avoiding bias from weak instruments in Mendelian randomization studies. *Int J Epidemiol.* 2011;40(3):755-764.
6. Skrivankova VW, Richmond RC, Woolf BAR, et al. Strengthening the reporting of observational studies in epidemiology using Mendelian randomization: the STROBE-MR statement. *JAMA.* 2021;326(16):1614-1621.
7. Voight BF, Peloso GM, Orho-Melander M, et al. Plasma HDL cholesterol and risk of myocardial infarction: a mendelian randomisation study. *Lancet.* 2012;380(9841):572-580.
8. Yavorska OO, Burgess S. MendelianRandomization: an R package for performing Mendelian randomization analyses using summarized data. *Int J Epidemiol.* 2017;46(6):1734-1739.
