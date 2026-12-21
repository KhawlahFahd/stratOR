# stratOR

**What is the odds ratio within each group?** In a logistic regression model with an interaction, each group’s odds ratio can depend on a different combination of coefficients. With many categories, it can be tedious to combine the right coefficients by hand and account for their covariance when calculating confidence intervals.

`strat_or()` automates these calculations using one fitted model. It compares two exposure groups at each level of a categorical modifier or at selected values of a continuous modifier. The table shows the direction of comparison, conditional odds ratios, confidence intervals and two-sided Wald p-values.

## Install

```r
# Run once if needed
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
remotes::install_github("KhawlahFahd/stratOR", upgrade = "never")
```

```r
library(stratOR)
?strat_or
?plot_strat_or
```

## What is the odds ratio within each employment group?

Within each employment group, we compare the odds of reporting an unmet healthcare need for people with a mental health disorder (`Yes`) versus those without one (`No`). Each row of this synthetic dataset represents 100 people. The two columns in `cbind()` count those who reported an unmet need and those who did not, respectively.

```r
library(stratOR)
d <- data.frame(
  disorder = factor(rep(c("No", "Yes"), 3), levels = c("No", "Yes")),
  employment = factor(rep(c("Employed", "Unemployed", "Retired"), each = 2),
                      levels = c("Employed", "Unemployed", "Retired")),
  unmet = c(10, 25, 20, 50, 25, 40)
)
fit <- glm(cbind(unmet, 100 - unmet) ~ disorder * employment,
           family = binomial(), data = d)
out <- strat_or(fit, exposure = "disorder", modifier = "employment")
out
```

| Employment | Comparison | OR | 95% Wald CI |
|---|---|---:|---:|
| Employed | Yes vs No | 3.00 | 1.36 to 6.64 |
| Unemployed | Yes vs No | 4.00 | 2.14 to 7.49 |
| Retired | Yes vs No | 2.00 | 1.09 to 3.66 |

Among retired people in this example, those with a disorder have twice the odds of reporting an unmet need compared with those without a disorder. The same result follows from the counts, (40/60) / (25/75) = 2. An odds ratio of 2 does not imply a doubling of probability.

Request a single level and a 90% confidence interval with the same model.

```r
strat_or(fit, "disorder", "employment", values = "Retired", conf_level = 0.90)
```

## Evaluate a continuous modifier

In this second synthetic example, each row represents 120 people. Age enters the model as a numeric predictor. Values at ages 40 and 60 are interpolated using the fitted interaction.

```r
ages <- data.frame(x = rep(0:1, 3), age = rep(c(30, 50, 70), each = 2),
                   events = c(24, 24, 24, 40, 24, 60))
fit_age <- glm(cbind(events, 120 - events) ~ x * age,
               family = binomial(), data = ages)
by_age <- strat_or(fit_age, "x", "age", values = seq(30, 70, 10))
by_age
```

The estimated ORs at ages 30, 50 and 70 are 1, 2 and 4.

## Plot the results

`plot_strat_or()` draws any `strat_or()` table. A factor modifier gives a forest plot with the printed estimates beside each row.

```r
plot_strat_or(out, ylab = "Employment status",
              main = "Unmet healthcare need by disorder status")
```

A continuous modifier gives a curve with a shaded confidence band. Request a fine grid of values for a smooth band.

```r
by_age_fine <- strat_or(fit_age, "x", "age", values = seq(30, 70, by = 1))
plot_strat_or(by_age_fine, xlab = "Age (years)")
```

Odds ratios are on a log scale, so an OR of 2 and an OR of 0.5 sit the same distance from the dashed line at OR = 1. The axis label shows the comparison and the confidence level used in `strat_or()`. Use `col`, `show_values = FALSE`, `ref_line = FALSE` or `type = "forest"` to change the display, and see `?plot_strat_or` for details. Bands and intervals are pointwise.

## Read the output

| Column | Meaning |
|---|---|
| `modifier_value` | Factor level or numeric value at which the OR was estimated |
| `contrast` | Numerator versus denominator exposure group |
| `log_or`, `se` | Estimated log odds ratio and its standard error |
| `odds_ratio` | Exponentiated log odds ratio |
| `conf_low`, `conf_high` | Lower and upper pointwise Wald confidence limits |
| `p_value` | Two-sided Wald test of OR = 1 at this modifier value |

A row's p-value does not test whether the ORs differ between groups. Testing for interaction requires a separate comparison of terms.

## Model requirements and method

- Fit a full-rank binomial logit model with `glm()`. Retain its model frame and check for convergence, separation and sparse cells.
- The exposure is numeric 0/1 or a two-level factor. The comparison is 1 versus 0 or the second factor level versus the first. Set the factor order before fitting.
- Use `exposure * modifier` in the formula. Add adjustment variables as ordinary predictors. Other interactions involving the exposure, offsets and transformations inside the formula are unsupported.
- Factor modifiers default to all levels. Both values of a numeric binary modifier are used by default. Supply `values` for continuous modifiers. Check the observed range and data support in both exposure groups.

For each modifier value, subtract the reference model-matrix row from the exposed row to obtain a contrast L. The log OR is L times the coefficient vector. Its variance is L V L-transpose, using the fitted covariance matrix V. Holding the other predictors fixed makes their additive contributions cancel.

## Development

From the package root with `devtools` and `testthat` installed, run `devtools::test()` and `devtools::check(manual = FALSE)`. The tests cover known cell counts, changing reference levels, numeric modifiers, covariate adjustment, invalid inputs and both plot types.

Khawlah Alshammari and Norah Alotaibi · MIT license
