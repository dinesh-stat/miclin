# Overlap and weight diagnostics

`mi_overlap()` summarises how well the propensity score separates the
treatment arms and how extreme the weights are, in each imputation and
pooled over imputations:

## Usage

``` r
mi_overlap(x, conf.level = 0.95)

# S3 method for class 'mi_overlap'
tidy(x, ...)
```

## Arguments

- x:

  A result of
  [`mi_match()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md)
  or
  [`mi_weight()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md).

- conf.level:

  Confidence level for the pooled c-statistic.

- ...:

  Not used.

## Value

An object of class `"mi_overlap"`: a list with `cstat` (pooled estimate,
`conf.low`, `conf.high`, `m`), `per_imputation` (one row per imputation:
`cstat`, `se`, `support_lo`, `support_hi`, `pct_outside`), `weights`
(one row per imputation and arm: `n`, `n_kept`, `ess`, `max`, `p50`,
`p90`, `p99`) and `weights_mean` (the same averaged over imputations).
It has [`print()`](https://rdrr.io/r/base/print.html) and
[`tidy()`](https://generics.r-lib.org/reference/tidy.html) methods.

## Details

- the c-statistic (area under the ROC curve) of the propensity score,
  with its DeLong standard error, pooled with Rubin's rules on the logit
  scale. Values near 0.5 mean the arms look alike; values near 1 mean
  little overlap and extreme weights.

- the share of patients outside the region of common support, the range
  of propensity scores shared by both arms (from the larger of the two
  arm minima to the smaller of the two arm maxima).

- the largest weight and the 50th, 90th and 99th percentiles of the
  non-zero weights in each arm, and the effective sample size (Kish) of
  each arm.

The propensity scores are those of the matching or weighting model, or a
logistic model of `formula` when the method has none (for example
entropy balancing).

## References

DeLong ER, DeLong DM, Clarke-Pearson DL (1988). Comparing the areas
under two or more correlated receiver operating characteristic curves: a
nonparametric approach. *Biometrics* 44, 837-845.

## Examples

``` r
cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
w <- mi_weight(cc, treated ~ age + sex + diabetes + stage)
mi_overlap(w)
#> 
#> ── Overlap and weight diagnostics ──────────────────────────────────────────────
#> • Propensity score c-statistic: 0.630 (0.580 to 0.677).
#> • Outside common support: 1.2% of patients.
#> 
#> Weights by arm (non-zero weights):
#>  arm   n n_kept ess  max   p50  p90  p99
#>    0 285    285 272 1.67 0.919 1.36 1.58
#>    1 228    228 213 1.86 0.936 1.35 1.78
```
