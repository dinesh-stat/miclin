# Differences and ratios of survival or cumulative incidence at fixed times

`mi_surv_contrast()` compares each group with the first at the given
times: the difference (or ratio) of Kaplan-Meier survival, or of
Aalen-Johansen cumulative incidence for `type = "cif"`. In each
imputation the contrast and its standard error come from the (weighted)
curves, as in
[`mi_km()`](https://dinesh-stat.github.io/miclin/reference/mi_km.md) and
[`mi_cif()`](https://dinesh-stat.github.io/miclin/reference/mi_km.md),
treating the groups as independent; the estimates are pooled over
imputations with Rubin's rules (Barnard-Rubin degrees of freedom),
ratios on the log scale. Absolute contrasts at clinically relevant times
complement hazard ratios, especially when hazards are not proportional.

## Usage

``` r
mi_surv_contrast(
  x,
  formula,
  times,
  type = c("km", "cif"),
  cause = NULL,
  measure = c("difference", "ratio"),
  weights = NULL,
  conf.level = 0.95
)

# S3 method for class 'mi_surv_contrast'
tidy(x, ...)
```

## Arguments

- x:

  A data frame, `mids`, or a result of
  [`mi_match()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md)
  or
  [`mi_weight()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md).

- formula:

  `Surv(time, event) ~ group` for `type = "km"`, or
  `Surv(time, status) ~ group` with a factor status for `type = "cif"`.

- times:

  Times at which to compare the groups.

- type:

  `"km"` (survival) or `"cif"` (cumulative incidence of `cause`).

- cause:

  For `type = "cif"`: the event of interest.

- measure:

  `"difference"` or `"ratio"`.

- weights:

  For a data frame or `mids`: optional name of a weight column.

- conf.level:

  Confidence level.

- ...:

  Not used.

## Value

An object of class `"mi_surv_contrast"`: a data frame with `time`,
`term` (`"<group> vs <reference>"`), `estimate`, `std.error` (of the
difference, or of the log ratio), `conf.low`, `conf.high` and `p.value`.
[`tidy()`](https://generics.r-lib.org/reference/tidy.html) returns it as
a tibble.

## Details

After matching or weighting the standard errors treat the weights as
fixed, as for
[`mi_km()`](https://dinesh-stat.github.io/miclin/reference/mi_km.md).

## Examples

``` r
cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
mi_surv_contrast(cc, survival::Surv(time, event) ~ treated, times = c(1, 3, 5))
#> 
#> ── Difference in survival ──────────────────────────────────────────────────────
#> • One dataset (no pooling).
#> • Each group is compared with the first.
#> 
#>  time   term estimate std.error conf.low conf.high p.value
#>     1 1 vs 0   0.0719    0.0277   0.0176     0.126 0.00946
#>     3 1 vs 0   0.0649    0.0419  -0.0172     0.147 0.12100
#>     5 1 vs 0   0.0412    0.0479  -0.0527     0.135 0.39000
w <- mi_weight(cc, treated ~ age + sex + diabetes + stage)
mi_surv_contrast(w, survival::Surv(time, event) ~ treated, times = 3,
                 measure = "ratio")
#> 
#> ── Ratio in survival ───────────────────────────────────────────────────────────
#> • One dataset (no pooling).
#> • Each group is compared with the first.
#> ℹ Standard errors treat the estimated weights as fixed and ignore the
#>   estimation of the propensity score; use mi_bootstrap() for a variance that
#>   accounts for it.
#> 
#>  time   term estimate std.error conf.low conf.high p.value
#>     3 1 vs 0     1.16    0.0638     1.02      1.31  0.0206
```
