# Restricted mean survival time

`mi_rmst()` estimates the restricted mean survival time (RMST) up to
`tau` in each group, the area under the (weighted) Kaplan-Meier curve
from 0 to `tau`, and the difference between each group and the first.
The RMST does not need proportional hazards and is a useful summary when
survival curves cross.

## Usage

``` r
mi_rmst(x, formula, tau = NULL, weights = NULL, conf.level = 0.95)

# S3 method for class 'mi_rmst'
tidy(x, ...)
```

## Arguments

- x:

  A data frame, `mids`, or a result of
  [`mi_match()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md)
  or
  [`mi_weight()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md).

- formula:

  `Surv(time, event) ~ group` (or `~ 1`).

- tau:

  Restriction time. It must not exceed the largest follow-up time of any
  group in any imputation: beyond that the Kaplan-Meier curve is
  undefined and the RMST would be extrapolated, so `mi_rmst()` stops
  with an error. If `NULL` (the default), `tau` is set to that limit and
  a message says which value was used.

- weights:

  For a data frame or `mids`: optional name of a weight column.

- conf.level:

  Confidence level.

- ...:

  Not used.

## Value

An object of class `"mi_rmst"`: a data frame with one row per group
(`term` = `"RMST <group>"`) and per difference
(`"<group> vs <reference>"`), and columns `estimate`, `std.error`,
`conf.low`, `conf.high` and `p.value` (for differences).
[`tidy()`](https://generics.r-lib.org/reference/tidy.html) returns it.

## Details

In each imputation the RMST and its standard error come from
[`survival::survfit()`](https://rdrr.io/pkg/survival/man/survfit.html)
(`rmean = tau`), after matching or weighting when `x` comes from
[`mi_match()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md)
or
[`mi_weight()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md).
Estimates are pooled over imputations with Rubin's rules. The difference
between groups has standard error \\\sqrt{se_1^2 + se_2^2}\\, which
treats the groups as independent.

Variance: for weighted curves
[`survfit()`](https://rdrr.io/pkg/survival/man/survfit.html) uses a
robust (infinitesimal jackknife) variance that treats the weights as
fixed; it ignores the estimation of the propensity score and, after
matching, the pairing of the matched sets. The standard errors and
intervals are therefore approximate; a bootstrap of the whole analysis
is the exact alternative.

## Examples

``` r
cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
mi_rmst(cc, survival::Surv(time, event) ~ treated, tau = 5)
#> 
#> ── Restricted mean survival time up to 5 ───────────────────────────────────────
#> • Complete data; no matching or weighting.
#> • Differences are against the first group.
#> 
#>    term estimate std.error conf.low conf.high p.value
#>  RMST 0    3.520     0.105    3.310     3.730      NA
#>  RMST 1    3.800     0.106    3.590     4.000      NA
#>  1 vs 0    0.276     0.149   -0.016     0.569  0.0639
w <- mi_weight(cc, treated ~ age + sex + diabetes + stage)
mi_rmst(w, survival::Surv(time, event) ~ treated, tau = 5)
#> 
#> ── Restricted mean survival time up to 5 ───────────────────────────────────────
#> • Complete data; weighting (ATE).
#> • Differences are against the first group.
#> ℹ Standard errors treat the estimated weights as fixed and ignore the
#>   estimation of the propensity score; use mi_bootstrap() for a variance that
#>   accounts for it.
#> 
#>    term estimate std.error conf.low conf.high p.value
#>  RMST 0    3.460     0.106   3.2500     3.670      NA
#>  RMST 1    3.840     0.105   3.6300     4.050      NA
#>  1 vs 0    0.381     0.150   0.0877     0.674  0.0109
```
