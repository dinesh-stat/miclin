# Kaplan-Meier and cumulative incidence curves, weighted and pooled

`mi_km()` estimates survival curves and `mi_cif()` cumulative incidence
curves for competing risks (Aalen-Johansen), with
[`survival::survfit()`](https://rdrr.io/pkg/survival/man/survfit.html).

## Usage

``` r
mi_km(x, formula, weights = NULL, conf.level = 0.95)

mi_cif(x, formula, cause, weights = NULL, conf.level = 0.95)
```

## Arguments

- x:

  A data frame, `mids`, or a result of
  [`mi_match()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md)
  or
  [`mi_weight()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md).

- formula:

  `Surv(time, event) ~ group` (or `~ 1`). For `mi_cif()`,
  `Surv(time, status) ~ group` with `status` a factor whose first level
  is censoring.

- weights:

  For a data frame or `mids`: optional name of a weight column.

- conf.level:

  Confidence level.

- cause:

  For `mi_cif()`: the event of interest.

## Value

An object of class `"mi_curve"`: a list with `curves` (a data frame with
`strata`, `time`, `estimate`, `conf.low`, `conf.high`), `fits` (the
`survfit` objects), `type` (`"km"` or `"cif"`), `m`, `design` and the
inputs. Use
[`tbl_km()`](https://dinesh-stat.github.io/miclin/reference/tbl_km.md),
[`tbl_cif()`](https://dinesh-stat.github.io/miclin/reference/tbl_km.md)
and
[`mi_plot_curve()`](https://dinesh-stat.github.io/miclin/reference/tbl_km.md).

## Details

- After
  [`mi_match()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md)
  or
  [`mi_weight()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md),
  or with `weights`, the curves are weighted and their standard errors
  robust (clustered on matched sets for matching without replacement).

- On complete data the result is the `survfit` estimate.

- On imputed data the curve is estimated in each imputation and pooled
  at each time by Rubin's rules on the complementary log-log scale,
  \\\log(-\log S(t))\\ (for incidence, \\\log(-\log(1 - F(t)))\\), with
  the delta-method variance \\se(S)^2 / (S \log S)^2\\; the pooled
  estimate and confidence limits are transformed back. Where some
  imputation has a survival of exactly 0 or 1 or a zero standard error
  (typically before the first event), Rubin's rules are applied on the
  probability scale instead and the interval is clamped to lie between 0
  and 1. Median (and other quantile) times are read off the pooled curve
  and its confidence limits.

## Examples

``` r
cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
w <- mi_weight(cc, treated ~ age + sex + diabetes + stage)
km <- mi_km(w, survival::Surv(time, event) ~ treated)
tbl_km(km, times = c(1, 3, 5))


  

Characteristic
```
