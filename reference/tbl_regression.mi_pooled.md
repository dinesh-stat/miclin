# Regression tables for models from mi_model()

[`gtsummary::tbl_regression()`](https://www.danieldsjoberg.com/gtsummary/reference/tbl_regression.html)
methods for
[`mi_model()`](https://dinesh-stat.github.io/miclin/reference/mi_model.md),
[`mi_cox()`](https://dinesh-stat.github.io/miclin/reference/mi_model.md)
and
[`mi_finegray()`](https://dinesh-stat.github.io/miclin/reference/mi_model.md)
results. For imputed data the estimates, confidence intervals and
p-values are those pooled by Rubin's rules, using the robust or
clustered variance of each imputation's fit. The result is a regular
`tbl_regression`, so `modify_*()`, `tbl_merge()` and `as_gt()` work. A
source note states how the estimates were obtained.

## Usage

``` r
# S3 method for class 'mi_pooled'
tbl_regression(x, exponentiate = x$family != "linear", show_fmi = FALSE, ...)

# S3 method for class 'mi_single'
tbl_regression(x, exponentiate = x$family != "linear", ...)
```

## Arguments

- x:

  An `mi_pooled` or `mi_single` object from
  [`mi_model()`](https://dinesh-stat.github.io/miclin/reference/mi_model.md).

- exponentiate:

  Show ratios (hazard, subdistribution hazard, odds or rate ratios).
  Defaults to `TRUE` for every family but `"linear"`.

- show_fmi:

  For imputed data: add columns with the fraction of missing information
  (`fmi`) and the proportion of variance due to missing data (`lambda`).

- ...:

  Passed to
  [`gtsummary::tbl_regression()`](https://www.danieldsjoberg.com/gtsummary/reference/tbl_regression.html),
  for example `label` or `include`.

## Value

A `tbl_regression` object.

## Examples

``` r
# \donttest{
imp <- mi_impute(miclin_cohort, treatment = "treated", time = "time",
                 event = "event", id = "id", m_rule = "fixed", m = 3,
                 seed = 1, check = FALSE)
#> ℹ Creating m = 3 imputations with maxit = 10 (fixed by the user).
fit <- mi_cox(imp, survival::Surv(time, event) ~ treated + age + stage)
gtsummary::tbl_regression(fit, show_fmi = TRUE)


  

Characteristic
```
