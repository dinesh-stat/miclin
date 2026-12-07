# Compare complete-case and multiple-imputation estimates

`tbl_compare_cc_mi()` fits the same model to the complete cases and to
the imputed data and shows the two sets of estimates side by side, the
supplementary table journals often request when multiple imputation is
used. Each column header gives the number of patients the analysis used.

## Usage

``` r
tbl_compare_cc_mi(
  x,
  formula,
  family = "cox",
  cause = NULL,
  include = NULL,
  exponentiate = family != "linear",
  ...
)
```

## Arguments

- x:

  A `mids` or `mi_mids` object, or a result of
  [`mi_match()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md)
  or
  [`mi_weight()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md)
  on imputed data.

- formula:

  Outcome model formula, as in
  [`mi_model()`](https://dinesh-stat.github.io/miclin/reference/mi_model.md).

- family:

  Model family, as in
  [`mi_model()`](https://dinesh-stat.github.io/miclin/reference/mi_model.md).

- cause:

  For `"finegray"`: the event of interest.

- include:

  Terms to show, passed to
  [`gtsummary::tbl_regression()`](https://www.danieldsjoberg.com/gtsummary/reference/tbl_regression.html);
  `NULL` shows all.

- exponentiate:

  Show ratios? Defaults to `TRUE` except for linear models.

- ...:

  Passed to
  [`mi_model()`](https://dinesh-stat.github.io/miclin/reference/mi_model.md).

## Value

A `tbl_merge` gtsummary object with the extra class
`"tbl_compare_cc_mi"`; the two fits are in its element `fits`.

## Details

The complete cases are the patients with no missing value in the
variables of `formula` (and, after matching or weighting, of the
propensity score formula). When `x` comes from
[`mi_match()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md)
or
[`mi_weight()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md),
the matching or weighting is repeated on the complete cases with the
same method, estimand, ratio, caliper, replacement, stabilization,
trimming and restriction (other arguments passed to the original call
are not stored and so not repeated).

## Examples

``` r
# \donttest{
imp <- mi_impute(miclin_cohort, treatment = "treated", time = "time",
                 event = "event", id = "id", m_rule = "fixed", m = 3,
                 seed = 1, check = FALSE)
#> ℹ Creating m = 3 imputations with maxit = 10 (fixed by the user).
tbl_compare_cc_mi(imp, survival::Surv(time, event) ~ treated + age + bmi)


  


Characteristic
```
