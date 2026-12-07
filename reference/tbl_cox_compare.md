# Compare treatment effects across pooled Cox models

`tbl_cox_compare()` stacks the treatment rows of several
[`mi_cox()`](https://dinesh-stat.github.io/miclin/reference/mi_model.md)
results, such as a crude, an adjusted, a weighted and a matched model,
into one gtsummary table with one block per model.

## Usage

``` r
tbl_cox_compare(..., labels = NULL, include = NULL, exponentiate = NULL)
```

## Arguments

- ...:

  `mi_pooled` or `mi_single` objects from
  [`mi_model()`](https://dinesh-stat.github.io/miclin/reference/mi_model.md),
  ideally named (`Crude = fit1, ...`).

- labels:

  Model labels. Defaults to the argument names, or to the expressions
  passed.

- include:

  Name of the term to show. Defaults to each model's treatment (the
  treatment of
  [`mi_match()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md)
  or
  [`mi_weight()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md),
  or the first variable on the right side of the Cox formula).

- exponentiate:

  Show ratios? Defaults to `TRUE` except for linear models.

## Value

A `tbl_stack` gtsummary object.

## Examples

``` r
# \donttest{
imp <- mi_impute(miclin_cohort, treatment = "treated", time = "time",
                 event = "event", id = "id", m_rule = "fixed", m = 3,
                 seed = 1, check = FALSE)
#> ℹ Creating m = 3 imputations with maxit = 10 (fixed by the user).
crude <- mi_cox(imp, survival::Surv(time, event) ~ treated)
adjusted <- mi_cox(imp, survival::Surv(time, event) ~ treated + age + stage)
tbl_cox_compare(Crude = crude, Adjusted = adjusted)


  

Characteristic
```
