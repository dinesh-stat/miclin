# gtsummary methods for `tbl_summary_mi` tables

These methods keep
[`gtsummary::add_overall()`](https://www.danieldsjoberg.com/gtsummary/reference/add_overall.html),
[`gtsummary::add_n()`](https://www.danieldsjoberg.com/gtsummary/reference/add_n.html)
and
[`gtsummary::add_p()`](https://www.danieldsjoberg.com/gtsummary/reference/add_p.html)
correct for tables made by
[`tbl_summary_mi()`](https://dinesh-stat.github.io/miclin/reference/tbl_summary_mi.md).

## Usage

``` r
# S3 method for class 'tbl_summary_mi'
add_overall(
  x,
  last = FALSE,
  col_label = "**Overall**  \nN = {style_number(N)}",
  statistic = NULL,
  digits = NULL,
  ...
)

# S3 method for class 'tbl_summary_mi'
add_n(
  x,
  statistic = "{N_nonmiss}",
  col_label = "**N**",
  footnote = FALSE,
  last = FALSE,
  ...
)

# S3 method for class 'tbl_summary_mi'
add_p(x, ...)
```

## Arguments

- x:

  A `tbl_summary_mi` object.

- last:

  If `TRUE`, put the new column last.

- col_label:

  Column header, as in gtsummary.

- statistic, digits:

  For `add_overall()`: optional replacements for the statistics and
  digits of the overall column. For `add_n()`: a glue-style string.

- ...:

  Not used.

- footnote:

  For `add_n()`: add a footnote to the column header.

## Value

A `tbl_summary_mi` object.

## Details

- `add_overall()` adds a column pooled over imputations without `by`.

- `add_n()` adds the number of non-missing values per variable *in the
  original data*, before imputation. `statistic` may use `{N_obs}`,
  `{N_miss}`, `{N_nonmiss}`, `{p_miss}` and `{p_nonmiss}`.

- `add_p()` works for tables of a data frame; for imputed or weighted
  tables it errors and points to
  [`add_p_mi()`](https://dinesh-stat.github.io/miclin/reference/add_p_mi.md)
  or
  [`add_smd_mi()`](https://dinesh-stat.github.io/miclin/reference/add_smd_mi.md).

## Examples

``` r
# \donttest{
imp <- mi_impute(miclin_cohort, treatment = "treated", time = "time",
                 event = "event", id = "id", m_rule = "fixed", m = 3,
                 seed = 1, check = FALSE)
#> ℹ Creating m = 3 imputations with maxit = 10 (fixed by the user).
tbl_summary_mi(imp, by = "treated", include = c("bmi", "smoking")) |>
  gtsummary::add_overall() |>
  gtsummary::add_n()


  

Characteristic
```
