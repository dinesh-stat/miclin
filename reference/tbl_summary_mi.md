# Summary table for multiply imputed data

`tbl_summary_mi()` makes a baseline table from a `mids` object. It looks
and behaves like
[`gtsummary::tbl_summary()`](https://www.danieldsjoberg.com/gtsummary/reference/tbl_summary.html)
on complete data, so `modify_*()`, `bold_labels()`, `add_overall()`,
`add_n()`, `tbl_merge()` and `as_gt()` keep working.

## Usage

``` r
tbl_summary_mi(
  data,
  by = NULL,
  include = NULL,
  statistic = NULL,
  digits = NULL,
  label = NULL,
  type = NULL,
  value = NULL,
  sort = NULL,
  percent = c("column", "row", "cell"),
  missing = c("original", "no"),
  show = c("imputed", "observed", "both"),
  pool_quantiles = c("stacked", "average")
)
```

## Arguments

- data:

  A `mids` or `mi_mids` object, or a matched or weighted object from
  [`mi_match()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md)
  or
  [`mi_weight()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md).
  For the latter, statistics are weighted with the matching or balancing
  weights (via
  [`gtsummary::tbl_svysummary()`](https://www.danieldsjoberg.com/gtsummary/reference/tbl_svysummary.html),
  which needs the 'survey' package), averaged over imputations; medians
  and other quantiles are averaged per imputation; no Unknown rows are
  shown; include defaults to the covariates of the propensity score
  model; and show = "both" puts the unweighted imputed data ("Before")
  next to the matched or weighted data ("After matching" or "After
  weighting").

- by:

  Optional name of a column to stratify by, typically the treatment. It
  must have no missing values.

- include:

  Character vector of columns to summarise. Defaults to every column
  except `by`, the helper column `.nelson_aalen` and, for an `mi_mids`
  object, the identifier, time, event and excluded columns of its plan.

- statistic, digits, label, type, value, sort:

  Passed to
  [`gtsummary::tbl_summary()`](https://www.danieldsjoberg.com/gtsummary/reference/tbl_summary.html);
  see there.

- percent:

  One of `"column"`, `"row"` or `"cell"`.

- missing:

  `"original"` (the default) adds the usual "Unknown" rows with the
  number missing in the original data; `"no"` shows none.

- show:

  `"imputed"` (the default) shows pooled statistics; `"observed"`
  returns `tbl_summary()` of the original data; `"both"` merges the two
  side by side under the spanning headers "Observed" and "Imputed (m =
  ...)".

- pool_quantiles:

  How to pool medians, percentiles, minima and maxima: `"stacked"`
  computes them on all imputations stacked together, `"average"`
  averages the per-imputation values.

## Value

For `show = "imputed"`, an object of class
`c("tbl_summary_mi", "tbl_summary", "gtsummary")`. For `"observed"`, a
`tbl_summary`. For `"both"`, a `tbl_merge`.

## Details

The table is built in three steps:

1.  [`gtsummary::tbl_summary()`](https://www.danieldsjoberg.com/gtsummary/reference/tbl_summary.html)
    runs on each completed dataset, giving one analysis results data set
    (ARD) per imputation with the same statistic definitions, types,
    digits and levels.

2.  The ARDs are pooled: counts, percentages, means and other statistics
    are averaged over the `m` imputations; standard deviations are
    pooled as the square root of the mean variance; medians, quartiles,
    other percentiles, minima and maxima come from the stacked imputed
    data (`pool_quantiles = "stacked"`) or are averaged (`"average"`).

3.  The pooled cells replace the cells of a `tbl_summary()` template, so
    layout, headers and styling are exactly those of `tbl_summary()`.
    The template is the original (unimputed) data when
    `missing = "original"` and the first imputation otherwise.

Averaged counts can be fractional. They are shown rounded to whole
numbers, and percentages are averaged from the unrounded values.

## See also

[`add_p_mi()`](https://dinesh-stat.github.io/miclin/reference/add_p_mi.md)
for p-values pooled over imputations.

## Examples

``` r
# \donttest{
imp <- mi_impute(miclin_cohort, treatment = "treated", time = "time",
                 event = "event", id = "id", m_rule = "fixed", m = 5,
                 seed = 1, check = FALSE)
#> ℹ Creating m = 5 imputations with maxit = 10 (fixed by the user).
tbl <- tbl_summary_mi(imp, by = "treated",
                      include = c("age", "sex", "bmi", "smoking", "crp"))
tbl


  

Characteristic
```
