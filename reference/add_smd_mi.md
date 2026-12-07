# Add standardized mean differences to a summary table

`add_smd_mi()` adds a column of standardized mean differences (SMDs)
between the two groups of a
[`tbl_summary_mi()`](https://dinesh-stat.github.io/miclin/reference/tbl_summary_mi.md)
table, averaged over the imputations.

## Usage

``` r
add_smd_mi(x)
```

## Arguments

- x:

  A table from
  [`tbl_summary_mi()`](https://dinesh-stat.github.io/miclin/reference/tbl_summary_mi.md)
  with a binary `by` variable.

## Value

`x` with an `smd` column.

## Details

SMDs are computed with
[`cobalt::bal.tab()`](https://ngreifer.github.io/cobalt/reference/bal.tab.html),
so they match
[`mi_balance()`](https://dinesh-stat.github.io/miclin/reference/mi_balance.md)
and
[`tbl_balance()`](https://dinesh-stat.github.io/miclin/reference/mi_balance.md):

- On imputed data (a `mids`): unadjusted SMDs, using the pooled standard
  deviation, averaged over imputations.

- After
  [`mi_match()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md)
  or
  [`mi_weight()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md):
  the adjusted (matched or weighted) SMDs; in the "Before" part of
  `show = "both"` the unadjusted SMDs of the same balance table.

Continuous variables use the standardized difference in means; binary
variables the standardized difference in proportions, shown on the
variable's row; variables with three or more levels get one SMD per
level. Differences are treated minus control (second group minus first).

On a table from `tbl_summary_mi(show = "both")` the SMD column is added
to every imputed part.

## Examples

``` r
# \donttest{
imp <- mi_impute(miclin_cohort, treatment = "treated", time = "time",
                 event = "event", id = "id", m_rule = "fixed", m = 2,
                 seed = 1, check = FALSE)
#> ℹ Creating m = 2 imputations with maxit = 10 (fixed by the user).
w <- mi_weight(imp, treated ~ age + sex + bmi + stage + smoking)
tbl_summary_mi(w, by = "treated", show = "both") |>
  add_smd_mi()


  


Characteristic
```
