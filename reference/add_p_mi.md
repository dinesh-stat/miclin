# Add p-values pooled over imputations

`add_p_mi()` adds a p-value column to a
[`tbl_summary_mi()`](https://dinesh-stat.github.io/miclin/reference/tbl_summary_mi.md)
table with a binary `by` variable. For each summarised variable it fits,
in each imputed dataset, a logistic regression of `by` on the variable
and pools the comparison with the intercept-only model by Rubin's rules:
`pool = "D1"` uses the multivariate Wald test
[`mice::D1()`](https://amices.org/mice/reference/D1.html), `"D2"` pools
the chi-square statistics with
[`mice::D2()`](https://amices.org/mice/reference/D2.html). When a
variable carries no missing information (for example, it was fully
observed) the test uses an F distribution with infinite denominator
degrees of freedom. Pooling needs the 'mitml' package.

## Usage

``` r
add_p_mi(x, test = NULL, pool = c("D1", "D2"))
```

## Arguments

- x:

  A `tbl_summary_mi` table with a binary `by` variable.

- test:

  Reserved for future use; must be `NULL`.

- pool:

  `"D1"` (the default) or `"D2"`.

## Value

`x` with a `p.value` column.

## Examples

``` r
# \donttest{
imp <- mi_impute(miclin_cohort, treatment = "treated", time = "time",
                 event = "event", id = "id", m_rule = "fixed", m = 5,
                 seed = 1, check = FALSE)
#> ℹ Creating m = 5 imputations with maxit = 10 (fixed by the user).
tbl_summary_mi(imp, by = "treated", include = c("age", "bmi", "smoking")) |>
  add_p_mi()


  

Characteristic
```
