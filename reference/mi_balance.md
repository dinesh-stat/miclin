# Covariate balance across imputations

`mi_balance()` runs
[`cobalt::bal.tab()`](https://ngreifer.github.io/cobalt/reference/bal.tab.html)
on a matched or weighted object and reports balance in each imputation
and summarised across them. Binary covariates are summarised by the
standardized difference in proportions by default (`binary = "std"`), so
one threshold applies to every covariate.

## Usage

``` r
mi_balance(
  x,
  stats = c("mean.diffs", "variance.ratios", "ks.statistics"),
  thresholds = c(m = 0.1, v = 2),
  un = TRUE,
  binary = "std",
  ...
)

tbl_balance(x, threshold = NULL, ...)

mi_love_plot(x, ...)
```

## Arguments

- x:

  A result of
  [`mi_match()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md)
  or
  [`mi_weight()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md).
  `tbl_balance()` also accepts the result of `mi_balance()`.

- stats:

  Balance statistics, see
  [`cobalt::bal.tab()`](https://ngreifer.github.io/cobalt/reference/bal.tab.html).

- thresholds:

  Balance thresholds for the mean difference (`m`) and variance ratio
  (`v`).

- un:

  Also show balance before adjustment?

- binary:

  How to summarise binary covariates, `"std"` or `"raw"`.

- ...:

  Passed to
  [`cobalt::bal.tab()`](https://ngreifer.github.io/cobalt/reference/bal.tab.html)
  or
  [`cobalt::love.plot()`](https://ngreifer.github.io/cobalt/reference/love.plot.html).

- threshold:

  Absolute SMD below which a covariate counts as balanced. Defaults to
  the `m` threshold used in `mi_balance()`, or 0.1.

## Value

`mi_balance()`: the `bal.tab` object with the extra class
`"mi_balance"`. `tbl_balance()`: a gtsummary object of class
`c("tbl_balance", "gtsummary")`. `mi_love_plot()`: a ggplot.

## Details

`tbl_balance()` turns the result into a gtsummary table with one row per
covariate: the standardized mean difference (SMD) before and after
adjustment (averaged over imputations), the largest absolute SMD after
adjustment in any imputation, the variance ratio after adjustment and
whether the covariate is balanced (absolute SMD below the threshold in
every imputation).

`mi_love_plot()` draws a love plot with
[`cobalt::love.plot()`](https://ngreifer.github.io/cobalt/reference/love.plot.html).

## Examples

``` r
# \donttest{
imp <- mi_impute(miclin_cohort, treatment = "treated", time = "time",
                 event = "event", id = "id", m_rule = "fixed", m = 2,
                 seed = 1, check = FALSE)
w <- mi_weight(imp, treated ~ age + sex + bmi + stage + smoking + crp)
bal <- mi_balance(w)
tbl_balance(bal)


  

Covariate
```
