# Love plot of covariate balance across imputations

`mi_love_plot()` plots the standardized mean difference (SMD) of each
covariate before and after matching or weighting. For imputed data the
point is the median over the imputations and the bar runs from the
smallest to the largest value, so the spread due to imputation is
visible; for complete data there is one value per covariate. A dashed
line marks the balance threshold. `autoplot()` on an
[`mi_balance()`](https://dinesh-stat.github.io/miclin/reference/mi_balance.md)
result draws the same plot.

## Usage

``` r
mi_love_plot(
  x,
  threshold = 0.1,
  abs = TRUE,
  order = c("unadjusted", "adjusted", "alphabetical"),
  ...
)

# S3 method for class 'mi_balance'
autoplot(object, ...)
```

## Arguments

- x:

  A result of
  [`mi_match()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md),
  [`mi_weight()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md)
  or
  [`mi_balance()`](https://dinesh-stat.github.io/miclin/reference/mi_balance.md).
  For `autoplot()`, an `mi_balance` object.

- threshold:

  Balance threshold drawn as a dashed line; `NULL` for none.

- abs:

  Plot absolute SMDs?

- order:

  Order of the covariates: by the unadjusted SMD (largest at the top),
  by the adjusted SMD, or alphabetical.

- ...:

  Passed to
  [`mi_balance()`](https://dinesh-stat.github.io/miclin/reference/mi_balance.md)
  when `x` is not already a balance.

- object:

  An `mi_balance` object.

## Value

A ggplot.

## Details

Binary covariates use the standardized difference in proportions (as in
[`mi_balance()`](https://dinesh-stat.github.io/miclin/reference/mi_balance.md)).
For other statistics or layouts, use
[`cobalt::love.plot()`](https://ngreifer.github.io/cobalt/reference/love.plot.html)
on the object directly.

## Examples

``` r
cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
w <- mi_weight(cc, treated ~ age + sex + diabetes + stage)
if (requireNamespace("ggplot2", quietly = TRUE)) mi_love_plot(w)
```
