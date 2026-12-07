# Plot pooled survival curves with a risk table

`mi_km_plot()` draws the curves of
[`mi_km()`](https://dinesh-stat.github.io/miclin/reference/mi_km.md) (or
[`mi_cif()`](https://dinesh-stat.github.io/miclin/reference/mi_km.md))
by group, with pooled confidence bands, and adds the numbers at risk
under the plot. For imputed data the numbers at risk are averaged over
imputations; for weighted curves they are the sums of the weights of the
patients at risk, so they need not be whole numbers. `autoplot()` on an
`mi_curve` draws the same plot.

## Usage

``` r
mi_km_plot(x, times = NULL, risk_table = TRUE, conf.int = TRUE, digits = NULL)

# S3 method for class 'mi_curve'
autoplot(object, ...)
```

## Arguments

- x, object:

  An `mi_curve` object from
  [`mi_km()`](https://dinesh-stat.github.io/miclin/reference/mi_km.md)
  or
  [`mi_cif()`](https://dinesh-stat.github.io/miclin/reference/mi_km.md).

- times:

  Times for the risk table. Defaults to about five round times across
  the follow-up.

- risk_table:

  Add the numbers at risk?

- conf.int:

  Draw confidence bands?

- digits:

  Decimal places for the numbers at risk; defaults to 0 for unweighted
  complete data and 1 otherwise.

- ...:

  Passed to `mi_km_plot()`.

## Value

A ggplot.

## Details

The risk table is drawn inside the same ggplot (below the time axis), so
only ggplot2 is needed and the result can be modified and saved like any
ggplot. Use [`tidy()`](https://generics.r-lib.org/reference/tidy.html)
with `times` to get the numbers as a data frame.

## Examples

``` r
cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
km <- mi_km(cc, survival::Surv(time, event) ~ treated)
if (requireNamespace("ggplot2", quietly = TRUE)) {
  mi_km_plot(km, times = 0:5)
}
```
