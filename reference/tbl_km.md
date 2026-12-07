# Tables and plots of survival and cumulative incidence curves

`tbl_km()` and `tbl_cif()` make a gtsummary table with one row per
group: the survival (or cumulative incidence) at chosen times with its
confidence interval, and median (or other quantile) times.
`mi_plot_curve()` draws the curves with ggplot2.

## Usage

``` r
tbl_km(x, times, probs = 0.5, add_p = TRUE, label = "**Time {time}**")

tbl_cif(x, times, probs = NULL, label = "**Time {time}**")

mi_plot_curve(x, conf.int = TRUE)
```

## Arguments

- x:

  An `mi_curve` from
  [`mi_km()`](https://dinesh-stat.github.io/miclin/reference/mi_km.md)
  or
  [`mi_cif()`](https://dinesh-stat.github.io/miclin/reference/mi_km.md).

- times:

  Times at which to report the estimates.

- probs:

  Quantiles of the time to event to report; `0.5` gives the median. Use
  `NULL` for none.

- add_p:

  For `tbl_km()`: add a p-value?

- label:

  Label for the times columns; `"{time}"` is replaced by each time.

- conf.int:

  For `mi_plot_curve()`: draw confidence bands?

## Value

`tbl_km()`, `tbl_cif()`: a gtsummary object of class
`c("tbl_curve", "gtsummary")`. `mi_plot_curve()`: a ggplot.

## Details

For Kaplan-Meier tables `add_p = TRUE` adds a p-value comparing the
groups: the log-rank test for unweighted complete data; the robust score
test of a weighted Cox model after matching or weighting; and, for
imputed data, the Wald test of a Cox model pooled by Rubin's rules
(multivariate D1 test when the grouping has more than two levels).

## Examples

``` r
cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
km <- mi_km(cc, survival::Surv(time, event) ~ treated)
tbl_km(km, times = c(1, 3, 5))


  

Characteristic
```
