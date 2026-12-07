# Tidy and glance methods for miclin objects

[`generics::tidy()`](https://generics.r-lib.org/reference/tidy.html) and
[`generics::glance()`](https://generics.r-lib.org/reference/glance.html)
methods turn miclin results into plain data frames, ready for ggplot2,
gt, flextable, officer or modelsummary.

## Usage

``` r
# S3 method for class 'mi_pooled'
tidy(
  x,
  conf.int = TRUE,
  conf.level = 0.95,
  exponentiate = x$family != "linear",
  ...
)

# S3 method for class 'mi_single'
tidy(
  x,
  conf.int = TRUE,
  conf.level = 0.95,
  exponentiate = x$family != "linear",
  ...
)

# S3 method for class 'mi_pooled'
glance(x, ...)

# S3 method for class 'mi_single'
glance(x, ...)

# S3 method for class 'mi_balance'
tidy(x, ...)

# S3 method for class 'mi_balance'
glance(x, threshold = 0.1, ...)

# S3 method for class 'mi_curve'
tidy(x, times = NULL, ...)

# S3 method for class 'mi_curve'
glance(x, ...)
```

## Arguments

- x:

  An `mi_pooled` or `mi_single` model, an `mi_balance` or an `mi_curve`
  object.

- conf.int:

  Include confidence limits?

- conf.level:

  Confidence level.

- exponentiate:

  Report ratios? Defaults to `TRUE` for every family but `"linear"`.

- ...:

  Not used.

- threshold:

  For [`glance()`](https://generics.r-lib.org/reference/glance.html) of
  a balance: the absolute SMD below which a covariate counts as
  balanced.

- times:

  For curves: times at which to report the estimates and numbers at
  risk; `NULL` gives the whole curve.

## Value

A data frame (tibble).

## Details

- Models from
  [`mi_model()`](https://dinesh-stat.github.io/miclin/reference/mi_model.md),
  [`mi_cox()`](https://dinesh-stat.github.io/miclin/reference/mi_model.md)
  and
  [`mi_finegray()`](https://dinesh-stat.github.io/miclin/reference/mi_model.md):
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html) gives one
  row per term with `estimate`, `std.error`, `statistic`, `df`,
  `p.value`, `conf.low` and `conf.high` (pooled by Rubin's rules for
  imputed data), and
  [`glance()`](https://generics.r-lib.org/reference/glance.html) one row
  describing the fit.

- Balance from
  [`mi_balance()`](https://dinesh-stat.github.io/miclin/reference/mi_balance.md):
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html) gives one
  row per covariate and sample (`"Unadjusted"`, `"Adjusted"`) with the
  standardized mean difference summarised over imputations (mean,
  median, minimum and maximum) and the variance ratio and
  Kolmogorov-Smirnov statistic after adjustment (means over
  imputations).

- Curves from
  [`mi_km()`](https://dinesh-stat.github.io/miclin/reference/mi_km.md)
  and
  [`mi_cif()`](https://dinesh-stat.github.io/miclin/reference/mi_km.md):
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html) gives the
  pooled curve with its confidence limits, by group; with `times`, the
  estimates at those times and the numbers at risk (averaged over
  imputations, and sums of weights for weighted curves).

With `exponentiate = TRUE` the estimate and confidence limits are ratios
(hazard, subdistribution hazard, odds or rate ratios); `std.error` and
`statistic` stay on the model (log) scale, as in broom.

## Examples

``` r
cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
w <- mi_weight(cc, treated ~ age + sex + diabetes + stage)
fit <- mi_cox(w, survival::Surv(time, event) ~ treated)
tidy(fit)
#> # A tibble: 1 × 8
#>   term    estimate std.error statistic    df p.value conf.low conf.high
#>   <chr>      <dbl>     <dbl>     <dbl> <dbl>   <dbl>    <dbl>     <dbl>
#> 1 treated    0.739     0.121     -2.49   Inf  0.0128    0.583     0.938
glance(fit)
#> # A tibble: 1 × 9
#>   family     m     n nevent design    estimand method approach variance         
#>   <chr>  <int> <dbl>  <dbl> <chr>     <chr>    <chr>  <chr>    <chr>            
#> 1 cox        1   513    297 weighting ATE      glm    NA       robust (sandwich…
tidy(mi_balance(w))
#> # A tibble: 14 × 9
#>    variable type  sample smd_mean smd_median  smd_min  smd_max var_ratio      ks
#>    <chr>    <chr> <fct>     <dbl>      <dbl>    <dbl>    <dbl>     <dbl>   <dbl>
#>  1 age      Cont… Unadj… -1.73e-1  -0.173    -1.73e-1 -1.73e-1     1.03  8.42e-2
#>  2 age      Cont… Adjus… -3.11e-3  -0.00311  -3.11e-3 -3.11e-3     0.996 4.39e-2
#>  3 sex_Male Bina… Unadj…  1.23e-2   0.0123    1.23e-2  1.23e-2    NA     6.14e-3
#>  4 sex_Male Bina… Adjus… -8.78e-3  -0.00878  -8.78e-3 -8.78e-3    NA     4.38e-3
#>  5 diabete… Bina… Unadj… -1.31e-1  -0.131    -1.31e-1 -1.31e-1    NA     5.26e-2
#>  6 diabete… Bina… Adjus… -4.37e-3  -0.00437  -4.37e-3 -4.37e-3    NA     1.75e-3
#>  7 stage_I  Bina… Unadj… -2.83e-1  -0.283    -2.83e-1 -2.83e-1    NA     1.30e-1
#>  8 stage_I  Bina… Adjus… -7.31e-4  -0.000731 -7.31e-4 -7.31e-4    NA     3.35e-4
#>  9 stage_II Bina… Unadj… -1.54e-1  -0.154    -1.54e-1 -1.54e-1    NA     6.84e-2
#> 10 stage_II Bina… Adjus… -1.69e-4  -0.000169 -1.69e-4 -1.69e-4    NA     7.47e-5
#> 11 stage_I… Bina… Unadj…  2.93e-1   0.293     2.93e-1  2.93e-1    NA     1.25e-1
#> 12 stage_I… Bina… Adjus… -7.83e-4  -0.000783 -7.83e-4 -7.83e-4    NA     3.33e-4
#> 13 stage_IV Bina… Unadj…  1.95e-1   0.195     1.95e-1  1.95e-1    NA     7.37e-2
#> 14 stage_IV Bina… Adjus…  1.97e-3   0.00197   1.97e-3  1.97e-3    NA     7.43e-4
head(tidy(mi_km(w, survival::Surv(time, event) ~ treated)))
#> # A tibble: 6 × 5
#>   strata  time estimate conf.low conf.high
#>   <chr>  <dbl>    <dbl>    <dbl>     <dbl>
#> 1 0       0.05    0.997    0.981     1.000
#> 2 0       0.06    0.995    0.979     0.999
#> 3 0       0.09    0.989    0.965     0.997
#> 4 0       0.13    0.984    0.957     0.994
#> 5 0       0.22    0.977    0.948     0.990
#> 6 0       0.24    0.973    0.944     0.987
```
