# Effective sample size per arm

For weighting, the effective sample size of each arm is \\(\sum w)^2 /
\sum w^2\\ (Kish). For matching it is the number of matched patients in
each arm (patients with a non-zero weight).

## Usage

``` r
mi_ess(x)
```

## Arguments

- x:

  A result of
  [`mi_match()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md)
  or
  [`mi_weight()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md).

## Value

A data frame with columns `imputation` (`"1"`, `"2"`, ... and, for
imputed data, `"mean"`), `arm`, `n` (patients in the arm before matching
or weighting) and `ess`.

## Examples

``` r
cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
mi_ess(mi_weight(cc, treated ~ age + sex + stage))
#>   imputation arm   n      ess
#> 1          1   0 285 273.2772
#> 2          1   1 228 214.0773
```
