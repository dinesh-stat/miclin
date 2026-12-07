# Effective sample size per arm

The effective sample size of each arm is Kish's \\(\sum w)^2 / \sum
w^2\\, computed from the weighting weights or the matching weights. For
1:1 matching without replacement it equals the number of matched
patients; with ratio, replacement or full matching it accounts for the
unequal matching weights.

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
or weighting), `n_kept` (patients with a non-zero weight) and `ess`.

## Examples

``` r
cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
mi_ess(mi_weight(cc, treated ~ age + sex + stage))
#>   imputation arm   n n_kept      ess
#> 1          1   0 285    285 273.2772
#> 2          1   1 228    228 214.0773
```
