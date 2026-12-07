# Truncate extreme weights

`mi_trim_weights()` truncates (winsorizes) weights: weights below the
lower bound are raised to it and weights above the upper bound lowered
to it. By default the bounds are the 1st and 99th percentiles of the
non-zero weights, computed separately in each imputation; with
`type = "fixed"` they are the values in `at`. Zero weights (patients
outside a restricted range) stay zero.

## Usage

``` r
mi_trim_weights(x, at = c(0.01, 0.99), type = c("quantile", "fixed"))
```

## Arguments

- x:

  A result of
  [`mi_weight()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md)
  (on imputed or complete data), or a numeric vector of weights.

- at:

  Two bounds: quantiles between 0 and 1 for `type = "quantile"` (`NA`
  for no lower or no upper bound), or weight values for
  `type = "fixed"`.

- type:

  `"quantile"` or `"fixed"`.

## Value

An object of the same class as `x` with truncated weights and the
attribute `"mi_trim"`: a data frame with columns `imputation`, `arm`,
`lower`, `upper`, `n_trimmed`, `max_before`, `max_after`, `ess_before`
and `ess_after`.

## Details

The result records, per imputation and treatment group, the effective
sample size (Kish), the largest weight and the number of weights
changed, before and after truncation, in the attribute `"mi_trim"`;
[`mi_ess()`](https://dinesh-stat.github.io/miclin/reference/mi_ess.md)
on the result gives the new effective sample sizes.

Related helpers: the `trim` argument of
[`mi_weight()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md)
caps only the largest weights at one quantile (with
[`WeightIt::trim()`](https://ngreifer.github.io/WeightIt/reference/trim.html))
when the weights are estimated;
[`combine_weights()`](https://dinesh-stat.github.io/miclin/reference/combine_weights.md)
can cap a product of weights;
[`crump_alpha()`](https://dinesh-stat.github.io/miclin/reference/crump_alpha.md)
and the `restrict` argument of
[`mi_weight()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md)
drop patients with extreme propensity scores instead of capping their
weights. Truncation lowers the variance at the price of some bias, and
changes the target population slightly; report it.

## Examples

``` r
w <- c(0.5, 1, 1.2, 2, 30)
mi_trim_weights(w, at = c(NA, 0.75))
#> [1] 0.5 1.0 1.2 2.0 2.0
#> attr(,"mi_trim")
#>   imputation arm lower upper n_trimmed max_before max_after ess_before
#> 1          1 all    NA     2         1         30         2   1.328006
#>   ess_after
#> 1  4.199252
cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
wt <- mi_weight(cc, treated ~ age + sex + diabetes + stage, estimand = "ATT")
wt2 <- mi_trim_weights(wt, at = c(0.01, 0.99))
attr(wt2, "mi_trim")
#>   imputation arm     lower    upper n_trimmed max_before max_after ess_before
#> 1          1   0 0.3513659 1.764161        12   1.999698  1.764161   229.4044
#> 2          1   1 0.3513659 1.764161         0   1.000000  1.000000   228.0000
#>   ess_after
#> 1   230.885
#> 2   228.000
```
