# Truncate extreme weights

`mi_trim_weights()` truncates (winsorizes) weights. By default only the
largest weights are lowered: weights above the 99th percentile of the
non-zero weights of their treatment arm are set to that percentile,
separately in each imputation. A lower bound is applied only when
`lower` is given. With `type = "fixed"`, `upper` and `lower` are weight
values instead of quantiles. Zero weights (patients outside a restricted
range) stay zero.

## Usage

``` r
mi_trim_weights(
  x,
  upper = 0.99,
  lower = NULL,
  type = c("quantile", "fixed"),
  by_arm = TRUE,
  arm = NULL
)
```

## Arguments

- x:

  A result of
  [`mi_weight()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md)
  (on imputed or complete data), or a numeric vector of weights.

- upper:

  Upper bound: a quantile between 0 and 1 for `type = "quantile"`
  (default 0.99), or a weight value for `type = "fixed"`. `NULL` for
  none.

- lower:

  Optional lower bound, on the same scale as `upper`. `NULL` (the
  default) leaves small weights unchanged.

- type:

  `"quantile"` or `"fixed"`.

- by_arm:

  Compute quantile bounds separately in each treatment arm (the
  default)? Ignored for fixed bounds.

- arm:

  For a numeric `x`: optional treatment vector of the same length, for
  bounds within arm. Without it the bounds are computed over all
  weights.

## Value

An object of the same class as `x` with truncated weights and the
attribute `"mi_trim"`: a data frame with columns `imputation`, `arm`,
`lower`, `upper`, `n_trimmed`, `max_before`, `max_after`, `ess_before`
and `ess_after`.

## Details

The `trim` argument of
[`mi_weight()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md)
uses this same rule (`trim = 0.99` is
`mi_trim_weights(x, upper = 0.99)`), so both give the same weights.
[`combine_weights()`](https://dinesh-stat.github.io/miclin/reference/combine_weights.md)
caps a product of weights at one overall quantile, since it does not
know the treatment arms.

The result records, per imputation and treatment arm, the effective
sample size (Kish), the largest weight and the number of weights
changed, before and after truncation, in the attribute `"mi_trim"`;
[`mi_ess()`](https://dinesh-stat.github.io/miclin/reference/mi_ess.md)
on the result gives the new effective sample sizes.

[`crump_alpha()`](https://dinesh-stat.github.io/miclin/reference/crump_alpha.md)
and the `restrict` argument of
[`mi_weight()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md)
drop patients with extreme propensity scores instead of capping their
weights. Truncation lowers the variance at the price of some bias, and
changes the target population slightly; report it.

## Examples

``` r
w <- c(0.5, 1, 1.2, 2, 30)
mi_trim_weights(w, upper = 0.75)
#> [1] 0.5 1.0 1.2 2.0 2.0
#> attr(,"mi_trim")
#>   imputation arm lower upper n_trimmed max_before max_after ess_before
#> 1          1 all    NA     2         1         30         2   1.328006
#>   ess_after
#> 1  4.199252
cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
wt <- mi_weight(cc, treated ~ age + sex + diabetes + stage, estimand = "ATT")
wt2 <- mi_trim_weights(wt)
attr(wt2, "mi_trim")
#>   imputation arm lower    upper n_trimmed max_before max_after ess_before
#> 1          1   0    NA 1.851799         3   1.999698  1.851799   229.4044
#> 2          1   1    NA 1.000000         0   1.000000  1.000000   228.0000
#>   ess_after
#> 1   230.074
#> 2   228.000
```
