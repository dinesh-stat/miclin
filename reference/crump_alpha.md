# Optimal propensity score bounds of Crump et al. (2009)

Returns \\\alpha\\ such that keeping patients with propensity score in
\\\[\alpha, 1 - \alpha\]\\ minimises the variance of the estimated
average treatment effect under homoscedasticity. \\\alpha = 0\\ means no
restriction is needed.

## Usage

``` r
crump_alpha(ps)
```

## Arguments

- ps:

  Propensity scores.

## Value

A number in \\\[0, 0.5)\\.

## Examples

``` r
crump_alpha(stats::plogis(stats::rnorm(500, sd = 2)))
#> [1] 0.09250948
```
