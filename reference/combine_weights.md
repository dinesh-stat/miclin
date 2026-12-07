# Combine weights

Multiplies weight vectors, for example treatment weights from
[`mi_weight()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md)
with missingness or censoring weights, and optionally stabilizes and
trims the product.

## Usage

``` r
combine_weights(..., stabilize = FALSE, trim = NULL)
```

## Arguments

- ...:

  Numeric weight vectors of the same length.

- stabilize:

  Divide by the mean of the non-zero weights?

- trim:

  Optional quantile, such as `0.99`, at which to cap the non-zero
  weights.

## Value

A numeric vector.

## Examples

``` r
combine_weights(c(1, 2, 0, 4), c(1, 0.5, 3, 1))
#> [1] 1 1 0 4
combine_weights(c(1, 2, 0, 40), stabilize = TRUE, trim = 0.75)
#> [1] 0.125 0.250 0.000 2.625
```
