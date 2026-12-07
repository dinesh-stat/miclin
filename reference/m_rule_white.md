# Rules for the number of imputations

`m_rule_white()` applies the rule of thumb from White, Royston and Wood
(2011): use at least as many imputations as the percentage of incomplete
cases. `m_rule_von_hippel()` applies von Hippel's (2020) two-stage rule:
from a pilot estimate of the fraction of missing information (FMI),
choose `m` so that the standard error would vary by no more than
`target_cv` (as a coefficient of variation) if the imputation were
repeated.

## Usage

``` r
m_rule_white(frac_incomplete, m_min = 5L, m_max = 100L)

m_rule_von_hippel(
  fmi,
  pilot_m,
  target_cv = 0.05,
  conservative = TRUE,
  m_min = 5L,
  m_max = 100L
)
```

## Arguments

- frac_incomplete:

  Share of rows with at least one missing value, between 0 and 1.

- m_min, m_max:

  Bounds on the result.

- fmi:

  Largest fraction of missing information across the terms of interest,
  from a pilot imputation.

- pilot_m:

  Number of imputations used in the pilot.

- target_cv:

  Largest acceptable coefficient of variation of the standard error
  across repeated imputations.

- conservative:

  If `TRUE` (the default), use the upper bound of a 95% confidence
  interval for the FMI, as von Hippel recommends.

## Value

A single integer.

## Details

Both results are bounded by `m_min` and `m_max`.

## References

White IR, Royston P, Wood AM (2011). Multiple imputation using chained
equations: issues and guidance for practice. *Statistics in Medicine*,
30(4), 377-399.

von Hippel PT (2020). How many imputations do you need? A two-stage
calculation using a quadratic rule. *Sociological Methods & Research*,
49(3), 699-718.

## Examples

``` r
m_rule_white(0.3)
#> [1] 30
m_rule_von_hippel(fmi = 0.2, pilot_m = 20)
#> [1] 22
```
