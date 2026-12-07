# Extract completed data

A thin wrapper around
[`mice::complete()`](https://tidyr.tidyverse.org/reference/complete.html)
that drops the package's helper column `.nelson_aalen`.

## Usage

``` r
mi_complete(imp, action = "long", include = FALSE, drop_helpers = TRUE)
```

## Arguments

- imp:

  A `mids` or `mi_mids` object.

- action, include:

  Passed to
  [`mice::complete()`](https://tidyr.tidyverse.org/reference/complete.html).
  `action = "long"` stacks all imputations with `.imp` and `.id`
  columns; a number returns that single imputation.

- drop_helpers:

  If `TRUE` (the default), drop `.nelson_aalen`.

## Value

A data frame (or a list of data frames for `action = "all"`).

## Examples

``` r
# \donttest{
imp <- mi_impute(miclin_cohort, treatment = "treated", time = "time",
                 event = "event", id = "id", m_rule = "fixed", m = 2,
                 seed = 1)
#> ℹ Creating m = 2 imputations with maxit = 10 (fixed by the user).
long <- mi_complete(imp)
table(long$.imp)
#> 
#>    1    2 
#> 1000 1000 
# }
```
