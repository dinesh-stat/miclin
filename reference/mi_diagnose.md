# Summarise missingness and variable types

`mi_diagnose()` describes how much is missing, where, and what kind of
variable each column is.
[`mi_recommend()`](https://dinesh-stat.github.io/miclin/reference/mi_recommend.md)
builds its plan from this summary, so it is a good first look at a
dataset before imputing.

## Usage

``` r
mi_diagnose(data, vars = NULL, id = NULL)
```

## Arguments

- data:

  A data frame.

- vars:

  Character vector of columns to describe. Defaults to all columns
  except `id`.

- id:

  Optional name of an identifier column, left out of the summary.

## Value

An object of class `mi_diagnosis`, a list with:

- `variables`: a data frame with one row per variable: `variable`,
  `type`, `n_missing`, `pct_missing`, `n_levels` and `min_level_n` (size
  of the smallest observed level, for categorical variables).

- `n`: number of rows.

- `n_complete_cases`, `frac_incomplete_cases`: rows with no missing
  value among `vars`.

- `frac_missing_cells`: share of all cells in `vars` that are missing.

- `pattern`: the missing-data pattern from
  [`mice::md.pattern()`](https://amices.org/mice/reference/md.pattern.html).

## Details

Variable types are:

- `"continuous"`: numeric with more than two distinct values.

- `"count"`: whole, non-negative numbers where over 30% are zero.

- `"binary"`: two distinct values (factor, logical, character or 0/1).

- `"nominal"`: an unordered factor or character with three or more
  levels.

- `"ordinal"`: an ordered factor with three or more levels.

- `"date"`: `Date` or `POSIXt`; never imputed or used as a predictor.

- `"other"`: anything else; never imputed.

## Examples

``` r
dx <- mi_diagnose(miclin_cohort, id = "id")
dx
#> 
#> ── Missing data diagnosis ──────────────────────────────────────────────────────
#> • 1000 rows, 11 variables.
#> • 513 complete cases; 48.7% of rows have a missing value.
#> • 5.5% of cells are missing.
#> • 4 variables with missing values.
#> 
#>  variable       type n_missing pct_missing
#>       crp continuous       187       18.7%
#>   smoking    nominal       158       15.8%
#>      egfr continuous       148       14.8%
#>       bmi continuous       112       11.2%
dx$variables
#>    variable       type n_missing pct_missing n_levels min_level_n
#> 1       age continuous         0       0.000       NA          NA
#> 2       sex     binary         0       0.000        2         492
#> 3       bmi continuous       112       0.112       NA          NA
#> 4  diabetes     binary         0       0.000        2         186
#> 5     stage    ordinal         0       0.000        4         156
#> 6   smoking    nominal       158       0.158        3         150
#> 7      egfr continuous       148       0.148       NA          NA
#> 8       crp continuous       187       0.187       NA          NA
#> 9   treated     binary         0       0.000        2         456
#> 10     time continuous         0       0.000       NA          NA
#> 11    event     binary         0       0.000        2         427
```
