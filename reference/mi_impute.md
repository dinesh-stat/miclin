# Impute missing data from a plan

`mi_impute()` runs
[`mice::mice()`](https://amices.org/mice/reference/mice.html) with the
settings of an
[mi_plan](https://dinesh-stat.github.io/miclin/reference/mi_recommend.md)
and returns an `mi_mids` object. It is a `mids` object with the plan,
seed and run time attached, so every mice function (and later MatchThem
and cobalt) still works on it.

## Usage

``` r
mi_impute(
  data,
  plan = NULL,
  ...,
  covariates = NULL,
  maxit = NULL,
  parallel = FALSE,
  n_core = NULL,
  seed = NULL,
  check = TRUE,
  verbose = FALSE
)
```

## Arguments

- data:

  A data frame: the same data the plan was made from.

- plan:

  An `mi_plan` from
  [`mi_recommend()`](https://dinesh-stat.github.io/miclin/reference/mi_recommend.md).
  If `NULL`, one is made with `mi_recommend(data, ...)`.

- ...:

  Passed to
  [`mi_recommend()`](https://dinesh-stat.github.io/miclin/reference/mi_recommend.md)
  when `plan` is `NULL`.

- covariates:

  Names of the covariates of the analysis or propensity score model.
  They are forced into the predictor matrix as predictors of every
  imputed variable (with the plan's treatment, event and Nelson-Aalen
  term), so the imputation model is congenial with the analysis. See
  [`mi_recommend()`](https://dinesh-stat.github.io/miclin/reference/mi_recommend.md).

- maxit:

  Number of mice iterations. Overrides the plan's `maxit`, which comes
  from a simple heuristic (20 when any variable is over 30% missing,
  otherwise 10); check convergence with
  [`mi_check()`](https://dinesh-stat.github.io/miclin/reference/mi_check.md)
  either way.

- parallel:

  If `TRUE`, run
  [`mice::futuremice()`](https://amices.org/mice/reference/futuremice.html)
  with the active `future` plan. Needs the 'future' and 'furrr'
  packages.

- n_core:

  Number of cores for `parallel = TRUE`.

- seed:

  Random seed. Strongly recommended; if `NULL`, one is drawn, stored on
  the result and reported in a message.

- check:

  If `TRUE` (the default), run
  [`mi_check()`](https://dinesh-stat.github.io/miclin/reference/mi_check.md)
  and warn about convergence or plausibility problems.

- verbose:

  If `TRUE`, show mice's iteration log.

## Value

An object of class `c("mi_mids", "mids")`. The plan, seed, run time and
check result are stored in the attributes `mi_plan`, `mi_seed`,
`mi_runtime` and `mi_check`. For survival plans the imputed data include
the helper column `.nelson_aalen`;
[`mi_complete()`](https://dinesh-stat.github.io/miclin/reference/mi_complete.md)
drops it.

## Cost

Each imputation runs `maxit` rounds of chained equations over all
incomplete variables, so time grows with `m`, `maxit`, the number of
rows and the number of predictors; memory holds the `m` sets of imputed
values. Later steps call
[`mice::complete()`](https://tidyr.tidyverse.org/reference/complete.html)
once per imputation, which copies the whole data set each time; with a
large cohort and large `m` prefer `parallel = TRUE` and keep only the
columns you need.

## Examples

``` r
# \donttest{
plan <- mi_recommend(miclin_cohort, treatment = "treated",
                     time = "time", event = "event", id = "id",
                     m_rule = "fixed", m = 5)
imp <- mi_impute(miclin_cohort, plan, seed = 2024)
#> ℹ Creating m = 5 imputations with maxit = 10 (fixed by the user).
#> Warning: Possible non-convergence (R-hat > 1.1) for "bmi" and "smoking".
#> ℹ Consider a larger `maxit` and look at `plot(imp)`.
imp
#> 
#> ── Multiply imputed data ───────────────────────────────────────────────────────
#> • 5 imputations of 1000 rows, maxit = 10.
#> • Imputed 4 variables: "bmi", "smoking", "egfr", and "crp".
#> • Seed 2024; ran in 1.1 secs.
#> ! 2 flags; run `mi_check(imp)` for details.
#> ℹ m = 5 is below the White rule (49)
head(mi_complete(imp, action = 1))
#>      id age    sex  bmi diabetes stage smoking egfr crp treated time event
#> 1 P0001  71   Male 20.8       No    II  Former  100 3.2       1 5.60     0
#> 2 P0002  64   Male 24.7      Yes    IV Current  102 5.5       0 0.84     1
#> 3 P0003  71 Female 30.6       No    IV   Never  110 5.9       1 3.88     1
#> 4 P0004  68   Male 19.5      Yes    IV  Former   90 2.5       1 1.01     1
#> 5 P0005  64 Female 22.6       No     I Current   90 2.1       0 0.94     1
#> 6 P0006  68 Female 28.7       No     I   Never   66 2.9       0 7.68     0
# }
```
