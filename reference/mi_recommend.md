# Recommend an imputation plan

`mi_recommend()` proposes everything
[`mi_impute()`](https://dinesh-stat.github.io/miclin/reference/mi_impute.md)
needs: the number of imputations `m`, a mice method for each variable, a
predictor matrix and the number of iterations, and records the reason
for each choice. Print the result to review it; change any element
before imputing.

## Usage

``` r
mi_recommend(
  data,
  treatment = NULL,
  time = NULL,
  event = NULL,
  outcome = NULL,
  auxiliary = NULL,
  exclude = NULL,
  id = NULL,
  m_rule = c("von_hippel", "white", "fixed"),
  m = NULL,
  target_cv = 0.05,
  m_min = 5L,
  m_max = 100L,
  method_overrides = NULL,
  mincor = 0.1,
  minpuc = 0.25,
  pilot_m = 20L,
  seed = NULL
)
```

## Arguments

- data:

  A data frame.

- treatment:

  Name of the treatment column. Must be complete.

- time, event:

  Names of the follow-up time and event indicator (0/1) for a survival
  outcome. Must be complete.

- outcome:

  Name of a non-survival outcome column (numeric or binary).

- auxiliary:

  Names of extra columns used only as predictors.

- exclude:

  Names of columns that are neither imputed nor used as predictors (for
  example dates or free text). They stay in the data.

- id:

  Name of an identifier column. It stays in the data but is neither
  imputed nor used as a predictor.

- m_rule:

  One of `"von_hippel"`, `"white"` or `"fixed"`.

- m:

  Number of imputations when `m_rule = "fixed"`.

- target_cv:

  Target coefficient of variation for the von Hippel rule.

- m_min, m_max:

  Bounds on `m`.

- method_overrides:

  Named character vector of mice methods, for example
  `c(bmi = "norm", egfr = "~ I(...)")`.

- mincor, minpuc:

  Passed to
  [`mice::quickpred()`](https://amices.org/mice/reference/quickpred.html).

- pilot_m:

  Number of imputations in the von Hippel pilot run.

- seed:

  Seed for the pilot run.

## Value

An object of class `mi_plan`, a list with `m`, `method`,
`predictorMatrix`, `maxit`, `reasons` (a data frame with the variable,
type, percent missing, method and reason), `m_details`, `roles`, `flags`
and `diagnosis`.

## Number of imputations

- `"von_hippel"` (default): runs a quick pilot imputation with `pilot_m`
  imputations, fits the analysis model (a Cox model of `time` and
  `event` on `treatment` and the covariates, or a linear or logistic
  model of `outcome`), and applies
  [`m_rule_von_hippel()`](https://dinesh-stat.github.io/miclin/reference/m_rule_white.md)
  to the largest fraction of missing information. Without an outcome it
  falls back to `"white"`.

- `"white"`:
  [`m_rule_white()`](https://dinesh-stat.github.io/miclin/reference/m_rule_white.md),
  100 times the share of incomplete rows.

- `"fixed"`: uses `m` as given.

## Methods

Each incomplete variable gets `pmm` (continuous, counts and 0/1
numbers), `logreg` (binary factors), `polyreg` (unordered factors), or
`polr` (ordered factors). Categorical variables with a level of under 10
cases, and all variables when there are more than n/10 candidate
predictors, get `cart`. Complete variables, dates, `time`, `event` and
`treatment` are not imputed. `method_overrides` wins over every rule.

## Predictor matrix

Starts from
[`mice::quickpred()`](https://amices.org/mice/reference/quickpred.html)
and then always includes `treatment`, `event`, `outcome`, `auxiliary`
variables and the Nelson-Aalen cumulative hazard (stored in the helper
column `.nelson_aalen`) as predictors, as White and Royston (2009)
recommend for survival analyses. `time` itself, `id`, `exclude` and date
columns are never used as predictors, but stay in the imputed data.

## References

White IR, Royston P (2009). Imputing missing covariate values for the
Cox model. *Statistics in Medicine*, 28(15), 1982-1998.

## Examples

``` r
plan <- mi_recommend(
  miclin_cohort,
  treatment = "treated", time = "time", event = "event",
  id = "id", m_rule = "white"
)
plan
#> 
#> ── Imputation plan ─────────────────────────────────────────────────────────────
#> • m = 49 (White rule: 48.7% of rows incomplete).
#> • maxit = 10.
#> 
#> ── Methods ──
#> 
#> • id (nominal, 0.0% missing): not imputed; identifier; kept in the data, not
#>   used.
#> • bmi (continuous, 11.2% missing): pmm; continuous; pmm keeps observed values,
#>   robust to skew.
#> • smoking (nominal, 15.8% missing): polyreg; unordered factor, 3+ levels.
#> • egfr (continuous, 14.8% missing): pmm; continuous; pmm keeps observed values,
#>   robust to skew.
#> • crp (continuous, 18.7% missing): pmm; continuous; pmm keeps observed values,
#>   robust to skew.
#> • treated (binary, 0.0% missing): not imputed; treatment; complete, used as
#>   predictor.
#> • time (continuous, 0.0% missing): not imputed; follow-up time; not imputed,
#>   not a predictor.
#> • event (binary, 0.0% missing): not imputed; event indicator; complete, used as
#>   predictor.
#> • .nelson_aalen (continuous, 0.0% missing): not imputed; helper: Nelson-Aalen
#>   cumulative hazard, predictor only.
#> • Complete, used as predictors: age, sex, diabetes, and stage.
#> 

# Change a method before imputing
plan$method["bmi"] <- "norm"
```
