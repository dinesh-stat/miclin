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
  competing = NULL,
  outcome = NULL,
  auxiliary = NULL,
  covariates = NULL,
  exclude = NULL,
  id = NULL,
  m_rule = c("von_hippel", "white", "fixed"),
  m = NULL,
  target_cv = 0.05,
  m_min = 5L,
  m_max = 100L,
  method_overrides = NULL,
  predictors = c("auto", "all", "quickpred"),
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

  Names of the follow-up time and event indicator for a survival
  outcome. Must be complete. `event` is 0/1, or, for competing risks, 0
  = censored and 1, 2, ... for the causes (or a factor whose first level
  is censoring).

- competing:

  Optional name of a complete 0/1 indicator of a competing event, for a
  0/1 `event`. See the section *Predictor matrix*.

- outcome:

  Name of a non-survival outcome column (numeric or binary).

- auxiliary:

  Names of extra columns used only as predictors.

- covariates:

  Names of the covariates of the analysis (outcome or propensity score)
  model. They are always used as predictors of every imputed variable,
  so the imputation model stays congenial with the analysis.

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

- predictors:

  How to build the predictor matrix: `"auto"` (the default; all
  variables when there are at most 25 candidate predictors, otherwise
  [`mice::quickpred()`](https://amices.org/mice/reference/quickpred.html)),
  `"all"` or `"quickpred"`. See the section *Predictor matrix*.

- mincor, minpuc:

  Passed to
  [`mice::quickpred()`](https://amices.org/mice/reference/quickpred.html)
  when it is used.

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

Run time and memory grow about linearly with `m` (and with `maxit` and
the number of rows), and every later analysis (matching, weighting,
models, tables) is repeated `m` times, so a large `m` (say over 50) on a
large cohort can take long.
[`print()`](https://rdrr.io/r/base/print.html) and
[`mi_impute()`](https://dinesh-stat.github.io/miclin/reference/mi_impute.md)
state the `m` chosen and why, and, after a pilot run, a rough run-time
estimate.

## Methods

Each incomplete variable gets `pmm` (continuous, counts and 0/1
numbers), `logreg` (binary factors), `polyreg` (unordered factors), or
`polr` (ordered factors). Categorical variables with a level of under 10
cases, and all variables when there are more than n/10 candidate
predictors, get `cart`. Complete variables, dates, `time`, `event` and
`treatment` are not imputed. `method_overrides` wins over every rule.

## Predictor matrix

The imputation model should contain every variable of the analysis model
(it should be *congenial* with it), or the imputations can bias the
analysis towards the null. By default (`predictors = "auto"`) every
variable that is not excluded therefore predicts every other, as long as
there are at most 25 candidate predictors (factors counted by their
dummy columns). With more, or with `predictors = "quickpred"`, the
matrix starts from
[`mice::quickpred()`](https://amices.org/mice/reference/quickpred.html)
instead, which keeps only predictors correlated with the variable or
with its missingness. `predictors = "all"` forces the full matrix.

Whatever the choice, `treatment`, `event`, `outcome`, `covariates`,
`auxiliary` and the Nelson-Aalen cumulative hazard (the helper column
`.nelson_aalen`) always predict every imputed variable, as White and
Royston (2009) recommend for survival analyses. Name the covariates of
the analysis or propensity score model in `covariates` so they are never
dropped. `time` itself, `id`, `exclude` and date columns are never used
as predictors, but stay in the imputed data.

With competing risks (an `event` with more than two values, or a
`competing` indicator), the single all-cause hazard is replaced by a
cause-specific Nelson-Aalen cumulative hazard (`.nelson_aalen_<cause>`)
and an indicator (`.event_<cause>`) for each cause, all used as
predictors, following Bartlett and Taylor (2016); the multi-cause
`event` column itself is then not a predictor.

## References

White IR, Royston P (2009). Imputing missing covariate values for the
Cox model. *Statistics in Medicine*, 28(15), 1982-1998.

Bartlett JW, Taylor JMG (2016). Missing covariates in competing risks
analysis. *Biostatistics*, 17(4), 751-763.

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
#> • maxit = 10 (heuristic: 20 when a variable is over 30% missing, otherwise 10;
#>   check convergence with `mi_check()`).
#> • Predictor matrix: all (14 candidate predictors (<= 25), so all are used).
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
