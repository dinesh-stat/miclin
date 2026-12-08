# Get started with miclin

This vignette walks through planning and running a multiple imputation
for a survival analysis with `miclin_cohort`, a simulated cohort of 1000
patients with four covariates missing at random.

``` r

library(miclin)
```

## 1. Look at the missing data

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
```

About half the rows have at least one missing value, so a complete-case
analysis would discard half the cohort.

## 2. Get a plan

Name the treatment, the survival outcome and the identifier. `miclin`
keeps the treatment and event indicator as predictors, adds the
Nelson-Aalen cumulative hazard as a predictor (White and Royston 2009),
and never imputes or uses the follow-up time directly.

The default rule for `m` runs a short pilot imputation and fits the Cox
model to estimate the fraction of missing information (von Hippel 2020).

``` r

plan <- mi_recommend(
  miclin_cohort,
  treatment = "treated", time = "time", event = "event", id = "id",
  pilot_m = 10, seed = 1
)
plan
#> 
#> ── Imputation plan ─────────────────────────────────────────────────────────────
#> • m = 37 (von Hippel rule: pilot FMI 0.23 (upper bound 0.42) from 10
#>   imputations).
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
```

Any part of the plan can be changed before imputing:

``` r

plan$method["bmi"] <- "norm"
```

## 3. Impute and check

To keep this vignette fast we use five imputations; use `plan$m` in
practice.

``` r

plan$m <- 5
imp <- mi_impute(miclin_cohort, plan, seed = 2026)
#> ℹ Creating m = 5 imputations with maxit = 10 (von Hippel rule: pilot FMI 0.23
#>   (upper bound 0.42) from 10 imputations); estimated run time about 1.7
#>   seconds.
#> Warning: Possible non-convergence (R-hat > 1.1) for "bmi".
#> ℹ Consider a larger `maxit` and look at `plot(imp)`.
imp
#> 
#> ── Multiply imputed data ───────────────────────────────────────────────────────
#> • 5 imputations of 1000 rows, maxit = 10.
#> • Imputed 4 variables: "bmi", "smoking", "egfr", and "crp".
#> • Seed 2026; ran in 1.5 secs.
#> ! 1 flag; run `mi_check(imp)` for details.
mi_check(imp)
#> 
#> ── Imputation checks ───────────────────────────────────────────────────────────
#> m = 5, maxit = 10.
#> 
#> ── Convergence (R-hat, second half of iterations) ──
#>  variable rhat_mean rhat_var  flag
#>       bmi     1.016    1.210  TRUE
#>   smoking     0.925    0.976 FALSE
#>      egfr     0.912    0.991 FALSE
#>       crp     0.935    0.947 FALSE
#> ── Plausibility (imputed vs observed) ──
#>  variable n_imputed out_of_range difference  flag
#>       bmi       112            0     -0.068 FALSE
#>   smoking       158           NA      0.017 FALSE
#>      egfr       148            0      0.040 FALSE
#>       crp       187            0      0.002 FALSE
```

`imp` is a regular `mids` object, so mice tools work on it:

``` r

plot(imp, c("bmi", "crp"))
```

![](get-started_files/figure-html/unnamed-chunk-7-1.png)

## 4. Baseline table for imputed data

[`tbl_summary_mi()`](https://dinesh-stat.github.io/miclin/reference/tbl_summary_mi.md)
works like
[`gtsummary::tbl_summary()`](https://www.danieldsjoberg.com/gtsummary/reference/tbl_summary.html)
but pools the statistics over the imputations: counts, percentages and
means are averaged, standard deviations are pooled as the root mean
variance, and medians and quartiles come from the stacked imputed data.
The “Unknown” rows show how many values were missing before imputation.

``` r

tbl <- tbl_summary_mi(
  imp, by = "treated",
  include = c("age", "sex", "bmi", "smoking", "egfr", "crp")
)
tbl
```

[TABLE]

The result is a `tbl_summary`, so the usual gtsummary functions work.
[`add_p_mi()`](https://dinesh-stat.github.io/miclin/reference/add_p_mi.md)
adds p-values pooled with Rubin’s rules, and `add_n()` reports the
number of values observed before imputation:

``` r

tbl |>
  gtsummary::add_overall() |>
  gtsummary::add_n() |>
  add_p_mi() |>
  gtsummary::bold_labels()
```

[TABLE]

To see how imputation changed the distributions, put the observed and
imputed summaries side by side:

``` r

tbl_summary_mi(imp, by = "treated", include = c("bmi", "smoking", "crp"),
               show = "both")
```

[TABLE]

## 5. Use the completed data

``` r

long <- mi_complete(imp)
head(long)
#>      id age    sex  bmi diabetes stage smoking egfr crp treated time event .imp
#> 1 P0001  71   Male 20.8       No    II  Former  100 3.2       1 5.60     0    1
#> 2 P0002  64   Male 24.7      Yes    IV Current  102 5.5       0 0.84     1    1
#> 3 P0003  71 Female 30.6       No    IV   Never  110 5.9       1 3.88     1    1
#> 4 P0004  68   Male 19.5      Yes    IV  Former   90 3.5       1 1.01     1    1
#> 5 P0005  64 Female 22.6       No     I Current   90 2.1       0 0.94     1    1
#> 6 P0006  68 Female 28.7       No     I   Never   66 2.9       0 7.68     0    1
#>   .id
#> 1   1
#> 2   2
#> 3   3
#> 4   4
#> 5   5
#> 6   6
```

## 6. Next steps

The same imputed data feed the causal workflow:
[`mi_match()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md)
and
[`mi_weight()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md)
match or weight within each imputation,
[`mi_balance()`](https://dinesh-stat.github.io/miclin/reference/mi_balance.md)
and
[`tbl_balance()`](https://dinesh-stat.github.io/miclin/reference/mi_balance.md)
check balance,
[`mi_cox()`](https://dinesh-stat.github.io/miclin/reference/mi_model.md),
[`mi_finegray()`](https://dinesh-stat.github.io/miclin/reference/mi_model.md)
and
[`mi_model()`](https://dinesh-stat.github.io/miclin/reference/mi_model.md)
fit pooled outcome models, and
[`mi_km()`](https://dinesh-stat.github.io/miclin/reference/mi_km.md) and
[`mi_cif()`](https://dinesh-stat.github.io/miclin/reference/mi_km.md)
pooled curves. See
[`vignette("causal-survival")`](https://dinesh-stat.github.io/miclin/articles/causal-survival.md),
and
[`vignette("complete-data")`](https://dinesh-stat.github.io/miclin/articles/complete-data.md)
for the same verbs on a data frame without imputation.
