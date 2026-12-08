# Outcome models with a variance that accounts for the propensity score

The standard errors of
[`mi_model()`](https://dinesh-stat.github.io/miclin/reference/mi_model.md)
after matching or weighting treat the weights as known. `mi_bootstrap()`
fits the same outcome model with a variance that also reflects the
estimation of the propensity score, in one of two ways:

## Usage

``` r
mi_bootstrap(
  x,
  formula,
  family = c("cox", "logistic", "linear", "poisson"),
  method = c("auto", "mestimation", "bootstrap"),
  R = 1000L,
  seed = NULL,
  parallel = FALSE
)
```

## Arguments

- x:

  A result of
  [`mi_match()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md)
  or
  [`mi_weight()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md),
  on imputed or complete data.

- formula:

  Outcome model formula, as in
  [`mi_model()`](https://dinesh-stat.github.io/miclin/reference/mi_model.md).

- family:

  `"cox"`, `"logistic"`, `"linear"` or `"poisson"`.

- method:

  `"auto"`, `"mestimation"` or `"bootstrap"`.

- R:

  Number of bootstrap resamples per imputation (default 1000; see
  "Number of resamples").

- seed:

  Seed for the resamples.

- parallel:

  Run the resamples with `future.apply`?

## Value

An `mi_pooled` object (also for complete data, with `m = 1`), as from
[`mi_model()`](https://dinesh-stat.github.io/miclin/reference/mi_model.md),
whose pooled variance includes the propensity score estimation;
`bootstrap = TRUE`, `variance` describes the method and `R` the number
of resamples.
[`generics::tidy()`](https://generics.r-lib.org/reference/tidy.html),
[`gtsummary::tbl_regression()`](https://www.danieldsjoberg.com/gtsummary/reference/tbl_regression.html)
and
[`mi_report()`](https://dinesh-stat.github.io/miclin/reference/mi_report.md)
use it and say how the variance was obtained.

## Details

- `"mestimation"`: M-estimation (stacked estimating equations of the
  propensity score and outcome models) with
  [`WeightIt::glm_weightit()`](https://ngreifer.github.io/WeightIt/reference/glm_weightit.html)
  or
  [`WeightIt::coxph_weightit()`](https://ngreifer.github.io/WeightIt/reference/coxph_weightit.html).
  Fast and exact in large samples; available for weighting with methods
  that store their estimating equations (such as `"glm"`, `"cbps"`,
  `"ebal"`), and only when the weights were not truncated or restricted
  afterwards. It needs 'WeightIt' 2.2.0 or later: earlier versions treat
  the weights of Cox models as fixed or compute their M-estimation
  variance incorrectly, and have known errors in the M-estimation
  variance of some weighting methods. Each fit is checked to have used
  the M-estimation variance (`vcov_type = "asympt"`); otherwise
  `mi_bootstrap()` stops.

- `"bootstrap"`: a nonparametric bootstrap of the whole propensity score
  and outcome pipeline. In each imputed dataset, patients are resampled
  `R` times; in every resample the matching or weighting is redone with
  the original settings (method, estimand, truncation, restriction,
  caliper) and the outcome model refitted. The bootstrap variance
  replaces the within-imputation variance, and the estimates are pooled
  over imputations with Rubin's rules.

`"auto"` (the default) uses M-estimation when available and the
bootstrap otherwise, with a message saying why: always for matching, for
truncated or restricted weights, for weighting methods without
M-estimation, and whenever the installed 'WeightIt' is older than 2.2.0.

## Number of resamples

The bootstrap standard error has Monte Carlo error: its relative
standard error is about \\1/\sqrt{2R}\\, so about 2 percent with the
default `R = 1000` but 5 percent with `R = 200`. Use at least 1000
resamples for standard errors and confidence intervals that will be
reported, and set `seed` so that they can be reproduced. Smaller values
are fine for a quick look.

## Impute, then bootstrap

The bootstrap resamples within each completed dataset and combines with
Rubin's rules ("impute, then bootstrap"; Schomaker and Heumann 2018). It
is valid when the imputation model is congenial with the analysis (see
[`mi_recommend()`](https://dinesh-stat.github.io/miclin/reference/mi_recommend.md))
and costs `m * R` analyses. The alternative, "bootstrap, then impute"
(resample the incomplete data and impute each resample), is more robust
to an uncongenial imputation model but costs `R` complete imputations;
run it yourself by resampling the data, calling
[`mi_impute()`](https://dinesh-stat.github.io/miclin/reference/mi_impute.md)
and then this pipeline on each resample.

## Reproducibility

With `seed`, every resample gets its own seed drawn once at the start,
so results are the same with `parallel = TRUE` (which uses
[`future.apply::future_lapply()`](https://future.apply.futureverse.org/reference/future_lapply.html)
with the active `future` plan) and without. The random number stream of
the session is saved and restored.

## References

Schomaker M, Heumann C (2018). Bootstrap inference when using multiple
imputation. *Statistics in Medicine* 37, 2252-2266.

Greifer N (2024). WeightIt: Weighting for covariate balance in
observational studies. R package.

## Examples

``` r
cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
w <- mi_weight(cc, treated ~ age + sex + diabetes + stage)
# R only matters if M-estimation is not available; it is kept small here.
fit <- mi_bootstrap(w, survival::Surv(time, event) ~ treated, R = 50, seed = 1)
tidy(fit)
#> # A tibble: 1 × 9
#>   term    estimate std.error statistic    df p.value conf.low conf.high   fmi
#>   <chr>      <dbl>     <dbl>     <dbl> <dbl>   <dbl>    <dbl>     <dbl> <dbl>
#> 1 treated    0.739     0.110     -2.74   512 0.00629    0.596     0.918     0
# \donttest{
m <- mi_match(cc, treated ~ age + sex + diabetes + stage)
mi_bootstrap(m, survival::Surv(time, event) ~ treated, R = 50, seed = 1)
#> ℹ Using the bootstrap (50 resamples per imputation): M-estimation is not
#>   available because it needs weighting, not matching.
#> 
#> ── Pooled Cox model ────────────────────────────────────────────────────────────
#> • Complete data; matching (ATT).
#> • Variance: bootstrap standard errors (50 resamples per imputation, propensity
#>   score re-estimated in each).
#> 
#>     term    HR conf.low conf.high p.value fmi
#>  treated 0.738    0.598     0.912 0.00505   0
# }
```
