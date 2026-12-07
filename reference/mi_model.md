# Outcome models after matching or weighting, pooled over imputations

`mi_model()` fits an outcome model in each imputed dataset (after
matching or weighting when `x` comes from
[`mi_match()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md)
or
[`mi_weight()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md))
and pools the estimates with Rubin's rules using
[`mice::pool()`](https://amices.org/mice/reference/pool.html), with the
Barnard-Rubin degrees of freedom. On complete data (a data frame, or a
`matchit` or `weightit` object) it fits one model. `mi_cox()` and
`mi_finegray()` are shortcuts for `family = "cox"` and `"finegray"`.

## Usage

``` r
mi_model(
  x,
  formula,
  family = c("cox", "finegray", "logistic", "linear", "poisson"),
  weights = NULL,
  robust = NULL,
  cluster = "auto",
  cause = NULL,
  ties = c("efron", "breslow", "exact"),
  ...
)

mi_cox(
  x,
  formula,
  robust = NULL,
  cluster = "auto",
  ties = c("efron", "breslow", "exact"),
  weights = NULL,
  ...
)

mi_finegray(x, formula, cause, cluster = "auto", weights = NULL, ...)
```

## Arguments

- x:

  A data frame, a `mids` or `mi_mids`, or a result of
  [`mi_match()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md)
  or
  [`mi_weight()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md).

- formula:

  Model formula. For `"cox"`, `Surv(time, event) ~ ...`.

- family:

  One of `"cox"`, `"finegray"`, `"logistic"`, `"linear"`, `"poisson"`.

- weights:

  For a data frame or `mids`: optional name of a column of weights, for
  example from
  [`ipmw_weights()`](https://dinesh-stat.github.io/miclin/reference/ip_weights.md)
  or
  [`combine_weights()`](https://dinesh-stat.github.io/miclin/reference/combine_weights.md).

- robust:

  Use a robust variance? Defaults to `TRUE` with matching, weighting or
  `weights`, and `FALSE` otherwise.

- cluster:

  `"auto"` (cluster on `subclass` for matching without replacement),
  `NULL` for no clustering, or the name of a column.

- cause:

  For `"finegray"`: the event of interest, a level of the status factor.

- ties:

  Method for ties in Cox models.

- ...:

  Passed to the model function.

## Value

With imputed data, an object of class `"mi_pooled"`: a list with `fits`
(a `mira`), `pooled` (a `mipo`), `variance` (a description), `m`,
`approach`, `estimand`, `design`, `family`, `treatment`, `formula`, `n`
(patients used, averaged over imputations) and `method`. With complete
data, an object of class `"mi_single"` with `fit` in place of `fits` and
`pooled`. Both work with
[`gtsummary::tbl_regression()`](https://www.danieldsjoberg.com/gtsummary/reference/tbl_regression.html)
and
[`tbl_cox_compare()`](https://dinesh-stat.github.io/miclin/reference/tbl_cox_compare.md).

## Details

Families:

- `"cox"`:
  [`survival::coxph()`](https://rdrr.io/pkg/survival/man/coxph.html)
  with a
  [`survival::Surv()`](https://rdrr.io/pkg/survival/man/Surv.html)
  outcome.

- `"finegray"`: Fine-Gray subdistribution hazards for competing risks,
  with
  [`survival::finegray()`](https://rdrr.io/pkg/survival/man/finegray.html)
  and a weighted
  [`survival::coxph()`](https://rdrr.io/pkg/survival/man/coxph.html).
  The outcome is `Surv(time, status)` where `status` is a factor whose
  first level is censoring; `cause` is the event of interest.

- `"logistic"`, `"linear"`, `"poisson"`: generalized linear models;
  after matching or weighting, or with `weights`, fitted with
  [`survey::svyglm()`](https://rdrr.io/pkg/survey/man/svyglm.html) for a
  robust (sandwich) variance.

The variance follows the design:

- **Matching without replacement**: matching weights and a robust
  variance clustered on the matched set (`subclass`).

- **Matching with replacement**: matching weights and a robust variance
  clustered on the patient.

- **Weighting** (or `weights` given): weights and a robust (sandwich)
  variance. This treats the weights as fixed and ignores the estimation
  of the propensity score: for the ATE it is usually conservative, but
  for the ATT, ATO and other estimands it can be too small. For an exact
  (M-estimation) variance on complete data, refit with
  [`WeightIt::glm_weightit()`](https://ngreifer.github.io/WeightIt/reference/glm_weightit.html)
  or
  [`WeightIt::coxph_weightit()`](https://ngreifer.github.io/WeightIt/reference/coxph_weightit.html);
  this is planned for a later version of miclin.

- **No matching or weighting**: the model-based variance, unless
  `robust = TRUE`. Fine-Gray models always use the robust variance.

For Cox models the proportional hazards assumption is checked with
[`survival::cox.zph()`](https://rdrr.io/pkg/survival/man/cox.zph.html)
in each imputation; the share of imputations with a global test p \<
0.05 is stored in the attribute `"ph_check"`.

## Examples

``` r
cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
w <- mi_weight(cc, treated ~ age + sex + diabetes + stage)
mi_cox(w, survival::Surv(time, event) ~ treated)
#> 
#> ── Cox model ───────────────────────────────────────────────────────────────────
#> • Complete data; weighting (ATE).
#> • Variance: robust (sandwich) standard errors.
#> ℹ Standard errors treat the estimated weights as fixed and ignore the
#>   estimation of the propensity score; use mi_bootstrap() for a variance that
#>   accounts for it.
#> • Proportional hazards: global test p = 0.54.
#> 
#>     term    HR conf.low conf.high p.value
#>  treated 0.739    0.583     0.938  0.0128
# \donttest{
imp <- mi_impute(miclin_cohort, treatment = "treated", time = "time",
                 event = "event", id = "id", m_rule = "fixed", m = 3,
                 seed = 1, check = FALSE)
#> ℹ Creating m = 3 imputations with maxit = 10 (fixed by the user).
crude <- mi_cox(imp, survival::Surv(time, event) ~ treated)
crude
#> 
#> ── Pooled Cox model ────────────────────────────────────────────────────────────
#> • 3 imputations; no matching or weighting.
#> • Variance: model-based standard errors; pooled by Rubin's rules.
#> • Proportional hazards: global test p < 0.05 in 0% of imputations.
#> 
#>     term    HR conf.low conf.high p.value     fmi
#>  treated 0.825    0.699     0.974  0.0231 0.00349
wi <- mi_weight(imp, treated ~ age + sex + bmi + diabetes + stage +
                  smoking + egfr + crp)
summary(mi_cox(wi, survival::Surv(time, event) ~ treated))
#>      term       HR  conf.low conf.high     p.value         fmi
#> 1 treated 0.782565 0.6589762 0.9293323 0.005257967 0.003776217
# }
```
