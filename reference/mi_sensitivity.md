# Delta-adjustment sensitivity analysis for data missing not at random

`mi_sensitivity()` asks how the result would change if the patients with
a missing value of `variable` differed systematically from what the
imputation model (which assumes missing at random) predicts. For each
`delta` it shifts the imputed values of `variable`, refits the outcome
model in every imputed dataset and pools the estimates with Rubin's
rules (a pattern-mixture "delta adjustment").

## Usage

``` r
mi_sensitivity(
  x,
  variable,
  delta,
  formula,
  family = "cox",
  term = NULL,
  cause = NULL,
  seed = NULL,
  ...
)

# S3 method for class 'mi_sensitivity'
tidy(x, ...)

# S3 method for class 'mi_sensitivity'
plot(x, ...)

# S3 method for class 'mi_sensitivity'
autoplot(object, ...)
```

## Arguments

- x:

  A `mids` or `mi_mids` object.

- variable:

  Name of the imputed variable to shift.

- delta:

  Numeric vector of shifts; include 0 for the reference.

- formula, family, cause:

  Outcome model, as in
  [`mi_model()`](https://dinesh-stat.github.io/miclin/reference/mi_model.md)
  (complete data within each imputation, model-based variance).

- term:

  Coefficient to report. Defaults to the first term of the model.

- seed:

  Seed for drawing binary values; `NULL` leaves the random number
  generator as it is.

- ...:

  Passed to the model function.

- object:

  An `mi_sensitivity` object.

## Value

An object of class `"mi_sensitivity"`: a data frame with one row per
`delta` and columns `delta`, `term`, `estimate`, `conf.low`, `conf.high`
and `p.value` (ratios except for linear models). It has
[`print()`](https://rdrr.io/r/base/print.html),
[`tidy()`](https://generics.r-lib.org/reference/tidy.html),
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) and
`autoplot()` methods.

## Details

- Continuous variables: `delta` is added to every imputed value.

- Binary variables (a two-level factor or a 0/1 number): `delta` is a
  shift on the log-odds scale. In each imputed dataset a logistic model
  for `variable` is fitted to the observed values with the predictors of
  the imputation model (`predictorMatrix`), coefficients are drawn from
  their approximate posterior as in `mice`'s `logreg` method, and the
  missing values are drawn again with probability
  \\\mathrm{logit}^{-1}(x\beta + \delta)\\.

`delta = 0` reproduces the original imputations. Only `variable` is
shifted: the other imputed variables are not imputed again given the
shifted values, so the analysis is a single-variable sensitivity
analysis. A `delta` at which the confidence interval starts to include
the null is a "tipping point".

## References

van Buuren S (2018). *Flexible Imputation of Missing Data*, 2nd edition,
section 9.2. Chapman and Hall/CRC.

## Examples

``` r
# \donttest{
imp <- mi_impute(miclin_cohort, treatment = "treated", time = "time",
                 event = "event", id = "id", m_rule = "fixed", m = 3,
                 seed = 1, check = FALSE)
s <- mi_sensitivity(imp, "egfr", delta = c(-20, -10, 0, 10),
                    formula = survival::Surv(time, event) ~ treated + egfr)
s
#> 
#> ── Delta-adjustment sensitivity analysis ───────────────────────────────────────
#> • Variable "egfr"; delta is added to the imputed values.
#> • 3 imputations; estimates pooled by Rubin's rules.
#> 
#>  delta    term estimate conf.low conf.high p.value
#>    -20 treated    0.844    0.715     0.997  0.0458
#>    -10 treated    0.845    0.716     0.998  0.0470
#>      0 treated    0.844    0.715     0.997  0.0455
#>     10 treated    0.842    0.713     0.994  0.0420
if (requireNamespace("ggplot2", quietly = TRUE)) plot(s)

# }
```
