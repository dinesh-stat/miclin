# Delta-adjustment sensitivity analysis for data missing not at random

`mi_sensitivity()` asks how the result would change if the patients with
a missing value of `variable` differed systematically from what the
imputation model (which assumes missing at random) predicts. For each
`delta` the data are imputed again with the same settings as `x`
(methods, predictor matrix, iterations, `m` and seed), with the imputed
values of `variable` shifted by `delta` inside the chained equations
(through the `post` argument of
[`mice::mice()`](https://amices.org/mice/reference/mice.html)), so the
other imputed variables are imputed given the shifted values. The
analysis is then run on each set of imputations and pooled with Rubin's
rules (a pattern-mixture "delta adjustment"; van Buuren 2018, section
9.2).

## Usage

``` r
mi_sensitivity(
  x,
  variable,
  delta,
  formula = NULL,
  family = "cox",
  term = NULL,
  cause = NULL,
  seed = NULL,
  analysis = NULL,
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

  Outcome model for the default analysis,
  [`mi_model()`](https://dinesh-stat.github.io/miclin/reference/mi_model.md)
  on the imputed data (model-based variance).

- term:

  Coefficient to report. Defaults to the first variable on the right of
  `formula` (matched by name or, for a factor, by prefix), or the
  treatment of the analysis result.

- seed:

  Seed for the shifted imputations. Defaults to the seed of `x`.

- analysis:

  Optional function that takes the imputed data (a `mids` object with
  the class of `x`) and returns a pooled result that
  [`generics::tidy()`](https://generics.r-lib.org/reference/tidy.html)
  understands, such as `function(imp) mi_cox(mi_weight(imp, ps), f)` to
  repeat the whole matching or weighting pipeline for every delta. When
  given, `formula` and `family` are not needed (give `family` to set the
  effect scale of the plot).

- ...:

  Passed to
  [`mi_model()`](https://dinesh-stat.github.io/miclin/reference/mi_model.md)
  in the default analysis.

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
  shift on the log-odds scale. After `variable` is imputed in each
  iteration, a logistic model for it is fitted to the observed values
  with the predictors of the imputation model, coefficients are drawn
  from their approximate posterior as in `mice`'s `logreg` method, and
  the missing values are drawn again with probability
  \\\mathrm{logit}^{-1}(x\beta + \delta)\\.

`delta = 0` is exactly the standard analysis of `x`: its imputations are
used as they are. The other deltas reuse the seed of `x` (or `seed`), so
they share its random numbers and differ from it only by the shift when
`x` was made by
[`mi_impute()`](https://dinesh-stat.github.io/miclin/reference/mi_impute.md)
or [`mice::mice()`](https://amices.org/mice/reference/mice.html) with a
seed. A `delta` at which the confidence interval starts to include the
null is a "tipping point".

The random number stream of the session is saved and restored, so
calling `mi_sensitivity()` does not change later random numbers.

## References

van Buuren S (2018). *Flexible Imputation of Missing Data*, 2nd edition,
section 9.2. Chapman and Hall/CRC.

## Examples

``` r
# \donttest{
imp <- mi_impute(miclin_cohort, treatment = "treated", time = "time",
                 event = "event", id = "id", m_rule = "fixed", m = 3,
                 seed = 1, check = FALSE)
#> ℹ Creating m = 3 imputations with maxit = 10 (fixed by the user).
s <- mi_sensitivity(imp, "egfr", delta = c(-20, -10, 0, 10),
                    formula = survival::Surv(time, event) ~ treated + egfr)
s
#> 
#> ── Delta-adjustment sensitivity analysis ───────────────────────────────────────
#> • Variable "egfr"; delta is added to the imputed values.
#> • 3 imputations; estimates pooled by Rubin's rules.
#> 
#>  delta    term estimate conf.low conf.high p.value
#>    -20 treated    0.837    0.708     0.990  0.0377
#>    -10 treated    0.841    0.712     0.993  0.0414
#>      0 treated    0.846    0.716     0.999  0.0485
#>     10 treated    0.842    0.713     0.995  0.0430
if (requireNamespace("ggplot2", quietly = TRUE)) plot(s)

# }
```
