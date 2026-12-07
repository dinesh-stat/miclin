# Match or weight, with or without multiple imputation

`mi_match()` and `mi_weight()` estimate a propensity score and match or
weight patients, checking first that the treatment is binary and fully
observed.

## Usage

``` r
mi_match(data, formula, ...)

# S3 method for class 'mids'
mi_match(
  data,
  formula,
  approach = c("within", "across"),
  method = "nearest",
  distance = "glm",
  estimand = "ATT",
  ratio = 1,
  caliper = NULL,
  std.caliper = TRUE,
  replace = FALSE,
  treated_level = NULL,
  ...
)

# S3 method for class 'data.frame'
mi_match(
  data,
  formula,
  method = "nearest",
  distance = "glm",
  estimand = "ATT",
  ratio = 1,
  caliper = NULL,
  std.caliper = TRUE,
  replace = FALSE,
  treated_level = NULL,
  ...
)

mi_weight(data, formula, ...)

# S3 method for class 'mids'
mi_weight(
  data,
  formula,
  approach = c("within", "across"),
  method = "glm",
  estimand = "ATE",
  stabilize = NULL,
  trim = NULL,
  restrict = NULL,
  treated_level = NULL,
  ...
)

# S3 method for class 'data.frame'
mi_weight(
  data,
  formula,
  method = "glm",
  estimand = "ATE",
  stabilize = NULL,
  trim = NULL,
  restrict = NULL,
  treated_level = NULL,
  ...
)
```

## Arguments

- data:

  A data frame, or a `mids` or `mi_mids` object.

- formula:

  A formula `treatment ~ covariates` for the propensity score. Name the
  covariates: `treatment ~ .` is refused, because on imputed or survival
  data `.` would also pull in the outcome, the follow-up time,
  identifiers and helper columns such as `.nelson_aalen`, and
  conditioning the propensity score on the outcome biases the effect
  estimate.

- ...:

  Passed to the underlying matching or weighting function.

- approach:

  For imputed data: `"within"` or `"across"`.

- method:

  Matching method (see
  [`MatchIt::matchit()`](https://kosukeimai.github.io/MatchIt/reference/matchit.html))
  or weighting method (see
  [`WeightIt::weightit()`](https://ngreifer.github.io/WeightIt/reference/weightit.html)).

- distance:

  Distance measure for matching, see
  [`MatchIt::matchit()`](https://kosukeimai.github.io/MatchIt/reference/matchit.html).

- estimand:

  Target estimand: `"ATT"` by default for matching, `"ATE"` for
  weighting; see the section on estimands.

- ratio:

  Number of controls matched to each treated patient.

- caliper, std.caliper:

  Caliper width, in standard deviations of the distance measure when
  `std.caliper = TRUE`. The default `NULL` uses no caliper, so every
  treated patient is matched and the estimand stays the ATT. A caliper
  such as `0.2` usually improves balance but can leave treated patients
  unmatched; the estimand is then the ATT in the matched treated, and
  the number left unmatched is reported in model notes and
  [`mi_report()`](https://dinesh-stat.github.io/miclin/reference/mi_report.md).

- replace:

  Match with replacement?

- treated_level:

  The value of the treatment that marks the treated arm. Not needed when
  the treatment is 0/1 or logical (1 or `TRUE` is treated); required for
  factors, characters and other codings, so the treated arm is never
  guessed from the level order. The treatment is recoded to 0/1 (1 =
  treated) in the data used for matching, weighting and later analyses,
  a message names the treated arm, and the labels are stored in the
  `mi_causal_info` attribute (`treated`, `control`) and reported by
  [`mi_report()`](https://dinesh-stat.github.io/miclin/reference/mi_report.md).

- stabilize:

  Stabilize the weights? Defaults to `TRUE` for the ATE, the only
  estimand for which it is available.

- trim:

  Optional upper quantile, such as `0.99`. Weights above this quantile
  of the non-zero weights of their treatment arm are lowered to it, in
  each imputation; small weights are not changed. This is
  `mi_trim_weights(x, upper = trim)`; use
  [`mi_trim_weights()`](https://dinesh-stat.github.io/miclin/reference/mi_trim_weights.md)
  for a lower bound or fixed values.

- restrict:

  Optional propensity score range: `"crump"` or a numeric vector
  `c(lo, hi)`. See the section on estimands.

## Value

A `matchit`, `weightit`, `mimids` or `wimids` object with the extra
class `"mi_causal"`.

## Details

- On a **data frame** they call
  [`MatchIt::matchit()`](https://kosukeimai.github.io/MatchIt/reference/matchit.html)
  or
  [`WeightIt::weightit()`](https://ngreifer.github.io/WeightIt/reference/weightit.html)
  directly.

- On imputed data (a **`mids`** or `mi_mids`) they call
  [`MatchThem::matchthem()`](https://rdrr.io/pkg/MatchThem/man/matchthem.html)
  or
  [`MatchThem::weightthem()`](https://rdrr.io/pkg/MatchThem/man/weightthem.html).
  With `approach = "within"` (the default, recommended by Leyrat et
  al. 2019) the propensity score is estimated and the matching or
  weighting done in each imputed dataset; with `"across"` the propensity
  scores are averaged over imputations first.

The result is the usual `matchit`, `weightit`, `mimids` or `wimids`
object, so MatchIt, WeightIt, MatchThem and cobalt functions still work
on it, with the extra class `"mi_causal"` and an attribute
`"mi_causal_info"` recording the design.
[`mi_balance()`](https://dinesh-stat.github.io/miclin/reference/mi_balance.md),
[`mi_ess()`](https://dinesh-stat.github.io/miclin/reference/mi_ess.md),
[`tbl_summary_mi()`](https://dinesh-stat.github.io/miclin/reference/tbl_summary_mi.md)
and
[`mi_model()`](https://dinesh-stat.github.io/miclin/reference/mi_model.md)
read that attribute.

## Estimands and restriction

`mi_weight()` supports the average treatment effect (`"ATE"`), on the
treated (`"ATT"`), on the controls (`"ATC"`), in the overlap population
(`"ATO"`, overlap weights) and the matching-weights estimand (`"ATM"`).
With `restrict`, patients whose propensity score lies outside a range
get weight zero, which targets the effect in the population with
adequate overlap (a "partial" ATE). `restrict = "crump"` uses the
optimal range \\\[\alpha, 1 - \alpha\]\\ of Crump et al. (2009);
`c(lo, hi)` sets the bounds directly, for example `c(0.1, 0.9)`. The
propensity scores are those of the weighting model (or a logistic model
when the method has none), estimated in the full sample; the weights of
the patients kept are not re-estimated.

## References

Crump RK, Hotz VJ, Imbens GW, Mitnik OA (2009). Dealing with limited
overlap in estimation of average treatment effects. *Biometrika* 96,
187-199.

Leyrat C, Seaman SR, White IR, et al. (2019). Propensity score analysis
with partially observed covariates: how should multiple imputation be
used? *Statistical Methods in Medical Research* 28, 3-19.

## Examples

``` r
ps <- treated ~ age + sex + diabetes + stage
cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
w <- mi_weight(cc, ps, estimand = "ATO")
mi_ess(w)
#>   imputation arm   n n_kept      ess
#> 1          1   0 285    285 267.3992
#> 2          1   1 228    228 217.6611
# \donttest{
imp <- mi_impute(miclin_cohort, treatment = "treated", time = "time",
                 event = "event", id = "id", m_rule = "fixed", m = 3,
                 seed = 1, check = FALSE)
#> ℹ Creating m = 3 imputations with maxit = 10 (fixed by the user).
ps <- treated ~ age + sex + bmi + diabetes + stage + smoking + egfr + crp
matched <- mi_match(imp, ps)
weighted <- mi_weight(imp, ps, restrict = "crump")
mi_ess(weighted)
#>   imputation arm   n n_kept      ess
#> 1          1   0 544    544 508.1412
#> 2          1   1 456    456 413.0760
#> 3          2   0 544    544 508.8532
#> 4          2   1 456    456 413.2831
#> 5          3   0 544    544 506.7815
#> 6          3   1 456    456 412.2734
#> 7       mean   0 544    544 507.9253
#> 8       mean   1 456    456 412.8775
# }
```
