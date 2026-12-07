# Recommend a weighting or matching method

`ps_recommend()` tries several propensity score weighting and/or
matching methods, measures the covariate balance each achieves (with
cobalt) and the effective sample size it keeps, and ranks them. The
recommended method has the best balance among the methods that keep at
least `min_ess` of the reference sample size. The effective sample size
(ESS) is Kish's \\(\sum w)^2 / \sum w^2\\ of the weighting or matching
weights, summed over the two arms, so weighting and matching are
compared on the same scale. The reference is the whole sample for the
ATE, ATO and ATM, and twice the target group (treated for the ATT,
controls for the ATC) for the ATT and ATC, so that a 1:1 match of every
target patient counts as 100%.

## Usage

``` r
ps_recommend(
  data,
  formula,
  estimand = NULL,
  type = c("weighting", "matching", "both"),
  methods = NULL,
  criterion = c("max_smd", "mean_smd", "max_ks"),
  min_ess = 0.5,
  threshold = 0.1,
  treated_level = NULL,
  ...
)

tbl_ps_recommend(x)
```

## Arguments

- data:

  A data frame, or a `mids`/`mi_mids` object.

- formula:

  `treatment ~ covariates`.

- estimand:

  Target estimand, such as `"ATE"` or `"ATT"`. Defaults to `"ATE"` for
  weighting only and `"ATT"` when matching is included.

- type:

  `"weighting"`, `"matching"` or `"both"`.

- methods:

  Methods to try. Defaults to `c("glm", "cbps", "ebal", "energy")` for
  weighting and `c("nearest", "optimal", "full")` for matching.

- criterion:

  How to rank balance: the largest absolute SMD (`"max_smd"`, the
  default), the mean absolute SMD (`"mean_smd"`) or the largest
  Kolmogorov-Smirnov statistic (`"max_ks"`).

- min_ess:

  Smallest acceptable share of the sample kept, as a proportion of the
  number of patients.

- threshold:

  Absolute SMD below which a covariate counts as balanced.

- treated_level:

  The value of the treatment that marks the treated arm; see
  [`mi_match()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md).

- ...:

  Passed to the weighting or matching functions.

- x:

  A result of `ps_recommend()`.

## Value

An object of class `"ps_recommendation"`: a data frame with one row per
method (`type`, `method`, `max_smd`, `mean_smd`, `max_ks`,
`n_unbalanced`, `ess`, `ess_share`, `ok`, `rank`, `error`), and
attributes `recommended` and `reason`. `tbl_ps_recommend()` turns it
into a gtsummary table.

## Details

On imputed data each method is run in every imputation (via
[`mi_weight()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md)
or
[`mi_match()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md),
`approach = "within"`) and the balance and sample size statistics are
averaged.

Methods whose packages are not installed are skipped: `"cbps"` needs
'CBPS', `"energy"` needs 'osqp', `"gbm"` needs 'gbm', and the
`"optimal"` and `"full"` matching methods need 'optmatch'.

## Examples

``` r
cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
rec <- ps_recommend(cc, treated ~ age + sex + diabetes + stage,
                    methods = c("glm", "ebal"))
rec
#> 
#> ── Propensity score method comparison ──────────────────────────────────────────
#> • Estimand ATE; ranked by max |SMD|.
#> ✔ Recommended: weighting: ebal.
#> ℹ Best balance (max |SMD| = 0.000) among methods keeping at least 50% of the
#>   sample (95% kept); all covariates have |SMD| < 0.1.
#> 
#>  rank      type method max_smd mean_smd max_ks     ess ess_share   ok error
#>     1 weighting   ebal   0.000    0.000  0.046 485.415     0.946 TRUE  <NA>
#>     2 weighting    glm   0.009    0.003  0.044 485.261     0.946 TRUE  <NA>
tbl_ps_recommend(rec)


  

Method
```
