# Check convergence and plausibility of imputations

`mi_check()` reports two things for each imputed variable:

## Usage

``` r
mi_check(imp, rhat_threshold = 1.1, smd_threshold = 0.5)
```

## Arguments

- imp:

  A `mids` or `mi_mids` object.

- rhat_threshold:

  R-hat above which a variable is flagged.

- smd_threshold:

  Absolute standardized mean difference (or difference in proportions)
  above which a variable is flagged.

## Value

An object of class `mi_check`: a list with data frames `convergence`
(`variable`, `rhat_mean`, `rhat_var`, `flag`), `assessable` (`TRUE` when
R-hat could be computed for every imputed variable) and `plausibility`
(`variable`, `n_imputed`, `out_of_range`, `difference`, `flag`), and the
thresholds used.

## Details

- **Convergence**: the Gelman-Rubin potential scale reduction factor
  (R-hat) of the chain means and chain variances over the second half of
  the iterations. Values above `rhat_threshold` suggest more iterations
  are needed. Needs at least 2 imputations and 4 iterations; otherwise
  convergence is reported as *not assessable*, never as a pass.

- **Plausibility**: for numeric variables, the share of imputed values
  outside the observed range and the standardized difference between
  imputed and observed means; for categorical variables, the largest
  difference in level proportions. Differences are expected when data
  are missing at random, so a flag means "look at the plot", not
  "wrong".

## Examples

``` r
# \donttest{
imp <- mi_impute(miclin_cohort, treatment = "treated", time = "time",
                 event = "event", id = "id", m_rule = "fixed", m = 5,
                 seed = 1, check = FALSE)
#> ℹ Creating m = 5 imputations with maxit = 10 (fixed by the user).
mi_check(imp)
#> 
#> ── Imputation checks ───────────────────────────────────────────────────────────
#> m = 5, maxit = 10.
#> 
#> ── Convergence (R-hat, second half of iterations) ──
#> 
#>  variable rhat_mean rhat_var  flag
#>       bmi     0.925    1.111  TRUE
#>   smoking     0.947    0.946 FALSE
#>      egfr     1.128    0.930  TRUE
#>       crp     1.052    1.205  TRUE
#> ── Plausibility (imputed vs observed) ──
#> 
#>  variable n_imputed out_of_range difference  flag
#>       bmi       112            0     -0.095 FALSE
#>   smoking       158           NA      0.029 FALSE
#>      egfr       148            0     -0.066 FALSE
#>       crp       187            0     -0.024 FALSE
# }
```
