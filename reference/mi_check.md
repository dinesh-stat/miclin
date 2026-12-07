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
(`variable`, `rhat_mean`, `rhat_var`, `flag`) and `plausibility`
(`variable`, `n_imputed`, `out_of_range`, `difference`, `flag`), and the
thresholds used.

## Details

- **Convergence**: the Gelman-Rubin potential scale reduction factor
  (R-hat) of the chain means and chain variances over the second half of
  the iterations. Values above `rhat_threshold` suggest more iterations
  are needed. Needs at least 2 imputations and 4 iterations.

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
mi_check(imp)
#> 
#> ── Imputation checks ───────────────────────────────────────────────────────────
#> m = 5, maxit = 10.
#> 
#> ── Convergence (R-hat, second half of iterations) ──
#> 
#>  variable rhat_mean rhat_var  flag
#>       bmi     1.067    1.058 FALSE
#>   smoking     0.918    1.012 FALSE
#>      egfr     1.081    1.031 FALSE
#>       crp     1.031    1.031 FALSE
#> ── Plausibility (imputed vs observed) ──
#> 
#>  variable n_imputed out_of_range difference  flag
#>       bmi       112            0     -0.053 FALSE
#>   smoking       158           NA      0.036 FALSE
#>      egfr       148            0      0.085 FALSE
#>       crp       187            0     -0.081 FALSE
# }
```
