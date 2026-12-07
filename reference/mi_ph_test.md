# Test proportional hazards across imputations

`mi_ph_test()` checks the proportional hazards assumption of a Cox (or
Fine-Gray) model from
[`mi_cox()`](https://dinesh-stat.github.io/miclin/reference/mi_model.md),
[`mi_finegray()`](https://dinesh-stat.github.io/miclin/reference/mi_model.md)
or
[`mi_model()`](https://dinesh-stat.github.io/miclin/reference/mi_model.md).
In each imputation it runs
[`survival::cox.zph()`](https://rdrr.io/pkg/survival/man/cox.zph.html)
(scaled Schoenfeld residuals against a transform of time) and pools the
per-term and global chi-square statistics over the imputations with the
D2 rule of Li, Meng, Raghunathan and Rubin (1991). It also reports the
share of imputations in which each test had p \< 0.05. For complete data
it is the [`cox.zph()`](https://rdrr.io/pkg/survival/man/cox.zph.html)
test itself.

## Usage

``` r
mi_ph_test(fit, transform = "km", terms = TRUE)

# S3 method for class 'mi_ph_test'
print(x, ...)

# S3 method for class 'mi_ph_test'
tidy(x, ...)
```

## Arguments

- fit:

  An `mi_pooled` or `mi_single` object with family `"cox"` or
  `"finegray"`.

- transform:

  Time transform for
  [`survival::cox.zph()`](https://rdrr.io/pkg/survival/man/cox.zph.html):
  `"km"`, `"rank"`, `"identity"` or `"log"`.

- terms:

  Test each model term (`TRUE`) or each coefficient (`FALSE`)? Passed to
  [`survival::cox.zph()`](https://rdrr.io/pkg/survival/man/cox.zph.html).

- x:

  An `mi_ph_test` object.

- ...:

  Not used.

## Value

An object of class `"mi_ph_test"`: a data frame with one row per term
and a final `"GLOBAL"` row, with columns `term`, `statistic` (the pooled
D2 statistic, or the chi-square for complete data), `df1`, `df2`,
`p.value` and `share_p_below_05`. The per-imputation results are in the
attribute `"per_imputation"`.
[`tidy()`](https://generics.r-lib.org/reference/tidy.html) returns the
table.

## Details

The D2 statistic, for \\m\\ chi-square statistics \\d_l\\ on \\k\\
degrees of freedom, is \$\$D_2 = \frac{\bar d / k - \frac{m + 1}{m - 1}
r}{1 + r}, \qquad r = \left(1 + \frac{1}{m}\right)
\mathrm{var}(\sqrt{d_l}),\$\$ referred to an F distribution with \\k\\
and \\k^{-3/m} (m - 1) (1 + 1/r)^2\\ degrees of freedom (a chi-square on
\\k\\ degrees of freedom divided by \\k\\ when \\r = 0\\). D2 is known
to be somewhat conservative or anti-conservative depending on the
fraction of missing information; read it together with the
per-imputation share.

## References

Li KH, Meng XL, Raghunathan TE, Rubin DB (1991). Significance levels
from repeated p-values with multiply-imputed data. *Statistica Sinica*
1, 65-92.

## Examples

``` r
cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
mi_ph_test(mi_cox(cc, survival::Surv(time, event) ~ treated + age))
#> 
#> ── Proportional hazards test (scaled Schoenfeld residuals) ─────────────────────
#> • Complete data; statistic is chi-square on df1.
#> • Time transform: km.
#> 
#>     term statistic df1 p.value
#>  treated     0.321   1   0.571
#>      age     1.530   1   0.216
#>   GLOBAL     1.760   2   0.415
# \donttest{
imp <- mi_impute(miclin_cohort, treatment = "treated", time = "time",
                 event = "event", id = "id", m_rule = "fixed", m = 3,
                 seed = 1, check = FALSE)
#> ℹ Creating m = 3 imputations with maxit = 10 (fixed by the user).
fit <- mi_cox(imp, survival::Surv(time, event) ~ treated + age + bmi)
mi_ph_test(fit)
#> 
#> ── Proportional hazards test (scaled Schoenfeld residuals) ─────────────────────
#> • Pooled over 3 imputations with the D2 rule; statistic is F on (df1, df2).
#> • Time transform: km.
#> 
#>     term statistic df1      df2 p.value share_p_below_05
#>  treated     1.200   1 1.62e+08 0.27300                0
#>      age     7.010   1 3.42e+08 0.00809                1
#>      bmi     0.438   1 1.17e+05 0.50800                0
#>   GLOBAL     2.870   3 3.22e+05 0.03520                1
# }
```
