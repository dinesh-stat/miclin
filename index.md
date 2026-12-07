# miclin

miclin makes multiple imputation with ‘mice’ easy to get right in
clinical studies, and carries the imputed data through a causal survival
analysis. It recommends how many imputations to run and which method to
use for each variable, says why, runs the imputation and checks it;
matches or weights patients within each imputation, checks balance, fits
Cox, Fine-Gray and generalized linear models and Kaplan-Meier and
cumulative incidence curves, and pools everything with Rubin’s rules
into ‘gtsummary’ tables. Every verb also works on a complete data frame.

## What miclin is

miclin is a wrapper: the statistical work is done by established
packages, and miclin adds a workflow with recommended defaults, pooling
across imputations and reporting. If you use miclin, please also cite
the packages that do the work:

- [mice](https://CRAN.R-project.org/package=mice): multiple imputation
  and Rubin’s rules.
- [MatchIt](https://CRAN.R-project.org/package=MatchIt),
  [WeightIt](https://CRAN.R-project.org/package=WeightIt) and
  [MatchThem](https://CRAN.R-project.org/package=MatchThem): matching
  and weighting, within imputed datasets for MatchThem.
- [cobalt](https://CRAN.R-project.org/package=cobalt): balance
  statistics and plots.
- [survival](https://CRAN.R-project.org/package=survival): Cox models,
  Kaplan-Meier and cumulative incidence curves, Fine-Gray setup.
- [gtsummary](https://CRAN.R-project.org/package=gtsummary) and
  [cards](https://CRAN.R-project.org/package=cards): tables.
- [survey](https://CRAN.R-project.org/package=survey): weighted
  summaries and weighted generalized linear models.

| Step | Functions |
|----|----|
| Plan and impute | [`mi_diagnose()`](https://dinesh-stat.github.io/miclin/reference/mi_diagnose.md), [`mi_recommend()`](https://dinesh-stat.github.io/miclin/reference/mi_recommend.md), [`mi_impute()`](https://dinesh-stat.github.io/miclin/reference/mi_impute.md), [`mi_check()`](https://dinesh-stat.github.io/miclin/reference/mi_check.md), [`mi_complete()`](https://dinesh-stat.github.io/miclin/reference/mi_complete.md) |
| Baseline tables | [`tbl_summary_mi()`](https://dinesh-stat.github.io/miclin/reference/tbl_summary_mi.md), [`add_p_mi()`](https://dinesh-stat.github.io/miclin/reference/add_p_mi.md), [`add_smd_mi()`](https://dinesh-stat.github.io/miclin/reference/add_smd_mi.md) |
| Match and weight | [`ps_recommend()`](https://dinesh-stat.github.io/miclin/reference/ps_recommend.md), [`mi_weight()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md), [`mi_match()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md), [`mi_ess()`](https://dinesh-stat.github.io/miclin/reference/mi_ess.md), [`mi_trim_weights()`](https://dinesh-stat.github.io/miclin/reference/mi_trim_weights.md), [`crump_alpha()`](https://dinesh-stat.github.io/miclin/reference/crump_alpha.md) |
| Balance and overlap | [`mi_balance()`](https://dinesh-stat.github.io/miclin/reference/mi_balance.md), [`tbl_balance()`](https://dinesh-stat.github.io/miclin/reference/mi_balance.md), [`mi_love_plot()`](https://dinesh-stat.github.io/miclin/reference/mi_love_plot.md), [`mi_ps_plot()`](https://dinesh-stat.github.io/miclin/reference/mi_ps_plot.md), [`mi_overlap()`](https://dinesh-stat.github.io/miclin/reference/mi_overlap.md) |
| Outcome models | [`mi_cox()`](https://dinesh-stat.github.io/miclin/reference/mi_model.md), [`mi_finegray()`](https://dinesh-stat.github.io/miclin/reference/mi_model.md), [`mi_model()`](https://dinesh-stat.github.io/miclin/reference/mi_model.md), [`mi_bootstrap()`](https://dinesh-stat.github.io/miclin/reference/mi_bootstrap.md), `tbl_regression()`, [`tbl_cox_compare()`](https://dinesh-stat.github.io/miclin/reference/tbl_cox_compare.md), [`mi_ph_test()`](https://dinesh-stat.github.io/miclin/reference/mi_ph_test.md) |
| Curves | [`mi_km()`](https://dinesh-stat.github.io/miclin/reference/mi_km.md), [`mi_cif()`](https://dinesh-stat.github.io/miclin/reference/mi_km.md), [`tbl_km()`](https://dinesh-stat.github.io/miclin/reference/tbl_km.md), [`tbl_cif()`](https://dinesh-stat.github.io/miclin/reference/tbl_km.md), [`mi_km_plot()`](https://dinesh-stat.github.io/miclin/reference/mi_km_plot.md), [`mi_plot_curve()`](https://dinesh-stat.github.io/miclin/reference/tbl_km.md), [`mi_rmst()`](https://dinesh-stat.github.io/miclin/reference/mi_rmst.md), [`mi_surv_contrast()`](https://dinesh-stat.github.io/miclin/reference/mi_surv_contrast.md) |
| Sensitivity analyses | [`tbl_compare_cc_mi()`](https://dinesh-stat.github.io/miclin/reference/tbl_compare_cc_mi.md), [`mi_sensitivity()`](https://dinesh-stat.github.io/miclin/reference/mi_sensitivity.md), [`mi_evalue()`](https://dinesh-stat.github.io/miclin/reference/mi_evalue.md) |
| Other weights | [`ipcw_weights()`](https://dinesh-stat.github.io/miclin/reference/ip_weights.md), [`ipsw_weights()`](https://dinesh-stat.github.io/miclin/reference/ip_weights.md), [`ipmw_weights()`](https://dinesh-stat.github.io/miclin/reference/ip_weights.md), [`combine_weights()`](https://dinesh-stat.github.io/miclin/reference/combine_weights.md) |
| Reporting | [`mi_report()`](https://dinesh-stat.github.io/miclin/reference/mi_report.md), [`tidy()`](https://generics.r-lib.org/reference/tidy.html), [`glance()`](https://generics.r-lib.org/reference/glance.html) |

## Installation

``` r

# install.packages("remotes")
remotes::install_github("dinesh-stat/miclin")
```

## A short tour

``` r

library(miclin)
library(survival)

imp <- mi_impute(miclin_cohort, treatment = "treated", time = "time",
                 event = "event", id = "id", m_rule = "fixed", m = 5,
                 seed = 2026, check = FALSE)
#> i Creating m = 5 imputations with maxit = 10 (fixed by the user).

ps <- treated ~ age + sex + bmi + diabetes + stage + smoking + egfr + crp
w <- mi_weight(imp, ps, estimand = "ATE")
```

Balance after weighting, pooled over the imputations:

``` r

tbl_balance(mi_balance(w)) |> gtsummary::as_kable()
```

| **Covariate** | **SMD before** | **SMD after** | **Max \|SMD\| after** | **Variance ratio after** | **Balanced** |
|:---|:--:|:--:|:--:|:--:|:--:|
| age | -0.311 | -0.015 | 0.018 | 1.04 | Yes |
| sex_Male | 0.084 | 0.000 | 0.002 |  | Yes |
| bmi | 0.101 | 0.014 | 0.014 | 1.05 | Yes |
| diabetes_Yes | -0.134 | -0.011 | 0.013 |  | Yes |
| stage_I | -0.302 | -0.005 | 0.009 |  | Yes |
| stage_II | -0.125 | 0.001 | 0.002 |  | Yes |
| stage_III | 0.251 | 0.000 | 0.002 |  | Yes |
| stage_IV | 0.242 | 0.006 | 0.007 |  | Yes |
| smoking_Never | -0.018 | 0.002 | 0.004 |  | Yes |
| smoking_Former | 0.125 | 0.004 | 0.006 |  | Yes |
| smoking_Current | -0.127 | -0.007 | 0.011 |  | Yes |
| egfr | 0.072 | -0.007 | 0.013 | 1.00 | Yes |
| crp | 0.116 | 0.001 | 0.004 | 1.07 | Yes |

Crude and weighted hazard ratios, pooled with Rubin’s rules:

``` r

tbl_cox_compare(
  Crude = mi_cox(imp, Surv(time, event) ~ treated),
  `IPTW (ATE)` = mi_cox(w, Surv(time, event) ~ treated)
) |>
  gtsummary::as_kable()
```

| **Group**  | **Characteristic** | **HR** | **95% CI** | **p-value** |
|:-----------|:-------------------|:------:|:----------:|:-----------:|
| Crude      | treated            |  0.83  | 0.70, 0.97 |    0.023    |
| IPTW (ATE) | treated            |  0.78  | 0.66, 0.93 |    0.005    |

Weighted survival at 1, 3 and 5 years:

``` r

tbl_km(mi_km(w, Surv(time, event) ~ treated), times = c(1, 3, 5)) |>
  gtsummary::as_kable()
```

| **Characteristic** | **Time 1** | **Time 3** | **Time 5** | **Median (95% CI)** | **p-value** |
|:---|:--:|:--:|:--:|:--:|:--:|
| treated |  |  |  |  | 0.005 |
| 0 | 85% (81%, 88%) | 61% (56%, 65%) | 44% (40%, 49%) | 4.3 (3.7, 4.8) |  |
| 1 | 91% (88%, 94%) | 69% (65%, 74%) | 52% (47%, 57%) | 5.3 (4.6, 6.1) |  |

See
[`vignette("get-started")`](https://dinesh-stat.github.io/miclin/articles/get-started.md),
[`vignette("causal-survival")`](https://dinesh-stat.github.io/miclin/articles/causal-survival.md)
and
[`vignette("complete-data")`](https://dinesh-stat.github.io/miclin/articles/complete-data.md).

## Citation

Run `citation("miclin")` for the reference to use in manuscripts, and
please also cite the packages listed above.

## Code of Conduct

Please note that the miclin project is released with a [Contributor Code
of
Conduct](https://github.com/dinesh-stat/miclin/blob/main/.github/CODE_OF_CONDUCT.md).
By contributing to this project, you agree to abide by its terms.
