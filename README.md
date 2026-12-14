
# miclin

<!-- badges: start -->

[![CRAN
status](https://www.r-pkg.org/badges/version/miclin)](https://CRAN.R-project.org/package=miclin)
[![Downloads](https://cranlogs.r-pkg.org/badges/grand-total/miclin)](https://CRAN.R-project.org/package=miclin)
[![R-CMD-check](https://github.com/dinesh-stat/miclin/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/dinesh-stat/miclin/actions/workflows/R-CMD-check.yaml)
[![Codecov test
coverage](https://codecov.io/gh/dinesh-stat/miclin/graph/badge.svg)](https://app.codecov.io/gh/dinesh-stat/miclin)
<!-- After CRAN acceptance, add a DOI badge for 10.32614/CRAN.package.miclin:
[![DOI](https://img.shields.io/badge/DOI-10.32614/CRAN.package.miclin-1f57b6?style=flat&link=https://doi.org/10.32614/CRAN.package.miclin)](https://doi.org/10.32614/CRAN.package.miclin) -->
<!-- badges: end -->

miclin makes multiple imputation with 'mice' easy to get right in
clinical studies, and carries the imputed data through a causal survival
analysis. It recommends how many imputations to run and which method to
use for each variable, says why, runs the imputation and checks it;
matches or weights patients within each imputation, checks balance, fits
Cox, Fine-Gray and generalized linear models and Kaplan-Meier and
cumulative incidence curves, and pools everything with Rubin's rules
into 'gtsummary' tables. Every verb also works on a complete data frame.

## What miclin is

miclin is a wrapper: the statistical work is done by established
packages, and miclin adds a workflow with recommended defaults, pooling
across imputations and reporting. If you use miclin, please also cite
the packages that do the work:

- [mice](https://CRAN.R-project.org/package=mice): multiple imputation
  and Rubin's rules.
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
| Plan and impute | `mi_diagnose()`, `mi_recommend()`, `mi_impute()`, `mi_check()`, `mi_complete()` |
| Baseline tables | `tbl_summary_mi()`, `add_p_mi()`, `add_smd_mi()` |
| Match and weight | `ps_recommend()`, `mi_weight()`, `mi_match()`, `mi_ess()`, `mi_trim_weights()`, `crump_alpha()` |
| Balance and overlap | `mi_balance()`, `tbl_balance()`, `mi_love_plot()`, `mi_ps_plot()`, `mi_overlap()` |
| Outcome models | `mi_cox()`, `mi_finegray()`, `mi_model()`, `mi_bootstrap()`, `tbl_regression()`, `tbl_cox_compare()`, `mi_ph_test()` |
| Curves | `mi_km()`, `mi_cif()`, `tbl_km()`, `tbl_cif()`, `mi_km_plot()`, `mi_plot_curve()`, `mi_rmst()`, `mi_surv_contrast()` |
| Sensitivity analyses | `tbl_compare_cc_mi()`, `mi_sensitivity()`, `mi_evalue()` |
| Other weights | `ipcw_weights()`, `ipsw_weights()`, `ipmw_weights()`, `combine_weights()` |
| Reporting | `mi_report()`, `tidy()`, `glance()` |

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
#> ℹ Creating m = 5 imputations with maxit = 10 (fixed by the user).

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

Crude and weighted hazard ratios, pooled with Rubin's rules:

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

See `vignette("get-started")`, `vignette("causal-survival")` and
`vignette("complete-data")`.

## Citation

Run `citation("miclin")` for the reference to use in manuscripts, and
please also cite the packages listed above.

## Code of Conduct

Please note that the miclin project is released with a [Contributor Code
of
Conduct](https://github.com/dinesh-stat/miclin/blob/main/.github/CODE_OF_CONDUCT.md).
By contributing to this project, you agree to abide by its terms.
