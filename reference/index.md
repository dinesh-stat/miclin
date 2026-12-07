# Package index

## Plan the imputation

- [`mi_diagnose()`](https://dinesh-stat.github.io/miclin/reference/mi_diagnose.md)
  : Summarise missingness and variable types
- [`mi_recommend()`](https://dinesh-stat.github.io/miclin/reference/mi_recommend.md)
  : Recommend an imputation plan
- [`m_rule_white()`](https://dinesh-stat.github.io/miclin/reference/m_rule_white.md)
  [`m_rule_von_hippel()`](https://dinesh-stat.github.io/miclin/reference/m_rule_white.md)
  : Rules for the number of imputations

## Impute and check

- [`mi_impute()`](https://dinesh-stat.github.io/miclin/reference/mi_impute.md)
  : Impute missing data from a plan
- [`mi_check()`](https://dinesh-stat.github.io/miclin/reference/mi_check.md)
  : Check convergence and plausibility of imputations
- [`mi_complete()`](https://dinesh-stat.github.io/miclin/reference/mi_complete.md)
  : Extract completed data

## Baseline tables

- [`tbl_summary_mi()`](https://dinesh-stat.github.io/miclin/reference/tbl_summary_mi.md)
  : Summary table for multiply imputed data

- [`add_p_mi()`](https://dinesh-stat.github.io/miclin/reference/add_p_mi.md)
  : Add p-values pooled over imputations

- [`add_smd_mi()`](https://dinesh-stat.github.io/miclin/reference/add_smd_mi.md)
  : Add standardized mean differences to a summary table

- [`add_overall(`*`<tbl_summary_mi>`*`)`](https://dinesh-stat.github.io/miclin/reference/tbl_summary_mi_methods.md)
  [`add_n(`*`<tbl_summary_mi>`*`)`](https://dinesh-stat.github.io/miclin/reference/tbl_summary_mi_methods.md)
  [`add_p(`*`<tbl_summary_mi>`*`)`](https://dinesh-stat.github.io/miclin/reference/tbl_summary_mi_methods.md)
  :

  gtsummary methods for `tbl_summary_mi` tables

## Matching and weighting

- [`ps_recommend()`](https://dinesh-stat.github.io/miclin/reference/ps_recommend.md)
  [`tbl_ps_recommend()`](https://dinesh-stat.github.io/miclin/reference/ps_recommend.md)
  : Recommend a weighting or matching method
- [`mi_match()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md)
  [`mi_weight()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md)
  : Match or weight, with or without multiple imputation
- [`mi_ess()`](https://dinesh-stat.github.io/miclin/reference/mi_ess.md)
  : Effective sample size per arm
- [`crump_alpha()`](https://dinesh-stat.github.io/miclin/reference/crump_alpha.md)
  : Optimal propensity score bounds of Crump et al. (2009)

## Balance

- [`mi_balance()`](https://dinesh-stat.github.io/miclin/reference/mi_balance.md)
  [`tbl_balance()`](https://dinesh-stat.github.io/miclin/reference/mi_balance.md)
  [`mi_love_plot()`](https://dinesh-stat.github.io/miclin/reference/mi_balance.md)
  : Covariate balance across imputations
- [`mi_ps_plot()`](https://dinesh-stat.github.io/miclin/reference/mi_ps_plot.md)
  : Plot propensity score overlap

## Outcome models

- [`mi_model()`](https://dinesh-stat.github.io/miclin/reference/mi_model.md)
  [`mi_cox()`](https://dinesh-stat.github.io/miclin/reference/mi_model.md)
  [`mi_finegray()`](https://dinesh-stat.github.io/miclin/reference/mi_model.md)
  : Outcome models after matching or weighting, pooled over imputations
- [`tbl_regression(`*`<mi_pooled>`*`)`](https://dinesh-stat.github.io/miclin/reference/tbl_regression.mi_pooled.md)
  [`tbl_regression(`*`<mi_single>`*`)`](https://dinesh-stat.github.io/miclin/reference/tbl_regression.mi_pooled.md)
  : Regression tables for models from mi_model()
- [`tbl_cox_compare()`](https://dinesh-stat.github.io/miclin/reference/tbl_cox_compare.md)
  : Compare treatment effects across pooled Cox models

## Survival and incidence curves

- [`mi_km()`](https://dinesh-stat.github.io/miclin/reference/mi_km.md)
  [`mi_cif()`](https://dinesh-stat.github.io/miclin/reference/mi_km.md)
  : Kaplan-Meier and cumulative incidence curves, weighted and pooled
- [`tbl_km()`](https://dinesh-stat.github.io/miclin/reference/tbl_km.md)
  [`tbl_cif()`](https://dinesh-stat.github.io/miclin/reference/tbl_km.md)
  [`plot_km()`](https://dinesh-stat.github.io/miclin/reference/tbl_km.md)
  : Tables and plots of survival and cumulative incidence curves

## Other weights

- [`ipmw_weights()`](https://dinesh-stat.github.io/miclin/reference/ip_weights.md)
  [`ipsw_weights()`](https://dinesh-stat.github.io/miclin/reference/ip_weights.md)
  [`ipcw_weights()`](https://dinesh-stat.github.io/miclin/reference/ip_weights.md)
  : Inverse probability weights for missingness, selection and censoring
- [`combine_weights()`](https://dinesh-stat.github.io/miclin/reference/combine_weights.md)
  : Combine weights

## Reporting

- [`mi_report()`](https://dinesh-stat.github.io/miclin/reference/mi_report.md)
  : Write a methods paragraph

## Data

- [`miclin_cohort`](https://dinesh-stat.github.io/miclin/reference/miclin_cohort.md)
  : Synthetic clinical cohort with missing covariates
