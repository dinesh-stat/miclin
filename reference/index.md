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
- [`mi_trim_weights()`](https://dinesh-stat.github.io/miclin/reference/mi_trim_weights.md)
  : Truncate extreme weights
- [`crump_alpha()`](https://dinesh-stat.github.io/miclin/reference/crump_alpha.md)
  : Optimal propensity score bounds of Crump et al. (2009)

## Balance

- [`mi_balance()`](https://dinesh-stat.github.io/miclin/reference/mi_balance.md)
  [`tbl_balance()`](https://dinesh-stat.github.io/miclin/reference/mi_balance.md)
  : Covariate balance across imputations
- [`mi_love_plot()`](https://dinesh-stat.github.io/miclin/reference/mi_love_plot.md)
  [`autoplot(`*`<mi_balance>`*`)`](https://dinesh-stat.github.io/miclin/reference/mi_love_plot.md)
  : Love plot of covariate balance across imputations
- [`mi_ps_plot()`](https://dinesh-stat.github.io/miclin/reference/mi_ps_plot.md)
  : Plot propensity score overlap
- [`mi_overlap()`](https://dinesh-stat.github.io/miclin/reference/mi_overlap.md)
  [`tidy(`*`<mi_overlap>`*`)`](https://dinesh-stat.github.io/miclin/reference/mi_overlap.md)
  : Overlap and weight diagnostics

## Outcome models

- [`mi_model()`](https://dinesh-stat.github.io/miclin/reference/mi_model.md)
  [`mi_cox()`](https://dinesh-stat.github.io/miclin/reference/mi_model.md)
  [`mi_finegray()`](https://dinesh-stat.github.io/miclin/reference/mi_model.md)
  : Outcome models after matching or weighting, pooled over imputations
- [`mi_bootstrap()`](https://dinesh-stat.github.io/miclin/reference/mi_bootstrap.md)
  : Outcome models with a variance that accounts for the propensity
  score
- [`tbl_regression(`*`<mi_pooled>`*`)`](https://dinesh-stat.github.io/miclin/reference/tbl_regression.mi_pooled.md)
  [`tbl_regression(`*`<mi_single>`*`)`](https://dinesh-stat.github.io/miclin/reference/tbl_regression.mi_pooled.md)
  : Regression tables for models from mi_model()
- [`tbl_cox_compare()`](https://dinesh-stat.github.io/miclin/reference/tbl_cox_compare.md)
  : Compare treatment effects across pooled Cox models
- [`tbl_compare_cc_mi()`](https://dinesh-stat.github.io/miclin/reference/tbl_compare_cc_mi.md)
  : Compare complete-case and multiple-imputation estimates
- [`mi_ph_test()`](https://dinesh-stat.github.io/miclin/reference/mi_ph_test.md)
  [`print(`*`<mi_ph_test>`*`)`](https://dinesh-stat.github.io/miclin/reference/mi_ph_test.md)
  [`tidy(`*`<mi_ph_test>`*`)`](https://dinesh-stat.github.io/miclin/reference/mi_ph_test.md)
  : Test proportional hazards across imputations

## Survival and incidence curves

- [`mi_km()`](https://dinesh-stat.github.io/miclin/reference/mi_km.md)
  [`mi_cif()`](https://dinesh-stat.github.io/miclin/reference/mi_km.md)
  : Kaplan-Meier and cumulative incidence curves, weighted and pooled
- [`tbl_km()`](https://dinesh-stat.github.io/miclin/reference/tbl_km.md)
  [`tbl_cif()`](https://dinesh-stat.github.io/miclin/reference/tbl_km.md)
  [`mi_plot_curve()`](https://dinesh-stat.github.io/miclin/reference/tbl_km.md)
  : Tables and plots of survival and cumulative incidence curves
- [`mi_km_plot()`](https://dinesh-stat.github.io/miclin/reference/mi_km_plot.md)
  [`autoplot(`*`<mi_curve>`*`)`](https://dinesh-stat.github.io/miclin/reference/mi_km_plot.md)
  : Plot pooled survival curves with a risk table
- [`mi_rmst()`](https://dinesh-stat.github.io/miclin/reference/mi_rmst.md)
  [`tidy(`*`<mi_rmst>`*`)`](https://dinesh-stat.github.io/miclin/reference/mi_rmst.md)
  : Restricted mean survival time
- [`mi_surv_contrast()`](https://dinesh-stat.github.io/miclin/reference/mi_surv_contrast.md)
  [`tidy(`*`<mi_surv_contrast>`*`)`](https://dinesh-stat.github.io/miclin/reference/mi_surv_contrast.md)
  : Differences and ratios of survival or cumulative incidence at fixed
  times

## Sensitivity analysis

- [`mi_sensitivity()`](https://dinesh-stat.github.io/miclin/reference/mi_sensitivity.md)
  [`tidy(`*`<mi_sensitivity>`*`)`](https://dinesh-stat.github.io/miclin/reference/mi_sensitivity.md)
  [`plot(`*`<mi_sensitivity>`*`)`](https://dinesh-stat.github.io/miclin/reference/mi_sensitivity.md)
  [`autoplot(`*`<mi_sensitivity>`*`)`](https://dinesh-stat.github.io/miclin/reference/mi_sensitivity.md)
  : Delta-adjustment sensitivity analysis for data missing not at random
- [`mi_evalue()`](https://dinesh-stat.github.io/miclin/reference/mi_evalue.md)
  : E-values for unmeasured confounding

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
- [`tidy(`*`<mi_pooled>`*`)`](https://dinesh-stat.github.io/miclin/reference/miclin_tidiers.md)
  [`tidy(`*`<mi_single>`*`)`](https://dinesh-stat.github.io/miclin/reference/miclin_tidiers.md)
  [`glance(`*`<mi_pooled>`*`)`](https://dinesh-stat.github.io/miclin/reference/miclin_tidiers.md)
  [`glance(`*`<mi_single>`*`)`](https://dinesh-stat.github.io/miclin/reference/miclin_tidiers.md)
  [`tidy(`*`<mi_balance>`*`)`](https://dinesh-stat.github.io/miclin/reference/miclin_tidiers.md)
  [`glance(`*`<mi_balance>`*`)`](https://dinesh-stat.github.io/miclin/reference/miclin_tidiers.md)
  [`tidy(`*`<mi_curve>`*`)`](https://dinesh-stat.github.io/miclin/reference/miclin_tidiers.md)
  [`glance(`*`<mi_curve>`*`)`](https://dinesh-stat.github.io/miclin/reference/miclin_tidiers.md)
  : Tidy and glance methods for miclin objects
- [`reexports`](https://dinesh-stat.github.io/miclin/reference/reexports.md)
  [`tidy`](https://dinesh-stat.github.io/miclin/reference/reexports.md)
  [`glance`](https://dinesh-stat.github.io/miclin/reference/reexports.md)
  : Objects exported from other packages

## Data

- [`miclin_cohort`](https://dinesh-stat.github.io/miclin/reference/miclin_cohort.md)
  : Synthetic clinical cohort with missing covariates
