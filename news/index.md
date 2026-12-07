# Changelog

## miclin 0.1.0

- Initial CRAN submission.

- Causal estimation (phase 3):
  [`mi_match()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md)
  and
  [`mi_weight()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md)
  match or weight within each imputation (via ‘MatchThem’) or on a data
  frame (via ‘MatchIt’ and ‘WeightIt’), for the ATE, ATT, ATC, ATO and
  ATM, with optional trimming and propensity score restriction
  (`restrict = "crump"` or a range;
  [`crump_alpha()`](https://dinesh-stat.github.io/miclin/reference/crump_alpha.md)).
  [`mi_ess()`](https://dinesh-stat.github.io/miclin/reference/mi_ess.md)
  gives effective sample sizes.

- Balance:
  [`mi_balance()`](https://dinesh-stat.github.io/miclin/reference/mi_balance.md),
  [`tbl_balance()`](https://dinesh-stat.github.io/miclin/reference/mi_balance.md)
  and
  [`mi_love_plot()`](https://dinesh-stat.github.io/miclin/reference/mi_love_plot.md)
  wrap ‘cobalt’ across imputations.
  [`mi_ps_plot()`](https://dinesh-stat.github.io/miclin/reference/mi_ps_plot.md)
  plots propensity score overlap before and after matching or weighting
  (density, mirror or histogram; pooled or per imputation; restriction
  bounds shaded).
  [`tbl_summary_mi()`](https://dinesh-stat.github.io/miclin/reference/tbl_summary_mi.md)
  accepts matched and weighted data (weighted statistics averaged over
  imputations, with a before/after layout), and
  [`add_smd_mi()`](https://dinesh-stat.github.io/miclin/reference/add_smd_mi.md)
  adds pooled standardized mean differences.

- Outcome models:
  [`mi_model()`](https://dinesh-stat.github.io/miclin/reference/mi_model.md)
  fits Cox, Fine-Gray, logistic, linear and Poisson models in each
  imputation with the matching or weighting weights and a robust (or
  matched-set clustered) variance, and pools them by Rubin’s rules;
  [`mi_cox()`](https://dinesh-stat.github.io/miclin/reference/mi_model.md)
  and
  [`mi_finegray()`](https://dinesh-stat.github.io/miclin/reference/mi_model.md)
  are shortcuts. `tbl_regression()` methods and
  [`tbl_cox_compare()`](https://dinesh-stat.github.io/miclin/reference/tbl_cox_compare.md)
  report them.

- Curves:
  [`mi_km()`](https://dinesh-stat.github.io/miclin/reference/mi_km.md)
  and
  [`mi_cif()`](https://dinesh-stat.github.io/miclin/reference/mi_km.md)
  estimate weighted Kaplan-Meier and cumulative incidence curves, pooled
  on the complementary log-log scale;
  [`tbl_km()`](https://dinesh-stat.github.io/miclin/reference/tbl_km.md),
  [`tbl_cif()`](https://dinesh-stat.github.io/miclin/reference/tbl_km.md)
  and
  [`mi_plot_curve()`](https://dinesh-stat.github.io/miclin/reference/tbl_km.md)
  report them.

- [`ps_recommend()`](https://dinesh-stat.github.io/miclin/reference/ps_recommend.md)
  and
  [`tbl_ps_recommend()`](https://dinesh-stat.github.io/miclin/reference/ps_recommend.md)
  compare weighting and matching methods by balance and effective sample
  size and recommend one.

- [`ipcw_weights()`](https://dinesh-stat.github.io/miclin/reference/ip_weights.md),
  [`ipsw_weights()`](https://dinesh-stat.github.io/miclin/reference/ip_weights.md),
  [`ipmw_weights()`](https://dinesh-stat.github.io/miclin/reference/ip_weights.md)
  and
  [`combine_weights()`](https://dinesh-stat.github.io/miclin/reference/combine_weights.md)
  build censoring, selection and missingness weights.

- [`mi_report()`](https://dinesh-stat.github.io/miclin/reference/mi_report.md)
  drafts a methods paragraph.

- [`tidy()`](https://generics.r-lib.org/reference/tidy.html) and
  [`glance()`](https://generics.r-lib.org/reference/glance.html) methods
  (re-exported from ‘generics’) for pooled and complete-data models,
  balance summaries and curves, so results flow into ggplot2, gt,
  flextable or modelsummary.

- [`mi_love_plot()`](https://dinesh-stat.github.io/miclin/reference/mi_love_plot.md)
  now draws its own ggplot: the SMD before and after adjustment, with
  the median and range over imputations and a threshold line;
  `autoplot()` works on
  [`mi_balance()`](https://dinesh-stat.github.io/miclin/reference/mi_balance.md)
  results.

- [`mi_ph_test()`](https://dinesh-stat.github.io/miclin/reference/mi_ph_test.md)
  tests proportional hazards with
  [`cox.zph()`](https://rdrr.io/pkg/survival/man/cox.zph.html) in each
  imputation and pools the per-term and global statistics with the D2
  rule, reporting the share of imputations with p \< 0.05.

- [`tbl_compare_cc_mi()`](https://dinesh-stat.github.io/miclin/reference/tbl_compare_cc_mi.md)
  puts complete-case and multiple-imputation estimates of the same model
  side by side, repeating any matching or weighting on the complete
  cases, with the n of each analysis.

- [`mi_km_plot()`](https://dinesh-stat.github.io/miclin/reference/mi_km_plot.md)
  (and `autoplot()` on
  [`mi_km()`](https://dinesh-stat.github.io/miclin/reference/mi_km.md)/[`mi_cif()`](https://dinesh-stat.github.io/miclin/reference/mi_km.md)
  results) draws pooled curves with confidence bands and a table of
  numbers at risk averaged over imputations (sums of weights when
  weighted); [`tidy()`](https://generics.r-lib.org/reference/tidy.html)
  with `times` returns them.

- [`mi_sensitivity()`](https://dinesh-stat.github.io/miclin/reference/mi_sensitivity.md)
  runs a delta-adjustment (pattern-mixture) sensitivity analysis for
  data missing not at random: additive shifts for continuous variables
  and log-odds shifts for binary ones, with
  [`print()`](https://rdrr.io/r/base/print.html),
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods.

- [`mi_evalue()`](https://dinesh-stat.github.io/miclin/reference/mi_evalue.md)
  computes E-values (VanderWeele and Ding) for hazard, odds and risk
  ratios from a model or from numbers, with the common-outcome
  conversions.

- [`mi_trim_weights()`](https://dinesh-stat.github.io/miclin/reference/mi_trim_weights.md)
  truncates weights per imputation at percentiles (default 1st and 99th)
  or fixed values, recording the effective sample size, the largest
  weight and the number changed before and after;
  [`mi_report()`](https://dinesh-stat.github.io/miclin/reference/mi_report.md)
  mentions the truncation.

- [`mi_rmst()`](https://dinesh-stat.github.io/miclin/reference/mi_rmst.md)
  estimates the restricted mean survival time by group and the
  differences between groups from (weighted) Kaplan-Meier curves, pooled
  by Rubin’s rules.

- Behaviour worth knowing:

  - [`mi_match()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md)
    uses no caliper by default, so every treated patient is kept for the
    ATT; with a caliper, the label, table notes and
    [`mi_report()`](https://dinesh-stat.github.io/miclin/reference/mi_report.md)
    say how many treated patients had no match.
  - With `restrict`, the estimand is labelled a partial ATE in the
    restricted population, with its bounds and the number excluded.
  - [`mi_ess()`](https://dinesh-stat.github.io/miclin/reference/mi_ess.md)
    gives Kish effective sample sizes from the matching or weighting
    weights (allowing for ratio and replacement) and the number kept;
    [`ps_recommend()`](https://dinesh-stat.github.io/miclin/reference/ps_recommend.md)
    measures the ATT/ATC share against the target group.
  - Propensity score formulas must name their covariates; `.` is refused
    so that time, event and identifiers cannot enter the model.
  - Fine-Gray models after matching or weighting use one id per patient,
    multiply the censoring and treatment weights, and cluster on the
    matched set or patient.
  - [`ipcw_weights()`](https://dinesh-stat.github.io/miclin/reference/ip_weights.md)
    uses 1 / G(T-) for events by the horizon and 1 / G(t) for patients
    still at risk; `method = "km"` warns that covariates are ignored,
    and `method = "cox"` no longer builds an n x n matrix.
  - Curve tables label intervals with the requested `conf.level`; pooled
    curves fall back to Rubin’s rules on the probability scale when an
    imputation has a survival of 0 or 1.
  - Single-dataset linear models use t intervals.

- Every verb also works on a complete data frame.

- Phase 2:
  [`tbl_summary_mi()`](https://dinesh-stat.github.io/miclin/reference/tbl_summary_mi.md)
  makes a baseline table from imputed data that is a real gtsummary
  `tbl_summary`, with statistics pooled over imputations, original
  missing counts and an optional observed-vs-imputed layout.
  [`add_p_mi()`](https://dinesh-stat.github.io/miclin/reference/add_p_mi.md)
  adds p-values pooled with Rubin’s rules (D1 or D2), and
  `add_overall()` and `add_n()` work on these tables.

- Phase 1:
  [`mi_diagnose()`](https://dinesh-stat.github.io/miclin/reference/mi_diagnose.md),
  [`mi_recommend()`](https://dinesh-stat.github.io/miclin/reference/mi_recommend.md)
  (White and von Hippel rules for `m`, a method and reason per variable,
  survival-aware predictor matrix),
  [`mi_impute()`](https://dinesh-stat.github.io/miclin/reference/mi_impute.md),
  [`mi_check()`](https://dinesh-stat.github.io/miclin/reference/mi_check.md),
  [`mi_complete()`](https://dinesh-stat.github.io/miclin/reference/mi_complete.md)
  and the `miclin_cohort` dataset.
