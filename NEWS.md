# miclin 0.1.0

* Initial CRAN submission.

* Causal estimation (phase 3): `mi_match()` and `mi_weight()` match or
  weight within each imputation (via 'MatchThem') or on a data frame (via
  'MatchIt' and 'WeightIt'), for the ATE, ATT, ATC, ATO and ATM, with
  optional trimming and propensity score restriction (`restrict = "crump"`
  or a range; `crump_alpha()`). `mi_ess()` gives effective sample sizes.

* Balance: `mi_balance()`, `tbl_balance()` and `mi_love_plot()` wrap
  'cobalt' across imputations. `mi_ps_plot()` plots propensity score
  overlap before and after matching or weighting (density, mirror or
  histogram; pooled or per imputation; restriction bounds shaded). `tbl_summary_mi()` accepts matched and
  weighted data (weighted statistics averaged over imputations, with a
  before/after layout), and `add_smd_mi()` adds pooled standardized mean
  differences.

* Outcome models: `mi_model()` fits Cox, Fine-Gray, logistic, linear and
  Poisson models in each imputation with the matching or weighting weights
  and a robust (or matched-set clustered) variance, and pools them by
  Rubin's rules; `mi_cox()` and `mi_finegray()` are shortcuts.
  `tbl_regression()` methods and `tbl_cox_compare()` report them.

* Curves: `mi_km()` and `mi_cif()` estimate weighted Kaplan-Meier and
  cumulative incidence curves, pooled on the complementary log-log scale;
  `tbl_km()`, `tbl_cif()` and `mi_plot_curve()` report them.

* `ps_recommend()` and `tbl_ps_recommend()` compare weighting and matching
  methods by balance and effective sample size and recommend one.

* `ipcw_weights()`, `ipsw_weights()`, `ipmw_weights()` and
  `combine_weights()` build censoring, selection and missingness weights.

* `mi_report()` drafts a methods paragraph.

* `tidy()` and `glance()` methods (re-exported from 'generics') for pooled
  and complete-data models, balance summaries and curves, so results flow
  into ggplot2, gt, flextable or modelsummary.

* `mi_love_plot()` now draws its own ggplot: the SMD before and after
  adjustment, with the median and range over imputations and a threshold
  line; `autoplot()` works on `mi_balance()` results.

* `mi_ph_test()` tests proportional hazards with `cox.zph()` in each
  imputation and pools the per-term and global statistics with the D2 rule,
  reporting the share of imputations with p < 0.05.

* `tbl_compare_cc_mi()` puts complete-case and multiple-imputation
  estimates of the same model side by side, repeating any matching or
  weighting on the complete cases, with the n of each analysis.

* `mi_km_plot()` (and `autoplot()` on `mi_km()`/`mi_cif()` results) draws
  pooled curves with confidence bands and a table of numbers at risk
  averaged over imputations (sums of weights when weighted); `tidy()` with
  `times` returns them.

* `mi_sensitivity()` runs a delta-adjustment (pattern-mixture) sensitivity
  analysis for data missing not at random: additive shifts for continuous
  variables and log-odds shifts for binary ones, with `print()`, `tidy()`
  and `plot()` methods.

* `mi_evalue()` computes E-values (VanderWeele and Ding) for hazard, odds
  and risk ratios from a model or from numbers, with the common-outcome
  conversions.

* `mi_trim_weights()` truncates weights per imputation at percentiles
  (default 1st and 99th) or fixed values, recording the effective sample
  size, the largest weight and the number changed before and after;
  `mi_report()` mentions the truncation.

* `mi_rmst()` estimates the restricted mean survival time by group and the
  differences between groups from (weighted) Kaplan-Meier curves, pooled
  by Rubin's rules.

* Behaviour worth knowing:
  - `mi_match()` uses no caliper by default, so every treated patient is
    kept for the ATT; with a caliper, the label, table notes and
    `mi_report()` say how many treated patients had no match.
  - With `restrict`, the estimand is labelled a partial ATE in the
    restricted population, with its bounds and the number excluded.
  - `mi_ess()` gives Kish effective sample sizes from the matching or
    weighting weights (allowing for ratio and replacement) and the number
    kept; `ps_recommend()` measures the ATT/ATC share against the target
    group.
  - Propensity score formulas must name their covariates; `.` is refused so
    that time, event and identifiers cannot enter the model.
  - Fine-Gray models after matching or weighting use one id per patient,
    multiply the censoring and treatment weights, and cluster on the
    matched set or patient.
  - `ipcw_weights()` uses 1 / G(T-) for events by the horizon and 1 / G(t)
    for patients still at risk; `method = "km"` warns that covariates are
    ignored, and `method = "cox"` no longer builds an n x n matrix.
  - Curve tables label intervals with the requested `conf.level`; pooled
    curves fall back to Rubin's rules on the probability scale when an
    imputation has a survival of 0 or 1.
  - Single-dataset linear models use t intervals.

* Every verb also works on a complete data frame.


* Phase 2: `tbl_summary_mi()` makes a baseline table from imputed data that
  is a real gtsummary `tbl_summary`, with statistics pooled over imputations,
  original missing counts and an optional observed-vs-imputed layout.
  `add_p_mi()` adds p-values pooled with Rubin's rules (D1 or D2), and
  `add_overall()` and `add_n()` work on these tables.

* Phase 1: `mi_diagnose()`, `mi_recommend()` (White and von Hippel rules for
  `m`, a method and reason per variable, survival-aware predictor matrix),
  `mi_impute()`, `mi_check()`, `mi_complete()` and the `miclin_cohort`
  dataset.
