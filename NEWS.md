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
  `tbl_km()`, `tbl_cif()` and `plot_km()` report them.

* `ps_recommend()` and `tbl_ps_recommend()` compare weighting and matching
  methods by balance and effective sample size and recommend one.

* `ipcw_weights()`, `ipsw_weights()`, `ipmw_weights()` and
  `combine_weights()` build censoring, selection and missingness weights.

* `mi_report()` drafts a methods paragraph.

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
