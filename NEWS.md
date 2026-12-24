# miclin (development version)

## Breaking changes

* Survival times must be positive and finite: times of 0 (an event or
  censoring on the day of entry) are now an error instead of being passed
  to the model. The error suggests a small positive floor, such as
  `pmax(time, 0.5)` for times in days.

* `tbl_summary_mi()`: the argument to keep empty factor levels is now
  `keep_empty_levels = TRUE`; `drop_empty_levels` (added in this
  development version) still works with a deprecation warning.

* The minimum version of broom.helpers is lowered to 1.17.0, as required
  by gtsummary 2.1.0.

* For a multi-arm ATT the focal arm (`treated_level`) is now the
  reference level of the treatment, so outcome models compare every other
  arm with it; before, they were compared with the first level. Model
  prints, regression table notes, `mi_report()` and `mi_bootstrap()` name
  the reference arm of a multi-arm treatment.

* The calibrated standard error of `mi_negative_control()` now includes
  the standard error of the empirical null mean, so calibrated intervals
  are wider than before, most with few negative controls.

## New features

### Balance diagnostics

* `mi_dist_balance()` gives weighted Kolmogorov-Smirnov statistics and
  mean ECDF differences for each covariate before and after matching or
  weighting, averaged over imputations; `mi_plot_dist()` draws weighted
  ECDF, QQ and mirrored histogram plots.

* `mi_overlap()` adds the weighted c-statistic of the propensity score
  after matching or weighting (near 0.5 when the score no longer separates
  the arms); `mi_roc_plot()` draws the ROC curves before and after.

* `mi_ps_calibration()` checks the calibration of the propensity score by
  bins of predicted probability, with the calibration intercept and slope;
  `mi_prognostic_balance()` checks balance on a prognostic score fitted in
  the controls; `mi_ess_plot()` plots the effective sample size by arm, and
  weighted tables of `tbl_summary_mi()` show the ESS in the column headers.

### Survival and competing risks

* `mi_cox()`, `mi_km()` and `mi_rmst()` gain `entry` for delayed entry
  (left truncation); `mi_quasi_independence()` tests the quasi-independence
  of entry and event times with the conditional Kendall's tau (Tsai 1990,
  Martin and Betensky 2005), and the analyses warn when it is rejected.

* `mi_weighted_cr()` gives weighted cumulative incidence by arm with
  differences and ratios, the cause-specific hazard ratio and the Fine-Gray
  subdistribution hazard ratio, with influence-function variances summed
  over matched sets, or a bootstrap that re-estimates the weights.

* `mi_cox(firth = TRUE)` fits Firth's penalized Cox model (equal to
  `coxphf::coxphf()` without weights, and allowing weights, strata and
  clusters); `firth = "auto"` uses it when a level has fewer than 5 events,
  and sparse data otherwise give a message suggesting it.

### Sensitivity analysis

* `mi_rosenbaum()` gives Rosenbaum bounds and the critical Gamma for 1:1
  matched pairs (binary, continuous and survival outcomes), printed beside
  an E-value.

* `mi_evalue()` accepts risk differences (converted with the reference
  risk) and mean differences such as RMST differences (standardized and
  converted with exp(0.91 d)), and results of `mi_surv_contrast()` and
  `mi_rmst()` directly.

### Treatments, tables and workflow

* `mi_weight(continuous = TRUE)` weights a continuous treatment (a dose) by
  the stabilized inverse generalized propensity score, with
  treatment-covariate correlations as balance; `mi_dose_response()`
  estimates the dose-response curve with a weighted marginal structural
  model on a natural spline, pooled over imputations.

* `mi_missing_table()` tabulates missing data by arm, with the most common
  missing-data patterns.

* `mi_spec()` and `mi_run()` store a whole analysis (imputation, design,
  table, analyses, seed) and re-run it on new data reproducibly.

* `mi_simulate()` generates cohorts with a known treatment effect
  (confounding, missing at random covariates, competing events, sites), with
  the truth from both potential outcomes; `mi_selfcheck()` checks miclin's
  results against WeightIt, MatchIt, mice, survival, survey and survRM2 on
  the installed versions.

* Faster on large cohorts. `tbl_summary_mi()` on a matched or weighted
  design computes the tables of imputations 2 to m directly from the
  completed data, using the first imputation's table as a template (with
  identical results, and the previous path for anything it does not
  cover); survival and incidence curves are pooled over imputations in one
  vectorised pass. With 100,000 patients and m = 20, weighting, a Cox
  model, Kaplan-Meier curves and a weighted Table 1 took 283 s instead of
  477 s; the table 23 s instead of 196 s. The remaining time is mostly in
  `WeightIt::weightit()`, `survival::coxph()` and `survival::survfit()`;
  completing the imputed data sets takes under 1 s.

* Weighted tables show the effective sample size in the column headers
  with a thousands separator, like N.

### Other

* `mi_gcomp_surv()` (g-computation) and `mi_aipw_surv()` (augmented inverse
  probability weighting) estimate marginal survival curves, survival and
  risk differences and ratios at chosen times, and restricted mean
  survival times from Cox outcome models, for the ATE, ATT or ATC, with
  influence-function or bootstrap standard errors pooled over imputations.

* `mi_riskset_match()` matches each exposed patient, on the date of
  exposure, to controls eligible on that date (not yet exposed, in
  follow-up, equal exact keys, an optional rule), with widening tolerance
  tiers for a numeric key, several controls per set, optional reuse across
  sets and reproducible draws; one matched data set per imputation.

* `mi_mediation()` splits an exposure effect into direct and indirect
  effects: by mediator-probability weighting (natural effects, with
  sequential path-specific effects for several ordered mediators) or by
  the product of coefficients (linear models, or Aalen additive hazards
  for survival), with bootstrap or simulation standard errors pooled over
  imputations.

* `mi_ccw()` emulates a target trial with clone-censor-weight: clones of
  each patient follow a treat-within-grace and a no-treatment strategy, are
  censored at deviation and weighted by inverse probability of censoring,
  and give survival curves, risk differences and risk ratios, with a
  patient-level bootstrap pooled over imputations. A new article,
  "Risk-set matching and target trial emulation", shows both designs.

* `mi_export()` writes gtsummary tables, data frames and plots to Word
  (`.docx`, with 'flextable' and 'officer') or Excel (`.xlsx`, with
  'openxlsx'), one heading or worksheet per table, keeping footnotes and
  source notes.

* `mi_plot_curve()` gains `risk.table = TRUE`, which adds the numbers at
  risk under the curves (as `mi_km_plot()`), and the new `mi_risk_table()`
  returns them with cumulative events and censorings: averaged over
  imputations, and sums of weights for weighted curves.

* `mi_gray_test()` runs Gray's test comparing cumulative incidence between
  groups ('cmprsk'), combining the statistics over imputations with the D2
  rule; `tbl_cif(add_p = TRUE)` adds it to cumulative incidence tables. It
  is refused for weighted data, where `mi_finegray()` should be used.

* `ipcw_split()` gives time-varying inverse probability of censoring
  weights over the whole follow-up: it splits follow-up into start-stop
  intervals (at every event time, or a grid) weighted by
  1 / G(t-) from a Kaplan-Meier or Cox model of censoring, for weighted
  Kaplan-Meier curves and Cox models. `ipcw_weights()` still gives
  fixed-horizon weights.

* `mi_gcomp()` (g-computation) and `mi_aipw()` (augmented inverse
  probability weighting, doubly robust) estimate marginal treatment effects
  (ATE, ATT, ATC) for binary, continuous and count outcomes: mean outcomes
  per arm, difference, ratio and odds ratio, estimated in each imputation
  and pooled by Rubin's rules, with influence-function or bootstrap
  standard errors.

* `mi_impute(engine = "smcfcs")` imputes with substantive model compatible
  fully conditional specification ('smcfcs') for Cox, linear, logistic and
  Poisson analysis models, translating the plan's methods and predictors;
  the result is a `mids` that the rest of the workflow uses unchanged.
  `mi_check()` now says when convergence cannot be assessed because there
  are no chain statistics.

* `mi_passive()` sets up passive imputation of derived variables (body
  mass index, ratios, interactions) in a plan: mice's `~I()` method, no
  feedback into their components and a visit sequence that recomputes them
  after their components.

* `mi_tipping_point()` runs a delta-adjustment sensitivity analysis over a
  grid of shifts, optionally in one treatment arm only, and finds the
  tipping points where the confidence interval reaches the null and where
  the estimate crosses it. `mi_sensitivity()` gains `shift_where` to shift
  the imputed values of a subset of patients.

* `mi_negative_control()` repeats the primary analysis (same imputations,
  matching or weighting) for negative control outcomes, flags associations
  that suggest residual confounding and, with three or more, estimates an
  empirical null distribution and calibrates the primary estimate.

* `mi_weight()` supports multi-arm treatments (3 to 10 categories) with a
  multinomial propensity score, for the ATE or the ATT of a focal arm
  (`treated_level`), on complete and imputed data. `mi_model()`,
  `mi_bootstrap()`, `mi_km()`, `mi_ess()`, `mi_trim_weights()`,
  `mi_report()` and the balance functions report every arm; balance is
  summarised by the largest absolute SMD over all pairs of arms.
  `mi_match()` (as 'MatchIt'), `restrict`, `mi_ps_plot()`, `mi_overlap()`,
  `mi_rmst()` and `mi_surv_contrast()` stay binary-only and say so.

## Fixes from a second review

* `mi_gcomp()` and `mi_aipw()` include `offset()` terms of the outcome
  model (such as log follow-up in a Poisson model) in every prediction,
  influence function and augmentation term, so the arm means are expected
  counts over the observed follow-up. They ignored the offset before,
  giving wrong estimates and standard errors.

* `mi_bootstrap()` refits the propensity score of a multi-arm ATT with its
  focal arm; every resample failed before. A bootstrap in which every
  resample fails is now an error naming the first failure.

* A covariate that is not estimable (no events at a level) no longer
  blanks other variables whose names start with its name (`stage_score`
  after `stage`): terms are mapped to variables through the model matrix.

* Multi-arm balance tables report, for each covariate, the variance ratio
  farthest from 1 over the pairs of arms in either direction (0.71 rather
  than 1.05); before, the largest ratio was taken. With imputed data each
  pair is averaged over imputations before the worst pair is chosen. Two
  arms are unchanged (cobalt's ratio, averaged over imputations).

* `mi_negative_control()` warns with fewer than 5 negative controls, and
  whenever the empirical null SD is estimated as 0, and returns the
  standard error of the null mean (`se_mean`).

* `tbl_summary_mi()` gains `keep_empty_levels` (default `FALSE`); `TRUE`
  keeps empty factor levels as "0 (0%)" rows.

* `ipcw_split()` returns a summary of the weights (attribute
  `ipcw_summary`), truncates them at an upper quantile with `trim`, and
  warns when a Cox censoring weight is above 20.

* `mi_impute(engine = "smcfcs")` keeps every other covariate of the
  substantive model in the covariate model of each imputed one, even
  where the plan's (quickpred) predictor matrix left it out, and stores
  the predictor matrix given to 'smcfcs'.

* Weighted summary tables (`tbl_summary_mi()` after matching or
  weighting) stop with an informative error when 'cardx' older than 0.3.3
  is installed with 'cards' 0.9.0 or later, a combination in which
  `gtsummary::tbl_svysummary()` itself fails; 'cardx' (>= 0.3.3) is
  listed in Suggests and the minimum 'rlang' is now 1.1.1, as required by
  gtsummary 2.1.0.

## Fixes from an independent review

* `mi_rmst()` standard errors are the infinitesimal-jackknife (influence
  function) variance of the RMST, clustered on matched sets: they no
  longer change when all weights are multiplied by a constant, and
  differences use the same influence functions. Without weights they are
  unchanged.

* Curves are no longer extrapolated past the last follow-up of a group:
  `mi_surv_contrast()` stops for such times, `tbl_km()` and `tbl_cif()`
  show "NE" with a footnote, and `tidy()` of a curve returns `NA` with a
  warning.

* The treatment stored by `mi_model()` is that of `mi_match()` or
  `mi_weight()`, or the treatment declared in `mi_impute()` when it is in
  the formula; never the first variable of the formula. `mi_evalue()`,
  `mi_sensitivity()`, `mi_negative_control()` and `tbl_cox_compare()` ask
  for `term` (or `include`) otherwise.

* Minimum versions are now gtsummary 2.1.0, MatchIt 4.7.0, mice 3.17.0
  and WeightIt 2.2.0, tested in a new continuous integration job.

* Input validation: survival times must be positive and finite; a factor
  event in a Cox model or Kaplan-Meier curve is a clear error; rows dropped
  for missing analysis variables are reported and `n` counts the patients
  analysed; a competing-risk status must have censoring as its first
  level; zero total weight in a group is an error; no events at a level of
  a categorical covariate makes its effect not estimable (`NA`, with a
  warning) and fewer than 5 events warn, also per arm in `mi_gcomp()` and
  `mi_aipw()`, which now pass on glm separation warnings.

* `mi_match()` and `mi_weight()` stop for propensity score covariates
  missing for every patient, drop constant ones with a message, warn
  about propensity scores outside [0.01, 0.99] and, on imputed data, about
  duplicated ids. The `treated_level` hint no longer suggests one value.

* `mi_impute()` stops for variables missing for every row, warns about
  duplicated ids and, when `seed` is given, leaves the global random
  number stream as it was.

* A single imputation (`m = 1`) now works after `mi_match()` and
  `mi_weight()`.

* `tbl_summary_mi()` drops empty factor levels; summary table footnotes
  state the percentage denominator, half-up rounding and that no
  small-cell suppression is applied; curve table footnotes name the
  confidence interval and standard error type; the model header states
  the tie method. The documentation describes how `parallel = TRUE`
  imputations differ from sequential ones and the run time of
  `mi_bootstrap()`.

# miclin 0.2.0

* Initial CRAN submission.

## Breaking changes

These change the behaviour of the development versions on GitHub, which
were all numbered 0.1.0; some of the affected functions were added during
that development.

* `mi_match()`, `mi_weight()` and `ps_recommend()` need `treated_level =`
  for a factor or character treatment and stop without it; previously the
  treated arm was guessed. 0/1 and logical treatments are unchanged.

* `plot_km()` is renamed `mi_plot_curve()`.

* `mi_trim_weights()` replaces `at =` with `upper =`, `lower =` and
  `by_arm =`: by default only weights above the 99th percentile of their
  own treatment arm are truncated (previously both tails, over all
  patients), and `mi_weight(trim =)` uses the same rule.

* `mi_recommend()` now uses every non-excluded variable as a predictor of
  every other when there are at most 25 candidate predictors (previously
  always `mice::quickpred()`), so imputations and results can change;
  `predictors = "quickpred"` restores the old behaviour.

* `mi_rmst()` stops when `tau` exceeds the follow-up of any arm, and
  `mi_evalue()` stops when the requested term is not in the model, instead
  of returning a result.

## New features and fixes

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
  variables and log-odds shifts for binary ones, applied inside the chained
  equations (`mice(post =)`) so the other variables are imputed given the
  shifted values and `delta = 0` is exactly the main analysis. An
  `analysis` function can repeat a whole matching or weighting pipeline.
  The session's random number stream is left unchanged. The shift is
  written into the `post` command, so it works with every supported
  version of 'mice', and imputations made with `mice(future = TRUE)` are
  redone the same way. `print()`,
  `tidy()` and `plot()` methods.

* `mi_evalue()` computes E-values (VanderWeele and Ding) for hazard, odds
  and risk ratios from a model or from numbers, with the common-outcome
  conversions.

* `mi_trim_weights()` truncates weights per imputation and treatment arm:
  by default only weights above the 99th percentile of their arm are
  lowered; a lower bound or fixed values are optional. `mi_weight(trim =)`
  uses the same rule and gives the same weights. The effective sample
  size, largest weight and number changed are recorded, and `mi_report()`
  mentions the truncation.

* `mi_rmst()` estimates the restricted mean survival time by group and the
  differences between groups from (weighted) Kaplan-Meier curves, pooled
  by Rubin's rules. `tau` may not exceed the follow-up of any arm in any
  imputation; by default it is set to that limit.

* `mi_surv_contrast()` gives differences or ratios of survival or
  cumulative incidence between groups at fixed times, pooled over
  imputations.

* `mi_bootstrap()` refits an outcome model after matching or weighting with
  a variance that accounts for estimating the propensity score:
  M-estimation through 'WeightIt' when available, otherwise a bootstrap of
  the propensity score and outcome steps within each imputation, pooled by
  Rubin's rules. Tables and `mi_report()` state the variance method.
  M-estimation is used only with 'WeightIt' 2.2.0 or later (older
  versions treat Cox weights as fixed or get some variances wrong);
  otherwise `"auto"` falls back to the bootstrap with a message ('WeightIt'
  stays at its current minimum version for everything else). The bootstrap
  uses `R = 1000` resamples by default, the recommended minimum for
  reported results. Every M-estimation fit is checked to have used the
  M-estimation variance.

* `mi_overlap()` reports the propensity score c-statistic pooled over
  imputations (DeLong standard error, Rubin's rules on the logit scale),
  the share of patients outside common support, weight percentiles and
  maxima, and the effective sample size by arm.

* Imputation model:
  - `mi_recommend()` uses every non-excluded variable as a predictor of
    every other by default, so the imputation model is congenial with the
    analysis; `mice::quickpred()` is used only with more than 25 candidate
    predictors or with `predictors = "quickpred"`. `covariates =` (also in
    `mi_impute()`) forces the analysis covariates in.
  - With competing risks (an event coded 0, 1, 2, ..., a factor, or a
    `competing =` indicator) each cause gets an indicator and a
    cause-specific Nelson-Aalen term (Bartlett and Taylor 2016).
  - `mi_impute()` accepts `maxit` and states the `m` chosen, why, and a
    run-time estimate after a pilot run. `mi_check()` reports convergence
    as not assessable, never as a pass, when R-hat cannot be computed.

* Treatment coding: `mi_match()`, `mi_weight()` and `ps_recommend()` take
  `treated_level =`; 0/1 and logical treatments need none, factors and
  characters must say which arm is treated. The treatment is recoded to
  0/1, and the arms are messaged, stored and reported.

* Safety checks: missing, negative or infinite weights are refused wherever
  weights enter; models stop with a clear message when there are no events
  (or none of the requested cause), and curves warn; `m = 1` gives a
  single-imputation result that says it has no between-imputation
  variance. `mi_evalue()` (and `mi_sensitivity()`, `mi_report()`) find the
  treatment coefficient by name or prefix and never fall back to another
  term.

* Reporting: tables, printed models and `mi_report()` say that standard
  errors after matching or weighting treat the weights as fixed. Curves,
  RMST and survival contrasts pool with Barnard-Rubin degrees of freedom
  using the group size. `tbl_summary_mi()` footnotes that missing counts
  come from the original data.

* `plot_km()` is renamed `mi_plot_curve()`.

* A new article, `vignette("validation")`, lists the independent checks in
  the test suite and the package versions they were run with.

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
