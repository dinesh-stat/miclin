# Changelog

## miclin 0.2.0

- Initial CRAN submission.

### Breaking changes

These change the behaviour of the development versions on GitHub, which
were all numbered 0.1.0; some of the affected functions were added
during that development.

- [`mi_match()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md),
  [`mi_weight()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md)
  and
  [`ps_recommend()`](https://dinesh-stat.github.io/miclin/reference/ps_recommend.md)
  need `treated_level =` for a factor or character treatment and stop
  without it; previously the treated arm was guessed. 0/1 and logical
  treatments are unchanged.

- `plot_km()` is renamed
  [`mi_plot_curve()`](https://dinesh-stat.github.io/miclin/reference/tbl_km.md).

- [`mi_trim_weights()`](https://dinesh-stat.github.io/miclin/reference/mi_trim_weights.md)
  replaces `at =` with `upper =`, `lower =` and `by_arm =`: by default
  only weights above the 99th percentile of their own treatment arm are
  truncated (previously both tails, over all patients), and
  `mi_weight(trim =)` uses the same rule.

- [`mi_recommend()`](https://dinesh-stat.github.io/miclin/reference/mi_recommend.md)
  now uses every non-excluded variable as a predictor of every other
  when there are at most 25 candidate predictors (previously always
  [`mice::quickpred()`](https://amices.org/mice/reference/quickpred.html)),
  so imputations and results can change; `predictors = "quickpred"`
  restores the old behaviour.

- [`mi_rmst()`](https://dinesh-stat.github.io/miclin/reference/mi_rmst.md)
  stops when `tau` exceeds the follow-up of any arm, and
  [`mi_evalue()`](https://dinesh-stat.github.io/miclin/reference/mi_evalue.md)
  stops when the requested term is not in the model, instead of
  returning a result.

### New features and fixes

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
  and log-odds shifts for binary ones, applied inside the chained
  equations (`mice(post =)`) so the other variables are imputed given
  the shifted values and `delta = 0` is exactly the main analysis. An
  `analysis` function can repeat a whole matching or weighting pipeline.
  The session’s random number stream is left unchanged. The shift is
  written into the `post` command, so it works with every supported
  version of ‘mice’, and imputations made with `mice(future = TRUE)` are
  redone the same way. [`print()`](https://rdrr.io/r/base/print.html),
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods.

- [`mi_evalue()`](https://dinesh-stat.github.io/miclin/reference/mi_evalue.md)
  computes E-values (VanderWeele and Ding) for hazard, odds and risk
  ratios from a model or from numbers, with the common-outcome
  conversions.

- [`mi_trim_weights()`](https://dinesh-stat.github.io/miclin/reference/mi_trim_weights.md)
  truncates weights per imputation and treatment arm: by default only
  weights above the 99th percentile of their arm are lowered; a lower
  bound or fixed values are optional. `mi_weight(trim =)` uses the same
  rule and gives the same weights. The effective sample size, largest
  weight and number changed are recorded, and
  [`mi_report()`](https://dinesh-stat.github.io/miclin/reference/mi_report.md)
  mentions the truncation.

- [`mi_rmst()`](https://dinesh-stat.github.io/miclin/reference/mi_rmst.md)
  estimates the restricted mean survival time by group and the
  differences between groups from (weighted) Kaplan-Meier curves, pooled
  by Rubin’s rules. `tau` may not exceed the follow-up of any arm in any
  imputation; by default it is set to that limit.

- [`mi_surv_contrast()`](https://dinesh-stat.github.io/miclin/reference/mi_surv_contrast.md)
  gives differences or ratios of survival or cumulative incidence
  between groups at fixed times, pooled over imputations.

- [`mi_bootstrap()`](https://dinesh-stat.github.io/miclin/reference/mi_bootstrap.md)
  refits an outcome model after matching or weighting with a variance
  that accounts for estimating the propensity score: M-estimation
  through ‘WeightIt’ when available, otherwise a bootstrap of the
  propensity score and outcome steps within each imputation, pooled by
  Rubin’s rules. Tables and
  [`mi_report()`](https://dinesh-stat.github.io/miclin/reference/mi_report.md)
  state the variance method. M-estimation is used only with ‘WeightIt’
  2.2.0 or later (older versions treat Cox weights as fixed or get some
  variances wrong); otherwise `"auto"` falls back to the bootstrap with
  a message (‘WeightIt’ stays at its current minimum version for
  everything else). The bootstrap uses `R = 1000` resamples by default,
  the recommended minimum for reported results. Every M-estimation fit
  is checked to have used the M-estimation variance.

- [`mi_overlap()`](https://dinesh-stat.github.io/miclin/reference/mi_overlap.md)
  reports the propensity score c-statistic pooled over imputations
  (DeLong standard error, Rubin’s rules on the logit scale), the share
  of patients outside common support, weight percentiles and maxima, and
  the effective sample size by arm.

- Imputation model:

  - [`mi_recommend()`](https://dinesh-stat.github.io/miclin/reference/mi_recommend.md)
    uses every non-excluded variable as a predictor of every other by
    default, so the imputation model is congenial with the analysis;
    [`mice::quickpred()`](https://amices.org/mice/reference/quickpred.html)
    is used only with more than 25 candidate predictors or with
    `predictors = "quickpred"`. `covariates =` (also in
    [`mi_impute()`](https://dinesh-stat.github.io/miclin/reference/mi_impute.md))
    forces the analysis covariates in.
  - With competing risks (an event coded 0, 1, 2, …, a factor, or a
    `competing =` indicator) each cause gets an indicator and a
    cause-specific Nelson-Aalen term (Bartlett and Taylor 2016).
  - [`mi_impute()`](https://dinesh-stat.github.io/miclin/reference/mi_impute.md)
    accepts `maxit` and states the `m` chosen, why, and a run-time
    estimate after a pilot run.
    [`mi_check()`](https://dinesh-stat.github.io/miclin/reference/mi_check.md)
    reports convergence as not assessable, never as a pass, when R-hat
    cannot be computed.

- Treatment coding:
  [`mi_match()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md),
  [`mi_weight()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md)
  and
  [`ps_recommend()`](https://dinesh-stat.github.io/miclin/reference/ps_recommend.md)
  take `treated_level =`; 0/1 and logical treatments need none, factors
  and characters must say which arm is treated. The treatment is recoded
  to 0/1, and the arms are messaged, stored and reported.

- Safety checks: missing, negative or infinite weights are refused
  wherever weights enter; models stop with a clear message when there
  are no events (or none of the requested cause), and curves warn;
  `m = 1` gives a single-imputation result that says it has no
  between-imputation variance.
  [`mi_evalue()`](https://dinesh-stat.github.io/miclin/reference/mi_evalue.md)
  (and
  [`mi_sensitivity()`](https://dinesh-stat.github.io/miclin/reference/mi_sensitivity.md),
  [`mi_report()`](https://dinesh-stat.github.io/miclin/reference/mi_report.md))
  find the treatment coefficient by name or prefix and never fall back
  to another term.

- Reporting: tables, printed models and
  [`mi_report()`](https://dinesh-stat.github.io/miclin/reference/mi_report.md)
  say that standard errors after matching or weighting treat the weights
  as fixed. Curves, RMST and survival contrasts pool with Barnard-Rubin
  degrees of freedom using the group size.
  [`tbl_summary_mi()`](https://dinesh-stat.github.io/miclin/reference/tbl_summary_mi.md)
  footnotes that missing counts come from the original data.

- `plot_km()` is renamed
  [`mi_plot_curve()`](https://dinesh-stat.github.io/miclin/reference/tbl_km.md).

- A new article,
  [`vignette("validation")`](https://dinesh-stat.github.io/miclin/articles/validation.md),
  lists the independent checks in the test suite and the package
  versions they were run with.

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
