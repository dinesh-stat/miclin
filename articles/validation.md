# How miclin is validated

miclin combines well-tested packages; its own code mostly decides how
they are called, recodes inputs and pools results. Its test suite
therefore checks the numbers it reports against calculations that do not
use miclin’s own code paths.

## Independent checks in the test suite

| Result | Checked against |
|----|----|
| Pooled estimates, standard errors and lambda of [`mi_cox()`](https://dinesh-stat.github.io/miclin/reference/mi_model.md) | Rubin’s rules computed by hand from per-imputation [`survival::coxph()`](https://rdrr.io/pkg/survival/man/coxph.html) fits |
| Kaplan-Meier survival and intervals in [`tbl_km()`](https://dinesh-stat.github.io/miclin/reference/tbl_km.md) | `summary(survival::survfit())`; the pooled interval of identical imputations against the single-data interval on the Barnard-Rubin t quantile |
| Cumulative incidence in [`mi_cif()`](https://dinesh-stat.github.io/miclin/reference/mi_km.md) | [`cmprsk::cuminc()`](https://rdrr.io/pkg/cmprsk/man/cuminc.html) |
| Fine-Gray coefficients and standard errors in [`mi_finegray()`](https://dinesh-stat.github.io/miclin/reference/mi_model.md) | [`cmprsk::crr()`](https://rdrr.io/pkg/cmprsk/man/crr.html) |
| Restricted mean survival time in [`mi_rmst()`](https://dinesh-stat.github.io/miclin/reference/mi_rmst.md) | the area under the Kaplan-Meier curve by hand; [`survRM2::rmst2()`](https://rdrr.io/pkg/survRM2/man/rmst2.html) |
| E-values in [`mi_evalue()`](https://dinesh-stat.github.io/miclin/reference/mi_evalue.md) | the published example of VanderWeele and Ding (2017); [`EValue::evalues.HR()`](https://rdrr.io/pkg/EValue/man/evalues.HR.html), `evalues.RR()` and `evalues.OR()` |
| SMDs and variance ratios in [`tbl_balance()`](https://dinesh-stat.github.io/miclin/reference/mi_balance.md) | weighted means and variances by hand |
| Propensity score c-statistic and DeLong SE in [`mi_overlap()`](https://dinesh-stat.github.io/miclin/reference/mi_overlap.md) | all pairwise comparisons by hand; [`pROC::roc()`](https://rdrr.io/pkg/pROC/man/roc.html) and `pROC::var()` |
| M-estimation variances in [`mi_bootstrap()`](https://dinesh-stat.github.io/miclin/reference/mi_bootstrap.md) | a bootstrap written by hand that re-estimates the propensity score in each resample (Cox and logistic models); the fixed-weight robust standard error, which they must differ from; Rubin’s rules by hand over per-imputation `WeightIt` fits |
| Truncated weights in [`mi_trim_weights()`](https://dinesh-stat.github.io/miclin/reference/mi_trim_weights.md) and `mi_weight(trim =)` | per-arm quantiles by hand; both functions give the same weights |
| Survival differences and ratios in [`mi_surv_contrast()`](https://dinesh-stat.github.io/miclin/reference/mi_surv_contrast.md) | `summary(survival::survfit())` by hand, pooled with [`mice::pool.scalar()`](https://amices.org/mice/reference/pool.scalar.html) |
| [`mi_sensitivity()`](https://dinesh-stat.github.io/miclin/reference/mi_sensitivity.md) with `delta = 0` | identical to the standard pooled analysis |

Checks against ‘cmprsk’, ‘EValue’, ‘survRM2’ and ‘pROC’ run when those
packages are installed and are skipped otherwise. Table snapshots record
only the layout (headers, labels and notes) with every number masked;
the numbers themselves are compared with `expect_equal()`.

## Versions used for validation

The checks above were last run with R 4.6.2 and:

| Package       | Version |
|---------------|---------|
| mice          | 3.20.0  |
| MatchIt       | 4.8.2   |
| MatchThem     | 1.2.1   |
| WeightIt      | 2.2.0   |
| cobalt        | 5.1.0   |
| survival      | 3.8.13  |
| gtsummary     | 2.7.0   |
| cards         | 0.9.0   |
| broom.helpers | 1.23.0  |
| survey        | 4.5     |
| cmprsk        | 2.2.12  |
| EValue        | 4.1.4   |
| survRM2       | 1.0.5   |
| pROC          | 1.19.1  |

Later versions are expected to work; if a result changes after updating
one of these packages, rerun the test suite (`devtools::test()`) to see
which check moved.

## Known approximations

- After matching or weighting, the standard errors of
  [`mi_model()`](https://dinesh-stat.github.io/miclin/reference/mi_model.md),
  [`mi_km()`](https://dinesh-stat.github.io/miclin/reference/mi_km.md),
  [`mi_rmst()`](https://dinesh-stat.github.io/miclin/reference/mi_rmst.md)
  and
  [`mi_surv_contrast()`](https://dinesh-stat.github.io/miclin/reference/mi_surv_contrast.md)
  treat the weights as fixed and ignore the estimation of the propensity
  score. Tables and
  [`mi_report()`](https://dinesh-stat.github.io/miclin/reference/mi_report.md)
  say so.
  [`mi_bootstrap()`](https://dinesh-stat.github.io/miclin/reference/mi_bootstrap.md)
  gives a variance that accounts for it. Its M-estimation needs
  ‘WeightIt’ 2.2.0 or later (earlier versions treat Cox weights as fixed
  or compute some variances incorrectly); with an older version
  [`mi_bootstrap()`](https://dinesh-stat.github.io/miclin/reference/mi_bootstrap.md)
  uses the bootstrap instead, by default with 1000 resamples. Tests that
  need M-estimation are skipped on older ‘WeightIt’ versions.
- RMST and survival differences treat the groups as independent.
- The `maxit` rule of
  [`mi_recommend()`](https://dinesh-stat.github.io/miclin/reference/mi_recommend.md)
  (20 iterations when a variable is over 30% missing, otherwise 10) is a
  heuristic; check convergence with
  [`mi_check()`](https://dinesh-stat.github.io/miclin/reference/mi_check.md),
  which reports “not assessable” rather than a pass when R-hat cannot be
  computed (one imputation or fewer than 4 iterations).
