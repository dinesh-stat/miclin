# Write a methods paragraph

`mi_report()` drafts a short methods paragraph from the objects of an
analysis: the imputation (an `mi_mids` from
[`mi_impute()`](https://dinesh-stat.github.io/miclin/reference/mi_impute.md)),
the matching or weighting (from
[`mi_match()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md)
or
[`mi_weight()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md))
and the outcome model (from
[`mi_model()`](https://dinesh-stat.github.io/miclin/reference/mi_model.md)).
Give any subset; the text covers what it is given. It is a starting
point to edit, not a finished text.

## Usage

``` r
mi_report(..., threshold = 0.1)
```

## Arguments

- ...:

  Objects to describe: an `mi_mids`, an `mi_causal` object, an
  `mi_pooled` or `mi_single` model, in any order.

- threshold:

  SMD threshold used to summarise balance.

## Value

A character string of class `"mi_report"`, printed wrapped.

## Examples

``` r
# \donttest{
imp <- mi_impute(miclin_cohort, treatment = "treated", time = "time",
                 event = "event", id = "id", m_rule = "fixed", m = 3,
                 seed = 1, check = FALSE)
#> ℹ Creating m = 3 imputations with maxit = 10 (fixed by the user).
w <- mi_weight(imp, treated ~ age + sex + bmi + diabetes + stage +
                 smoking + egfr + crp)
fit <- mi_cox(w, survival::Surv(time, event) ~ treated)
mi_report(imp, w, fit)
#> Missing covariate values were handled by multiple imputation by chained
#> equations (R package mice), creating m = 3 imputed datasets with 10 iterations
#> (seed 1). Missing data ranged from 11% to 19% per variable. Variables were
#> imputed with predictive mean matching for bmi, egfr, crp; multinomial logistic
#> regression for smoking. The imputation models included the treatment, the event
#> indicator and the Nelson-Aalen estimate of the cumulative hazard (White and
#> Royston 2009); follow-up time was not used directly. To estimate the average
#> treatment effect (ATE), the propensity score was modelled from age, sex, bmi,
#> diabetes, stage, smoking, egfr, crp and patients were balanced by propensity
#> score weighting (method "glm") with stabilized weights. The treated arm was
#> treated = 1 and the control arm treated = 0. Propensity scores were estimated
#> and matching or weighting performed within each imputed dataset (R package
#> MatchThem). After adjustment the largest absolute standardized mean difference
#> was 0.017 (all below 0.1). The outcome was analysed with a Cox proportional
#> hazards model with the estimated weights, using robust (sandwich) standard
#> errors. Standard errors treat the estimated weights as fixed and ignore the
#> estimation of the propensity score; use mi_bootstrap() for a variance that
#> accounts for it. Estimates from the 3 imputed datasets were combined by Rubin's
#> rules with Barnard-Rubin degrees of freedom (Barnard and Rubin 1999). The
#> estimated HR for treated was 0.78 (95% CI 0.66 to 0.93). Proportional hazards
#> were assessed with Schoenfeld residuals; the global test had p < 0.05 in 0% of
#> imputations.
# }
```
