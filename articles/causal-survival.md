# Causal survival analysis with imputed data

This vignette estimates the effect of treatment on survival in
`miclin_cohort` when covariates are missing. The steps are:

1.  impute the missing covariates;
2.  choose a propensity score method;
3.  match or weight *within* each imputed dataset;
4.  check balance;
5.  fit the outcome model in each imputed dataset and pool the estimates
    with Rubin’s rules;
6.  report survival curves, the baseline table and a methods paragraph;
7.  check how sensitive the result is to missing data and unmeasured
    confounding.

The data were simulated with a true *conditional* hazard ratio of 0.7
for treatment. Matching and weighting estimate a *marginal* hazard
ratio, which for a Cox model is closer to 1 than the conditional one
(the hazard ratio is not collapsible), so do not expect 0.7 exactly.

``` r

library(miclin)
library(survival)
ps <- treated ~ age + sex + bmi + diabetes + stage + smoking + egfr + crp
```

## 1. Impute

Five imputations keep this vignette fast; in practice use the number
that
[`mi_recommend()`](https://dinesh-stat.github.io/miclin/reference/mi_recommend.md)
proposes.

``` r

imp <- mi_impute(miclin_cohort, treatment = "treated", time = "time",
                 event = "event", id = "id", m_rule = "fixed", m = 5,
                 seed = 2026, check = FALSE)
#> i Creating m = 5 imputations with maxit = 10 (fixed by the user).
imp
#> 
#> -- Multiply imputed data -------------------------------------------------------
#> * 5 imputations of 1000 rows, maxit = 10.
#> * Imputed 4 variables: "bmi", "smoking", "egfr", and "crp".
#> * Seed 2026; ran in 3 secs.
#> i m = 5 is below the White rule (49)
```

## 2. Choose a method

[`ps_recommend()`](https://dinesh-stat.github.io/miclin/reference/ps_recommend.md)
runs several weighting methods in every imputation and ranks them by the
largest absolute standardized mean difference (SMD) they leave, among
methods that keep enough of the sample.

``` r

rec <- ps_recommend(imp, ps, methods = c("glm", "ebal"))
rec
#> 
#> -- Propensity score method comparison ------------------------------------------
#> * Estimand ATE; ranked by max |SMD|, averaged over 5 imputations.
#> v Recommended: weighting: ebal.
#> i Best balance (max |SMD| = 0.000) among methods keeping at least 50% of the
#>   sample (92% kept); all covariates have |SMD| < 0.1.
#> 
#>  rank      type method max_smd mean_smd max_ks     ess ess_share   ok error
#>     1 weighting   ebal   0.000    0.000  0.050 918.198     0.918 TRUE  <NA>
#>     2 weighting    glm   0.015    0.006  0.051 918.503     0.919 TRUE  <NA>
```

## 3. Weight and match

Inverse probability of treatment weights for the average treatment
effect (ATE), stabilized, estimated within each imputation (via
‘MatchThem’):

``` r

w <- mi_weight(imp, ps, estimand = "ATE")
mi_ess(w)
#>    imputation arm   n n_kept      ess
#> 1           1   0 544    544 507.2770
#> 2           1   1 456    456 409.4843
#> 3           2   0 544    544 506.6445
#> 4           2   1 456    456 412.3627
#> 5           3   0 544    544 507.3625
#> 6           3   1 456    456 411.9363
#> 7           4   0 544    544 507.4095
#> 8           4   1 456    456 410.8894
#> 9           5   0 544    544 508.3834
#> 10          5   1 456    456 410.7642
#> 11       mean   0 544    544 507.4154
#> 12       mean   1 456    456 411.0874
```

The treatment here is coded 0/1, so 1 is the treated arm. For a factor
or character treatment, say which arm is treated with
`treated_level = "Yes"`;
[`mi_weight()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md)
and
[`mi_match()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md)
refuse to guess.

Other estimands are a single argument away: `estimand = "ATO"` gives
overlap weights, `"ATM"` matching weights, and `restrict = "crump"`
drops patients with propensity scores outside the Crump et al. (2009)
range.

Nearest-neighbour matching for the effect in the treated (ATT), with a
caliper of 0.2 standard deviations of the propensity score logit:

``` r

mm <- mi_match(imp, ps, estimand = "ATT", caliper = 0.2)
```

## 4. Check balance

``` r

bal <- mi_balance(w)
tbl_balance(bal) |> gtsummary::as_kable()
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

``` r

mi_love_plot(w)
```

![plot of chunk love-plot](causal-survival-love-plot-1.png)

plot of chunk love-plot

Propensity score overlap before and after weighting, stacking the
imputations (`imputations = "facet"` shows each one):

``` r

mi_ps_plot(w)
```

![plot of chunk ps-overlap](causal-survival-ps-overlap-1.png)

plot of chunk ps-overlap

``` r

mi_ps_plot(mm, type = "mirror")
```

![plot of chunk ps-overlap](causal-survival-ps-overlap-2.png)

plot of chunk ps-overlap

[`mi_overlap()`](https://dinesh-stat.github.io/miclin/reference/mi_overlap.md)
puts numbers on the overlap: the propensity score c-statistic pooled
over imputations, the share of patients outside common support, and the
spread of the weights and effective sample size by arm:

``` r

mi_overlap(w)
#> 
#> -- Overlap and weight diagnostics ----------------------------------------------
#> * Propensity score c-statistic: 0.655 (0.621 to 0.688), pooled over 5
#>   imputations on the logit scale.
#> * Outside common support: 1.5% of patients (mean over imputations).
#> 
#> Weights by arm (non-zero weights, mean over imputations):
#>  arm   n n_kept ess  max   p50  p90  p99
#>    0 544    544 507 2.15 0.917 1.38 1.86
#>    1 456    456 411 2.69 0.907 1.43 2.08
```

The baseline table before and after weighting, with SMDs pooled over the
imputations:

``` r

tbl_summary_mi(w, by = "treated", include = c("age", "stage", "diabetes", "crp"),
               show = "both") |>
  add_smd_mi() |>
  gtsummary::as_kable()
```

| **Characteristic** | **0** N = 544 | **1** N = 456 | **SMD** | **0** N = 541 | **1** N = 457 | **SMD** |
|:---|:--:|:--:|:--:|:--:|:--:|:--:|
| age | 66 (60, 73) | 63 (56, 71) | -0.311 | 65 (58, 72) | 65 (58, 72) | -0.015 |
| stage |  |  |  |  |  |  |
| I | 197 (36%) | 103 (23%) | -0.302 | 164 (30%) | 137 (30%) | -0.005 |
| II | 184 (34%) | 128 (28%) | -0.125 | 171 (32%) | 144 (32%) | 0.001 |
| III | 100 (18%) | 132 (29%) | 0.251 | 125 (23%) | 105 (23%) | 0.000 |
| IV | 63 (12%) | 93 (20%) | 0.242 | 81 (15%) | 70 (15%) | 0.006 |
| diabetes | 114 (21%) | 72 (16%) | -0.134 | 99 (18%) | 82 (18%) | -0.011 |
| crp | 4.2 (2.3, 6.8) | 4.2 (2.4, 7.6) | 0.116 | 4.3 (2.4, 7.2) | 4.1 (2.2, 7.0) | 0.001 |

## 5. Outcome models

[`mi_cox()`](https://dinesh-stat.github.io/miclin/reference/mi_model.md)
fits the Cox model in each imputed dataset, with the weights and a
robust variance (clustered on matched sets after matching), and pools
the results with Rubin’s rules.
[`tbl_cox_compare()`](https://dinesh-stat.github.io/miclin/reference/tbl_cox_compare.md)
puts several models side by side.

``` r

crude <- mi_cox(imp, Surv(time, event) ~ treated)
adjusted <- mi_cox(imp, Surv(time, event) ~ treated + age + sex + bmi +
                     diabetes + stage + smoking + egfr + crp)
iptw <- mi_cox(w, Surv(time, event) ~ treated)
matched <- mi_cox(mm, Surv(time, event) ~ treated)
iptw
#> 
#> -- Pooled Cox model ------------------------------------------------------------
#> * 5 imputations; weighting (ATE).
#> * Variance: robust (sandwich) standard errors; pooled by Rubin's rules.
#> i Standard errors treat the estimated weights as fixed and ignore the
#>   estimation of the propensity score; use mi_bootstrap() for a variance that
#>   accounts for it.
#> * Proportional hazards: global test p < 0.05 in 0% of imputations.
#> 
#>     term    HR conf.low conf.high p.value     fmi
#>  treated 0.781    0.658     0.927 0.00487 0.00624
```

``` r

tbl_cox_compare(Crude = crude, Adjusted = adjusted,
                `IPTW (ATE)` = iptw, `Matched (ATT)` = matched) |>
  gtsummary::as_kable()
```

| **Group**     | **Characteristic** | **HR** | **95% CI** | **p-value** |
|:--------------|:-------------------|:------:|:----------:|:-----------:|
| Crude         | treated            |  0.83  | 0.70, 0.97 |    0.023    |
| Adjusted      | treated            |  0.74  | 0.62, 0.88 |   \<0.001   |
| IPTW (ATE)    | treated            |  0.78  | 0.66, 0.93 |    0.005    |
| Matched (ATT) | treated            |  0.79  | 0.65, 0.96 |    0.016    |

Any pooled model is also a gtsummary regression table:

``` r

gtsummary::tbl_regression(iptw, show_fmi = TRUE) |> gtsummary::as_kable()
```

| **Characteristic** | **HR** | **95% CI** | **p-value** | **FMI** | **Lambda** |
|:-------------------|:------:|:----------:|:-----------:|:-------:|:----------:|
| treated            |  0.78  | 0.66, 0.93 |    0.005    |  0.01   |    0.00    |

These standard errors treat the weights as known, as the table notes
say.
[`mi_bootstrap()`](https://dinesh-stat.github.io/miclin/reference/mi_bootstrap.md)
refits the model with a variance that also reflects the estimation of
the propensity score: M-estimation (via ‘WeightIt’) for weighting, or a
bootstrap of the matching or weighting and the outcome model in each
imputation. M-estimation needs ‘WeightIt’ 2.2.0 or later; otherwise the
bootstrap is used, with `R` resamples (1000 by default; use at least
that many for reported results):

``` r

iptw_m <- mi_bootstrap(w, Surv(time, event) ~ treated, R = 200, seed = 1)
tidy(iptw_m)
#> # A tibble: 1 x 9
#>   term    estimate std.error statistic    df p.value conf.low conf.high     fmi
#>   <chr>      <dbl>     <dbl>     <dbl> <dbl>   <dbl>    <dbl>     <dbl>   <dbl>
#> 1 treated    0.781    0.0779     -3.17  991. 0.00156    0.670     0.910 0.00546
```

[`mi_model()`](https://dinesh-stat.github.io/miclin/reference/mi_model.md)
fits logistic, linear and Poisson models the same way, and
[`mi_finegray()`](https://dinesh-stat.github.io/miclin/reference/mi_model.md)
a Fine-Gray model for competing risks.

[`tidy()`](https://generics.r-lib.org/reference/tidy.html) and
[`glance()`](https://generics.r-lib.org/reference/glance.html) return
plain data frames, for custom figures or Word tables:

``` r

tidy(iptw)
#> # A tibble: 1 x 9
#>   term    estimate std.error statistic    df p.value conf.low conf.high     fmi
#>   <chr>      <dbl>     <dbl>     <dbl> <dbl>   <dbl>    <dbl>     <dbl>   <dbl>
#> 1 treated    0.781    0.0875     -2.83  568. 0.00487    0.658     0.927 0.00624
glance(iptw)
#> # A tibble: 1 x 9
#>   family     m     n nevent design    estimand method approach variance         
#>   <chr>  <int> <dbl>  <dbl> <chr>     <chr>    <chr>  <chr>    <chr>            
#> 1 cox        5  1000    573 weighting ATE      glm    within   robust (sandwich~
```

[`mi_ph_test()`](https://dinesh-stat.github.io/miclin/reference/mi_ph_test.md)
checks proportional hazards with Schoenfeld residuals in each imputation
and pools the tests with the D2 rule:

``` r

mi_ph_test(adjusted)
#> 
#> -- Proportional hazards test (scaled Schoenfeld residuals) ---------------------
#> * Pooled over 5 imputations with the D2 rule; statistic is F on (df1, df2).
#> * Time transform: km.
#> 
#>      term statistic df1      df2 p.value share_p_below_05
#>   treated    1.0800   1  70500.0  0.2990              0.0
#>       age    3.1100   1 213000.0  0.0778              0.0
#>       sex    0.0932   1  88100.0  0.7600              0.0
#>       bmi    0.0359   1   6210.0  0.8500              0.0
#>  diabetes    1.1900   1  73200.0  0.2750              0.0
#>     stage    1.5300   3   4310.0  0.2050              0.0
#>   smoking    0.3570   2     72.7  0.7010              0.0
#>      egfr    4.3100   1     62.4  0.0420              0.8
#>       crp    1.1200   1     45.0  0.2960              0.2
#>    GLOBAL    1.1200  12     76.6  0.3600              0.0
```

## 6. Survival curves

Weighted Kaplan-Meier curves are estimated in each imputation and pooled
on the complementary log-log scale:

``` r

km <- mi_km(w, Surv(time, event) ~ treated)
tbl_km(km, times = c(1, 3, 5)) |> gtsummary::as_kable()
```

| **Characteristic** | **Time 1** | **Time 3** | **Time 5** | **Median (95% CI)** | **p-value** |
|:---|:--:|:--:|:--:|:--:|:--:|
| treated |  |  |  |  | 0.005 |
| 0 | 85% (81%, 88%) | 61% (56%, 65%) | 44% (40%, 49%) | 4.3 (3.7, 4.8) |  |
| 1 | 91% (88%, 94%) | 69% (65%, 74%) | 52% (47%, 57%) | 5.3 (4.6, 6.1) |  |

[`mi_km_plot()`](https://dinesh-stat.github.io/miclin/reference/mi_km_plot.md)
draws the pooled curves with their confidence bands and the numbers at
risk (sums of weights, averaged over imputations):

``` r

mi_km_plot(km, times = 0:5)
```

![plot of chunk km-curves](causal-survival-km-curves-1.png)

plot of chunk km-curves

The restricted mean survival time up to 5 years needs no proportional
hazards assumption. `tau` must lie within the follow-up of every arm in
every imputation; leave it out to use the largest such value.

``` r

mi_rmst(w, Surv(time, event) ~ treated, tau = 5)
#> 
#> -- Restricted mean survival time up to 5 ---------------------------------------
#> * 5 imputations pooled by Rubin's rules (Barnard-Rubin degrees of freedom);
#>   weighting (ATE).
#> * Differences are against the first group.
#> i Standard errors treat the estimated weights as fixed and ignore the
#>   estimation of the propensity score; use mi_bootstrap() for a variance that
#>   accounts for it.
#> 
#>    term estimate std.error conf.low conf.high p.value
#>  RMST 0     3.42    0.0764    3.270     3.570      NA
#>  RMST 1     3.76    0.0762    3.610     3.910      NA
#>  1 vs 0     0.34    0.1080    0.128     0.552  0.0017
```

Survival differences (or ratios) at fixed times:

``` r

mi_surv_contrast(w, Surv(time, event) ~ treated, times = c(1, 3, 5))
#> 
#> -- Difference in survival ------------------------------------------------------
#> * 5 imputations pooled by Rubin's rules.
#> * Each group is compared with the first.
#> i Standard errors treat the estimated weights as fixed and ignore the
#>   estimation of the propensity score; use mi_bootstrap() for a variance that
#>   accounts for it.
#> 
#>  time   term estimate std.error conf.low conf.high p.value
#>     1 1 vs 0   0.0657    0.0213  0.02380     0.107 0.00212
#>     3 1 vs 0   0.0856    0.0317  0.02330     0.148 0.00709
#>     5 1 vs 0   0.0786    0.0359  0.00809     0.149 0.02890
```

## 7. Sensitivity analyses

Complete-case and multiple-imputation estimates side by side:

``` r

tbl_compare_cc_mi(imp, Surv(time, event) ~ treated + age + sex + bmi +
                    diabetes + stage + smoking + egfr + crp,
                  include = c("treated", "bmi", "egfr")) |>
  gtsummary::as_kable()
```

| **Characteristic** | **HR** | **95% CI** | **p-value** | **HR** | **95% CI** | **p-value** |
|:-------------------|:------:|:----------:|:-----------:|:------:|:----------:|:-----------:|
| treated            |  0.69  | 0.54, 0.88 |    0.003    |  0.74  | 0.62, 0.88 |   \<0.001   |
| bmi                |  1.01  | 0.99, 1.04 |     0.3     |  1.01  | 0.99, 1.03 |     0.3     |
| egfr               |  0.99  | 0.98, 1.00 |    0.002    |  0.99  | 0.99, 1.00 |    0.003    |

If patients with a missing eGFR had systematically lower values than the
imputation model predicts (missing not at random),
[`mi_sensitivity()`](https://dinesh-stat.github.io/miclin/reference/mi_sensitivity.md)
imputes again with the imputed values shifted inside the chained
equations and refits the model; `delta = 0` is exactly the main
analysis. An `analysis` function repeats a whole weighting pipeline
instead.

``` r

sens <- mi_sensitivity(imp, "egfr", delta = c(-20, -10, 0, 10),
                       formula = Surv(time, event) ~ treated + age + sex + bmi +
                         diabetes + stage + smoking + egfr + crp)
sens
#> 
#> -- Delta-adjustment sensitivity analysis ---------------------------------------
#> * Variable "egfr"; delta is added to the imputed values.
#> * 5 imputations; estimates pooled by Rubin's rules.
#> 
#>  delta    term estimate conf.low conf.high  p.value
#>    -20 treated    0.730    0.613     0.869 0.000444
#>    -10 treated    0.739    0.621     0.879 0.000684
#>      0 treated    0.738    0.620     0.878 0.000655
#>     10 treated    0.735    0.618     0.875 0.000542
```

``` r

plot(sens)
```

![plot of chunk
sensitivity-plot](causal-survival-sensitivity-plot-1.png)

plot of chunk sensitivity-plot

The E-value says how strong unmeasured confounding would have to be to
explain away the weighted hazard ratio:

``` r

mi_evalue(iptw)
#> 
#> -- E-value ---------------------------------------------------------------------
#> * HR 0.781 (0.658 to 0.927) (HR converted to the risk ratio scale for a common
#>   outcome).
#> * E-value for the estimate: 1.66; for the confidence limit: 1.29.
#> i An unmeasured confounder associated with both treatment and outcome by a risk
#>   ratio of 1.66 each could explain away the estimate; weaker confounding could
#>   not.
```

Truncating the largest weights at the 99th percentile of each arm, and
the effective sample sizes before and after (`mi_weight(trim = 0.99)`
gives the same weights):

``` r

wt <- mi_trim_weights(w, upper = 0.99)
head(attr(wt, "mi_trim"))
#>   imputation arm lower    upper n_trimmed max_before max_after ess_before
#> 1          1   0    NA 1.894688         6   2.106138  1.894688   507.2770
#> 2          1   1    NA 2.154549         5   2.661623  2.154549   409.4843
#> 3          2   0    NA 1.852609         6   2.216421  1.852609   506.6445
#> 4          2   1    NA 2.037242         5   2.510398  2.037242   412.3627
#> 5          3   0    NA 1.861324         6   2.208745  1.861324   507.3625
#> 6          3   1    NA 2.040636         5   2.585590  2.040636   411.9363
#>   ess_after
#> 1  508.1440
#> 2  411.3228
#> 3  508.3428
#> 4  414.3587
#> 5  508.6081
#> 6  414.0448
```

## 8. Methods text

``` r

mi_report(imp, w, iptw)
#> Missing covariate values were handled by multiple imputation by chained
#> equations (R package mice), creating m = 5 imputed datasets with 10 iterations
#> (seed 2026). Missing data ranged from 11% to 19% per variable. Variables were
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
#> was 0.018 (all below 0.1). The outcome was analysed with a Cox proportional
#> hazards model with the estimated weights, using robust (sandwich) standard
#> errors. Standard errors treat the estimated weights as fixed and ignore the
#> estimation of the propensity score; use mi_bootstrap() for a variance that
#> accounts for it. Estimates from the 5 imputed datasets were combined by Rubin's
#> rules with Barnard-Rubin degrees of freedom (Barnard and Rubin 1999). The
#> estimated HR for treated was 0.78 (95% CI 0.66 to 0.93). Proportional hazards
#> were assessed with Schoenfeld residuals; the global test had p < 0.05 in 0% of
#> imputations.
```
