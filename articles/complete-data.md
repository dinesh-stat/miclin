# Matching and weighting without imputation

Every verb in miclin also takes a plain data frame. With complete data
the results are those of ‘MatchIt’, ‘WeightIt’, ‘cobalt’ and ‘survival’
and no pooling is involved. This vignette uses the complete cases of
`miclin_cohort` for illustration only: with this much missing data a
complete-case analysis is not recommended (see
[`vignette("causal-survival")`](https://dinesh-stat.github.io/miclin/articles/causal-survival.md)).

``` r

library(miclin)
library(survival)
cc <- miclin_cohort[complete.cases(miclin_cohort), ]
nrow(cc)
#> [1] 513
ps <- treated ~ age + sex + bmi + diabetes + stage + smoking + egfr + crp
```

## Choose a method

``` r

rec <- ps_recommend(cc, ps, methods = c("glm", "ebal"))
rec
#> 
#> ── Propensity score method comparison ──────────────────────────────────────────
#> • Estimand ATE; ranked by max |SMD|.
#> ✔ Recommended: weighting: ebal.
#> ℹ Best balance (max |SMD| = 0.000) among methods keeping at least 50% of the
#>   sample (94% kept); all covariates have |SMD| < 0.1.
#> 
#>  rank      type method max_smd mean_smd max_ks     ess ess_share   ok error
#>     1 weighting   ebal   0.000    0.000  0.069 480.894     0.937 TRUE  <NA>
#>     2 weighting    glm   0.013    0.005  0.069 481.306     0.938 TRUE  <NA>
tbl_ps_recommend(rec) |> gtsummary::as_kable()
```

| **Method** | **Rank** | **Max \|SMD\|** | **Mean \|SMD\|** | **Max KS** | **ESS** | **Share kept** | **Note** |
|:---|:--:|:--:|:--:|:--:|:--:|:--:|:--:|
| ebal (weighting) | 1 | 0.000 | 0.000 | 0.069 | 481 | 94% | Recommended |
| glm (weighting) | 2 | 0.013 | 0.005 | 0.069 | 481 | 94% |  |

`type = "matching"` or `"both"` compares matching methods too.

## Weight and match

``` r

w <- mi_weight(cc, ps)           # stabilized IPTW, ATE
o <- mi_weight(cc, ps, estimand = "ATO")   # overlap weights
mm <- mi_match(cc, ps, caliper = 0.2)      # 1:1 nearest neighbour, ATT
mi_ess(w)
#>   imputation arm   n n_kept      ess
#> 1          1   0 285    285 270.4721
#> 2          1   1 228    228 210.8339
```

## Balance and Table 1

``` r

tbl_balance(mi_balance(w)) |> gtsummary::as_kable()
```

| **Covariate** | **SMD before** | **SMD after** | **Variance ratio after** | **Balanced** |
|:---|:--:|:--:|:--:|:--:|
| age | -0.173 | -0.013 | 0.99 | Yes |
| sex_Male | 0.012 | -0.009 |  | Yes |
| bmi | 0.014 | 0.010 | 1.16 | Yes |
| diabetes_Yes | -0.131 | -0.008 |  | Yes |
| stage_I | -0.283 | -0.003 |  | Yes |
| stage_II | -0.154 | 0.002 |  | Yes |
| stage_III | 0.293 | -0.002 |  | Yes |
| stage_IV | 0.195 | 0.004 |  | Yes |
| smoking_Never | 0.014 | 0.000 |  | Yes |
| smoking_Former | 0.105 | 0.001 |  | Yes |
| smoking_Current | -0.143 | -0.001 |  | Yes |
| egfr | 0.007 | -0.004 | 0.95 | Yes |
| crp | 0.064 | -0.004 | 0.97 | Yes |

``` r

mi_ps_plot(w)
```

![](complete-data_files/figure-html/unnamed-chunk-6-1.png)

``` r

mi_love_plot(w)
```

![](complete-data_files/figure-html/unnamed-chunk-6-2.png)

``` r

tbl_summary_mi(w, by = "treated", include = c("age", "stage", "diabetes", "crp"),
               show = "both") |>
  add_smd_mi() |>
  gtsummary::as_kable()
```

| **Characteristic** | **0** N = 285 | **1** N = 228 | **SMD** | **0** N = 285 | **1** N = 228 | **SMD** |
|:---|:--:|:--:|:--:|:--:|:--:|:--:|
| age | 65 (59, 72) | 64 (58, 71) | -0.173 | 65 (58, 72) | 65 (59, 71) | -0.013 |
| stage |  |  |  |  |  |  |
| I | 107 (38%) | 56 (25%) | -0.283 | 91 (32%) | 72 (32%) | -0.003 |
| II | 87 (31%) | 54 (24%) | -0.154 | 79 (28%) | 63 (28%) | 0.002 |
| III | 52 (18%) | 70 (31%) | 0.293 | 67 (24%) | 54 (24%) | -0.002 |
| IV | 39 (14%) | 48 (21%) | 0.195 | 48 (17%) | 39 (17%) | 0.004 |
| diabetes | 65 (23%) | 40 (18%) | -0.131 | 57 (20%) | 45 (20%) | -0.008 |
| crp | 4.3 (2.4, 6.8) | 4.0 (2.4, 7.6) | 0.064 | 4.3 (2.5, 6.9) | 3.7 (2.2, 6.9) | -0.004 |

Without matching or weighting,
[`tbl_summary_mi()`](https://dinesh-stat.github.io/miclin/reference/tbl_summary_mi.md)
on a data frame is
[`gtsummary::tbl_summary()`](https://www.danieldsjoberg.com/gtsummary/reference/tbl_summary.html),
and
[`gtsummary::add_p()`](https://www.danieldsjoberg.com/gtsummary/reference/add_p.html)
works on it:

``` r

tbl_summary_mi(cc, by = "treated", include = c("age", "stage")) |>
  gtsummary::add_p() |>
  gtsummary::as_kable()
```

| **Characteristic** | **0** N = 285 | **1** N = 228 | **p-value** |
|:-------------------|:-------------:|:-------------:|:-----------:|
| age                |  65 (59, 72)  |  64 (58, 71)  |    0.11     |
| stage              |               |               |   \<0.001   |
| I                  |   107 (38%)   |   56 (25%)    |             |
| II                 |   87 (31%)    |   54 (24%)    |             |
| III                |   52 (18%)    |   70 (31%)    |             |
| IV                 |   39 (14%)    |   48 (21%)    |             |

## Kaplan-Meier curves

``` r

km <- mi_km(w, Surv(time, event) ~ treated)
tbl_km(km, times = c(1, 3, 5)) |> gtsummary::as_kable()
```

| **Characteristic** | **Time 1** | **Time 3** | **Time 5** | **Median (95% CI)** | **p-value** |
|:---|:--:|:--:|:--:|:--:|:--:|
| treated |  |  |  |  | 0.012 |
| 0 | 84% (79%, 88%) | 62% (56%, 68%) | 47% (40%, 53%) | 4.5 (3.8, 5.3) |  |
| 1 | 92% (88%, 95%) | 72% (66%, 78%) | 54% (46%, 61%) | 5.4 (4.6, 6.3) |  |

``` r

mi_plot_curve(km)
```

![](complete-data_files/figure-html/unnamed-chunk-10-1.png)

## Cox models

``` r

tbl_cox_compare(
  Crude = mi_cox(cc, Surv(time, event) ~ treated),
  `IPTW (ATE)` = mi_cox(w, Surv(time, event) ~ treated),
  `Overlap (ATO)` = mi_cox(o, Surv(time, event) ~ treated),
  `Matched (ATT)` = mi_cox(mm, Surv(time, event) ~ treated)
) |>
  gtsummary::as_kable()
```

| **Group**     | **Characteristic** | **HR** | **95% CI** | **p-value** |
|:--------------|:-------------------|:------:|:----------:|:-----------:|
| Crude         | treated            |  0.82  | 0.65, 1.03 |    0.083    |
| IPTW (ATE)    | treated            |  0.74  | 0.58, 0.94 |    0.013    |
| Overlap (ATO) | treated            |  0.74  | 0.59, 0.94 |    0.014    |
| Matched (ATT) | treated            |  0.78  | 0.61, 1.00 |    0.050    |

## Competing risks

`miclin_cohort` has a single event type. To illustrate, split the events
into a relapse and a competing death at random:

``` r

set.seed(1)
cc$status <- factor(
  ifelse(cc$event == 1, ifelse(runif(nrow(cc)) < 0.3, "death", "relapse"), "censor"),
  levels = c("censor", "relapse", "death")
)
w2 <- mi_weight(cc, ps)
ci <- mi_cif(w2, Surv(time, status) ~ treated, cause = "relapse")
tbl_cif(ci, times = c(1, 3, 5)) |> gtsummary::as_kable()
```

| **Characteristic** |    **Time 1**     |   **Time 3**   |   **Time 5**   |
|:-------------------|:-----------------:|:--------------:|:--------------:|
| treated            |                   |                |                |
| 0                  |  11% (7.9%, 16%)  | 27% (22%, 32%) | 37% (31%, 43%) |
| 1                  | 3.9% (1.9%, 7.8%) | 19% (14%, 24%) | 33% (26%, 40%) |

``` r

fg <- mi_finegray(w2, Surv(time, status) ~ treated, cause = "relapse")
fg
#> 
#> ── Fine-Gray model ─────────────────────────────────────────────────────────────
#> • Complete data; weighting (ATE).
#> • Variance: robust (sandwich) standard errors.
#> ℹ Standard errors treat the estimated weights as fixed and ignore the
#>   estimation of the propensity score; use mi_bootstrap() for a variance that
#>   accounts for it.
#> 
#>     term  SHR conf.low conf.high p.value
#>  treated 0.74    0.556     0.984  0.0381
```

``` r

gtsummary::tbl_regression(fg) |> gtsummary::as_kable()
```

| **Characteristic** | **SHR** | **95% CI** | **p-value** |
|:-------------------|:-------:|:----------:|:-----------:|
| treated            |  0.74   | 0.56, 0.98 |    0.038    |

## Other weights

Censoring, selection and missingness weights can be multiplied with the
treatment weights:

``` r

cc$w_cens <- ipcw_weights(cc, "time", "event", times = 5)
summary(combine_weights(w$weights, cc$w_cens)[cc$w_cens > 0])
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.6776  0.9414  1.1879  1.2599  1.4870  2.6417
```
