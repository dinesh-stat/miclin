# E-values for unmeasured confounding

`mi_evalue()` computes the E-value of VanderWeele and Ding (2017): the
minimum strength of association, on the risk ratio scale, that an
unmeasured confounder would need to have with both the treatment and the
outcome, conditional on the measured covariates, to fully explain away
the observed association. It is given for the point estimate and for the
confidence limit closest to the null (1 when the interval includes the
null).

## Usage

``` r
mi_evalue(
  x,
  conf.low = NULL,
  conf.high = NULL,
  type = NULL,
  rare = FALSE,
  term = NULL,
  true = 1,
  ...
)
```

## Arguments

- x:

  An `mi_pooled` or `mi_single` model (Cox, Fine-Gray, logistic or
  Poisson), or a ratio estimate.

- conf.low, conf.high:

  For a numeric `x`: its confidence limits.

- type:

  `"HR"`, `"OR"` or `"RR"`. Taken from the model family when `x` is a
  model.

- rare:

  Is the outcome rare? Matters for hazard and odds ratios.

- term:

  For a model: the coefficient. Defaults to the treatment.

- true:

  The ratio to test against; 1 for no effect.

- ...:

  Not used.

## Value

An object of class `"mi_evalue"`: a data frame with `type`, `estimate`,
`conf.low`, `conf.high`, `rr` (the estimate on the risk ratio scale),
`evalue_estimate` and `evalue_ci`.

## Details

For a risk ratio \\RR \> 1\\, \\E = RR + \sqrt{RR (RR - 1)}\\; ratios
below 1 are inverted first. Odds and hazard ratios are converted to the
risk ratio scale first:

- rare outcome (`rare = TRUE`, under about 15% by the end of follow-up):
  used as they are;

- common outcome: \\RR \approx \sqrt{OR}\\ and \\RR \approx (1 -
  0.5^{\sqrt{HR}}) / (1 - 0.5^{\sqrt{1/HR}})\\.

## References

VanderWeele TJ, Ding P (2017). Sensitivity analysis in observational
research: introducing the E-value. *Annals of Internal Medicine* 167,
268-274. [doi:10.7326/M16-2607](https://doi.org/10.7326/M16-2607)

## Examples

``` r
mi_evalue(3.9, 1.8, 8.7, type = "RR")
#> 
#> ── E-value ─────────────────────────────────────────────────────────────────────
#> • RR 3.9 (1.8 to 8.7).
#> • E-value for the estimate: 7.26; for the confidence limit: 3.00.
#> ℹ An unmeasured confounder associated with both treatment and outcome by a risk
#>   ratio of 7.26 each could explain away the estimate; weaker confounding could
#>   not.
mi_evalue(0.70, 0.55, 0.89, type = "HR")
#> 
#> ── E-value ─────────────────────────────────────────────────────────────────────
#> • HR 0.7 (0.55 to 0.89) (HR converted to the risk ratio scale for a common
#>   outcome).
#> • E-value for the estimate: 1.88; for the confidence limit: 1.39.
#> ℹ An unmeasured confounder associated with both treatment and outcome by a risk
#>   ratio of 1.88 each could explain away the estimate; weaker confounding could
#>   not.
cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
w <- mi_weight(cc, treated ~ age + sex + diabetes + stage)
mi_evalue(mi_cox(w, survival::Surv(time, event) ~ treated))
#> 
#> ── E-value ─────────────────────────────────────────────────────────────────────
#> • HR 0.739 (0.583 to 0.938) (HR converted to the risk ratio scale for a common
#>   outcome).
#> • E-value for the estimate: 1.77; for the confidence limit: 1.26.
#> ℹ An unmeasured confounder associated with both treatment and outcome by a risk
#>   ratio of 1.77 each could explain away the estimate; weaker confounding could
#>   not.
```
