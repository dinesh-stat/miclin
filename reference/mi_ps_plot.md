# Plot propensity score overlap

`mi_ps_plot()` shows the distribution of the propensity score in each
treatment group, before adjustment (unweighted) and after matching or
weighting (weighted by the matching or weighting weights). Good overlap
and similar weighted distributions are a check that the adjusted groups
are comparable.

## Usage

``` r
mi_ps_plot(
  x,
  type = c("density", "mirror", "histogram"),
  which = c("both", "unadjusted", "adjusted"),
  imputations = c("pooled", "facet"),
  restrict = TRUE,
  bins = 30,
  formula = NULL,
  ...
)
```

## Arguments

- x:

  A result of
  [`mi_weight()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md)
  or
  [`mi_match()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md)
  (imputed or complete data). Alternatively a data frame or `mids`
  object together with `formula`, to show the overlap before any
  adjustment.

- type:

  `"density"` (overlaid weighted densities), `"mirror"` (back-to-back
  histograms, treated above and control below the axis) or `"histogram"`
  (overlaid histograms).

- which:

  Show the distributions `"both"` before and after adjustment, only
  `"unadjusted"` or only `"adjusted"`.

- imputations:

  For imputed data: `"pooled"` or `"facet"`.

- restrict:

  If the weights were restricted to a propensity score range (`restrict`
  in
  [`mi_weight()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md)),
  shade the excluded regions and draw dashed lines at the bounds.

- bins:

  Number of histogram bins.

- formula:

  For a data frame or `mids` object: `treatment ~ covariates` for a
  logistic propensity score model.

- ...:

  Not used.

## Value

A ggplot object; add layers or themes as usual.

## Details

For imputed data, `imputations = "pooled"` stacks all imputations, with
each patient's weight divided by `m` so that the total weight is the
number of patients; `imputations = "facet"` draws one row of panels per
imputation (at most the first 6).

For the ATT the treated group is the target population: weighting or
matching moves the control distribution towards the treated one, which
itself stays unchanged. For the ATE both groups move towards the whole
sample, and for overlap weights (ATO) both towards the region of
overlap.

The propensity score is taken from the object (`ps` for weighting,
`distance` for matching). Methods that do not estimate one, such as
entropy balancing, get a logistic regression propensity score from the
same formula, for display only.

## Examples

``` r
cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
w <- mi_weight(cc, treated ~ age + sex + diabetes + stage)
if (requireNamespace("ggplot2", quietly = TRUE)) {
  mi_ps_plot(w)
  mi_ps_plot(w, type = "mirror")
  mi_ps_plot(cc, formula = treated ~ age + sex + diabetes + stage)
}
```
