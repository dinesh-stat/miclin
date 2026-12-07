# Inverse probability weights for missingness, selection and censoring

Helpers for the other common inverse probability weights. Each returns a
numeric vector with one weight per row of `data` (zero for rows that do
not contribute), which can be passed to
[`mi_model()`](https://dinesh-stat.github.io/miclin/reference/mi_model.md)
through its `weights` argument, or multiplied with treatment weights by
[`combine_weights()`](https://dinesh-stat.github.io/miclin/reference/combine_weights.md).

## Usage

``` r
ipmw_weights(data, formula, complete = NULL, stabilize = TRUE)

ipsw_weights(
  data,
  formula,
  selection,
  target = c("population", "all"),
  stabilize = FALSE
)

ipcw_weights(data, time, event, formula = ~1, times, method = c("km", "cox"))
```

## Arguments

- data:

  A data frame.

- formula:

  A one-sided formula `~ predictors` for the model of missingness,
  selection or censoring. The predictors must be fully observed.

- complete:

  For `ipmw_weights()`: the name of a logical or 0/1 column that marks
  the complete cases, or `NULL` to use
  [`stats::complete.cases()`](https://rdrr.io/r/stats/complete.cases.html)
  over all columns.

- stabilize:

  Multiply the weights by the marginal probability, so they average
  about 1 over the contributing rows.

- selection:

  For `ipsw_weights()`: name of the 0/1 column that is 1 for members of
  the analysed sample.

- target:

  For `ipsw_weights()`: `"population"` or `"all"`.

- time, event:

  For `ipcw_weights()`: names of the follow-up time and 0/1 event
  columns.

- times:

  For `ipcw_weights()`: one or more horizons.

- method:

  For `ipcw_weights()`: `"km"` or `"cox"`.

## Value

`ipmw_weights()` and `ipsw_weights()`: a numeric vector.
`ipcw_weights()`: a numeric vector for one horizon, or a matrix with one
column per horizon.

## Details

- `ipmw_weights()`: inverse probability of **missingness** weights for a
  complete-case analysis. A logistic model of being a complete case on
  fully observed predictors gives \\p_i\\; complete cases get \\1 /
  p_i\\ (times the share of complete cases when stabilized) and
  incomplete cases get 0.

- `ipsw_weights()`: inverse probability of **selection** (sampling)
  weights. `data` stacks the analysed sample (`selection` = 1) and the
  target population (`selection` = 0). With `target = "population"`
  sample members get the odds \\(1 - p_i) / p_i\\, which transports
  results to the target rows; with `target = "all"` they get \\1 /
  p_i\\, which generalises to sample and target together. Rows not in
  the sample get 0.

- `ipcw_weights()`: inverse probability of **censoring** weights at
  fixed horizons. For a horizon \\t\\, a patient with an event at \\T_i
  \le t\\ gets \\1 / G(T_i^-)\\, a patient still followed at \\t\\
  (\\T_i \> t\\) gets \\1 / G(t)\\, and a patient censored at or before
  \\t\\ gets 0. \\G\\ is the probability of remaining uncensored,
  estimated by Kaplan-Meier (`method = "km"`, no covariates) or by a Cox
  model of censoring on the covariates in `formula` (`method = "cox"`).
  These weights give unbiased estimates for binary "event by \\t\\"
  outcomes, for example with
  `mi_model(..., family = "logistic", weights = ...)`. Time-varying
  weights for whole survival curves are not implemented.

## Examples

``` r
d <- miclin_cohort
d$w_miss <- ipmw_weights(d, ~ age + sex + stage + treated)
summary(d$w_miss[d$w_miss > 0])
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.8237  0.9144  0.9855  0.9995  1.0527  1.3534 

d$w_cens <- ipcw_weights(d, "time", "event", times = 3)
d$event3 <- as.integer(d$event == 1 & d$time <= 3)
w <- combine_weights(d$w_miss, d$w_cens)
summary(w[w > 0])
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.8415  0.9777  1.0632  1.0792  1.1544  1.5060 
```
