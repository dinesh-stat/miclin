# Synthetic clinical cohort with missing covariates

A simulated observational cohort of 1000 patients with a binary
treatment, a time-to-event outcome and covariates missing at random.
Treatment depends on age, stage and diabetes, so crude comparisons are
confounded. The true conditional hazard ratio for treatment is 0.7. The
script that creates it is in `data-raw/miclin_cohort.R`.

## Usage

``` r
miclin_cohort
```

## Format

A data frame with 1000 rows and 12 columns:

- id:

  Patient identifier.

- age:

  Age in years.

- sex:

  Factor: Female, Male.

- bmi:

  Body mass index, kg/m^2. About 11% missing.

- diabetes:

  Factor: No, Yes.

- stage:

  Ordered factor: I \< II \< III \< IV.

- smoking:

  Factor: Never, Former, Current. About 16% missing.

- egfr:

  Estimated GFR, mL/min/1.73 m^2. About 15% missing.

- crp:

  C-reactive protein, mg/L, right-skewed. About 19% missing.

- treated:

  Treatment indicator, 0/1.

- time:

  Follow-up time in years.

- event:

  Event indicator, 0/1.

## Source

Simulated.
