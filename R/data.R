#' Synthetic clinical cohort with missing covariates
#'
#' A simulated observational cohort of 1000 patients with a binary
#' treatment, a time-to-event outcome and covariates missing at random.
#' Treatment depends on age, stage and diabetes, so crude comparisons are
#' confounded. The true conditional hazard ratio for treatment is 0.7.
#' The script that creates it is in `data-raw/miclin_cohort.R`.
#'
#' @format A data frame with 1000 rows and 12 columns:
#' \describe{
#'   \item{id}{Patient identifier.}
#'   \item{age}{Age in years.}
#'   \item{sex}{Factor: Female, Male.}
#'   \item{bmi}{Body mass index, kg/m^2. About 11% missing.}
#'   \item{diabetes}{Factor: No, Yes.}
#'   \item{stage}{Ordered factor: I < II < III < IV.}
#'   \item{smoking}{Factor: Never, Former, Current. About 16% missing.}
#'   \item{egfr}{Estimated GFR, mL/min/1.73 m^2. About 15% missing.}
#'   \item{crp}{C-reactive protein, mg/L, right-skewed. About 19% missing.}
#'   \item{treated}{Treatment indicator, 0/1.}
#'   \item{time}{Follow-up time in years.}
#'   \item{event}{Event indicator, 0/1.}
#' }
#' @source Simulated.
"miclin_cohort"
