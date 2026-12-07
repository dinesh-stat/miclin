#' Rules for the number of imputations
#'
#' `m_rule_white()` applies the rule of thumb from White, Royston and Wood
#' (2011): use at least as many imputations as the percentage of incomplete
#' cases. `m_rule_von_hippel()` applies von Hippel's (2020) two-stage rule:
#' from a pilot estimate of the fraction of missing information (FMI), choose
#' `m` so that the standard error would vary by no more than `target_cv`
#' (as a coefficient of variation) if the imputation were repeated.
#'
#' Both results are bounded by `m_min` and `m_max`.
#'
#' @param frac_incomplete Share of rows with at least one missing value,
#'   between 0 and 1.
#' @param fmi Largest fraction of missing information across the terms of
#'   interest, from a pilot imputation.
#' @param pilot_m Number of imputations used in the pilot.
#' @param target_cv Largest acceptable coefficient of variation of the
#'   standard error across repeated imputations.
#' @param conservative If `TRUE` (the default), use the upper bound of a 95%
#'   confidence interval for the FMI, as von Hippel recommends.
#' @param m_min,m_max Bounds on the result.
#'
#' @return A single integer.
#' @references
#' White IR, Royston P, Wood AM (2011). Multiple imputation using chained
#' equations: issues and guidance for practice. *Statistics in Medicine*,
#' 30(4), 377-399.
#'
#' von Hippel PT (2020). How many imputations do you need? A two-stage
#' calculation using a quadratic rule. *Sociological Methods & Research*,
#' 49(3), 699-718.
#' @export
#' @examples
#' m_rule_white(0.3)
#' m_rule_von_hippel(fmi = 0.2, pilot_m = 20)
m_rule_white <- function(frac_incomplete, m_min = 5L, m_max = 100L) {
  check_fraction(frac_incomplete, "frac_incomplete")
  clamp(ceiling(100 * frac_incomplete), m_min, m_max)
}

#' @rdname m_rule_white
#' @export
m_rule_von_hippel <- function(fmi, pilot_m, target_cv = 0.05,
                              conservative = TRUE,
                              m_min = 5L, m_max = 100L) {
  check_fraction(fmi, "fmi")
  check_count(pilot_m, "pilot_m", min = 2L)
  if (!is.numeric(target_cv) || length(target_cv) != 1L || target_cv <= 0) {
    cli::cli_abort("{.arg target_cv} must be a single positive number.")
  }
  f <- if (conservative) fmi_upper(fmi, pilot_m) else fmi
  clamp(ceiling(1 + 0.5 * (f / target_cv)^2), m_min, m_max)
}

# Upper bound of a 95% CI for the FMI on the logit scale (von Hippel 2020).
fmi_upper <- function(fmi, pilot_m) {
  fmi <- min(max(fmi, 1e-6), 1 - 1e-6)
  plogis(qlogis(fmi) + stats::qnorm(0.975) * sqrt(2 / pilot_m))
}

clamp <- function(x, lo, hi) as.integer(min(max(x, lo), hi))

check_fraction <- function(x, arg, call = rlang::caller_env()) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || x < 0 || x > 1) {
    cli::cli_abort(
      "{.arg {arg}} must be a single number between 0 and 1.",
      call = call
    )
  }
  invisible(x)
}
