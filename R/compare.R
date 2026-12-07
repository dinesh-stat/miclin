#' Compare complete-case and multiple-imputation estimates
#'
#' `tbl_compare_cc_mi()` fits the same model to the complete cases and to
#' the imputed data and shows the two sets of estimates side by side, the
#' supplementary table journals often request when multiple imputation is
#' used. Each column header gives the number of patients the analysis used.
#'
#' The complete cases are the patients with no missing value in the
#' variables of `formula` (and, after matching or weighting, of the
#' propensity score formula). When `x` comes from [mi_match()] or
#' [mi_weight()], the matching or weighting is repeated on the complete cases
#' with the same method, estimand, ratio, caliper, replacement,
#' stabilization, trimming and restriction (other arguments passed to the
#' original call are not stored and so not repeated).
#'
#' @param x A `mids` or `mi_mids` object, or a result of [mi_match()] or
#'   [mi_weight()] on imputed data.
#' @param formula Outcome model formula, as in [mi_model()].
#' @param family Model family, as in [mi_model()].
#' @param cause For `"finegray"`: the event of interest.
#' @param include Terms to show, passed to [gtsummary::tbl_regression()];
#'   `NULL` shows all.
#' @param exponentiate Show ratios? Defaults to `TRUE` except for linear
#'   models.
#' @param ... Passed to [mi_model()].
#' @return A `tbl_merge` gtsummary object with the extra class
#'   `"tbl_compare_cc_mi"`; the two fits are in its element `fits`.
#' @export
#' @examples
#' \donttest{
#' imp <- mi_impute(miclin_cohort, treatment = "treated", time = "time",
#'                  event = "event", id = "id", m_rule = "fixed", m = 3,
#'                  seed = 1, check = FALSE)
#' tbl_compare_cc_mi(imp, survival::Surv(time, event) ~ treated + age + bmi)
#' }
tbl_compare_cc_mi <- function(x, formula, family = "cox", cause = NULL,
                              include = NULL,
                              exponentiate = family != "linear", ...) {
  causal <- is_mi_causal(x)
  if (!causal && !mice::is.mids(x)) {
    cli::cli_abort(
      "{.arg x} must be imputed data ({.cls mids}) or come from {.fn mi_match} or {.fn mi_weight} on imputed data."
    )
  }
  base <- if (causal) x$object else x
  data <- base$data
  info <- if (causal) causal_info(x) else NULL
  vars <- all.vars(formula)
  if (causal) vars <- c(vars, all.vars(info$formula))
  vars <- intersect(unique(vars), names(data))
  cc <- data[stats::complete.cases(data[vars]), , drop = FALSE]
  if (nrow(cc) == 0L) cli::cli_abort("No complete cases for the variables of the model.")
  cc_x <- if (!causal) {
    cc
  } else if (info$type == "weighting") {
    mi_weight(cc, info$formula, method = info$method, estimand = info$estimand,
              stabilize = info$stabilize, trim = info$trim, restrict = info$restrict)
  } else {
    mi_match(cc, info$formula, method = info$method, estimand = info$estimand,
             ratio = info$ratio %||% 1, caliper = info$caliper,
             replace = isTRUE(info$replace))
  }
  fit_cc <- mi_model(cc_x, formula, family = family, cause = cause, ...)
  fit_mi <- mi_model(x, formula, family = family, cause = cause, ...)
  tab <- function(fit) {
    args <- list(fit, exponentiate = exponentiate)
    if (!is.null(include)) args$include <- include
    do.call(gtsummary::tbl_regression, args)
  }
  n_fmt <- function(n) format(round(n), big.mark = ",")
  spanners <- c(
    paste0("**Complete cases** (n = ", n_fmt(fit_cc$n), ")"),
    paste0("**Multiple imputation** (m = ", fit_mi$m, ", n = ", n_fmt(fit_mi$n), ")")
  )
  out <- gtsummary::tbl_merge(list(tab(fit_cc), tab(fit_mi)), tab_spanner = spanners)
  out$table_styling$source_note <- out$table_styling$source_note[0, ]
  design <- if (causal) paste0(" after ", info$type, " (", info$estimand, ")") else ""
  out <- gtsummary::modify_source_note(out, paste0(
    "Same model", design, " fitted to the ", n_fmt(fit_cc$n),
    " complete cases and to the imputed data; imputed estimates pooled by Rubin's rules. ",
    "Complete cases have no missing value in the model",
    if (causal) " or propensity score" else "", " variables."
  ))
  out$fits <- list(complete_cases = fit_cc, imputed = fit_mi)
  class(out) <- unique(c("tbl_compare_cc_mi", class(out)))
  out
}
