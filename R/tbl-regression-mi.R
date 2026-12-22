#' Regression tables for models from mi_model()
#'
#' [gtsummary::tbl_regression()] methods for [mi_model()], [mi_cox()] and
#' [mi_finegray()] results. For imputed data the estimates, confidence
#' intervals and p-values are those pooled by Rubin's rules, using the robust
#' or clustered variance of each imputation's fit. The result is a regular
#' `tbl_regression`, so `modify_*()`, `tbl_merge()` and `as_gt()` work.
#' A source note states how the estimates were obtained.
#'
#' @param x An `mi_pooled` or `mi_single` object from [mi_model()].
#' @param exponentiate Show ratios (hazard, subdistribution hazard, odds or
#'   rate ratios). Defaults to `TRUE` for every family but `"linear"`.
#' @param show_fmi For imputed data: add columns with the fraction of missing information
#'   (`fmi`) and the proportion of variance due to missing data (`lambda`).
#' @param ... Passed to [gtsummary::tbl_regression()], for example `label`
#'   or `include`.
#' @return A `tbl_regression` object.
#' @exportS3Method gtsummary::tbl_regression
#' @examples
#' \donttest{
#' imp <- mi_impute(miclin_cohort, treatment = "treated", time = "time",
#'                  event = "event", id = "id", m_rule = "fixed", m = 3,
#'                  seed = 1, check = FALSE)
#' fit <- mi_cox(imp, survival::Surv(time, event) ~ treated + age + stage)
#' gtsummary::tbl_regression(fit, show_fmi = TRUE)
#' }
tbl_regression.mi_pooled <- function(x, exponentiate = x$family != "linear",
                                     show_fmi = FALSE, ...) {
  pooled <- x$pooled
  tidy_pooled <- function(x, exponentiate = FALSE, conf.level = 0.95, ...) {
    s <- summary(pooled, conf.int = TRUE, conf.level = conf.level,
                 exponentiate = exponentiate)
    s <- as.data.frame(s)
    s$term <- as.character(s$term)
    k <- match(s$term, as.character(pooled$pooled$term))
    s$fmi <- pooled$pooled$fmi[k]
    s$lambda <- pooled$pooled$lambda[k]
    dplyr::as_tibble(s)
  }
  tbl <- gtsummary::tbl_regression(x$fits, exponentiate = exponentiate,
                                   tidy_fun = tidy_pooled, ...)
  if (isTRUE(show_fmi)) {
    tbl <- gtsummary::modify_table_body(tbl, function(tb) {
      dplyr::relocate(tb, "fmi", "lambda", .after = dplyr::last_col())
    })
    tbl <- gtsummary::modify_header(tbl, fmi = "**FMI**", lambda = "**Lambda**")
    two <- gtsummary::label_style_number(digits = 2)
    tbl <- gtsummary::modify_fmt_fun(tbl, fmi = two, lambda = two)
    tbl <- gtsummary::modify_footnote_header(
      tbl, footnote = "Fraction of missing information",
      columns = "fmi"
    )
    tbl <- gtsummary::modify_footnote_header(
      tbl, footnote = "Proportion of the variance due to missing data",
      columns = "lambda"
    )
  }
  tbl <- relabel_estimate(tbl, x, exponentiate)
  gtsummary::modify_source_note(tbl, pooled_note(x, exponentiate))
}

#' @rdname tbl_regression.mi_pooled
#' @exportS3Method gtsummary::tbl_regression
tbl_regression.mi_single <- function(x, exponentiate = x$family != "linear", ...) {
  tbl <- gtsummary::tbl_regression(x$fit, exponentiate = exponentiate, ...)
  tbl <- relabel_estimate(tbl, x, exponentiate)
  gtsummary::modify_source_note(tbl, pooled_note(x, exponentiate))
}

relabel_estimate <- function(tbl, x, exponentiate) {
  if (x$family != "finegray") return(tbl)
  label <- if (exponentiate) "**SHR**" else "**log(SHR)**"
  gtsummary::modify_header(tbl, estimate = label)
}

pooled_note <- function(x, exponentiate = TRUE) {
  what <- effect_name(x$family)
  if (!exponentiate && what != "Beta") what <- paste("Log", what)
  if (x$family == "finegray") {
    what <- paste0(what, " (subdistribution hazard ratio, Fine-Gray; cause ", x$cause, ")")
  }
  pooled <- inherits(x, "mi_pooled")
  within <- if (pooled) {
    if (identical(x$approach, "across")) " across imputations" else " within imputations"
  } else {
    ""
  }
  design <- switch(x$design,
                   matching = paste0("matching", within, " (", x$estimand_label %||% x$estimand, ")"),
                   weighting = paste0("weighting", within, " (", x$estimand_label %||% x$estimand, ")"),
                   weights = "user-supplied weights",
                   "no matching or weighting")
  head <- if (pooled && x$m > 1L) {
    paste0(what, " pooled over m = ", x$m, " imputations by Rubin's rules")
  } else if (pooled && !isTRUE(x$imputed)) {
    paste0(what, " from complete data")
  } else if (isTRUE(x$imputed)) {
    paste0(what, " from a single imputation (no between-imputation variance)")
  } else {
    paste0(what, " from complete data")
  }
  paste0(head, "; ", design, "; ", x$variance, ".",
         if (!is.null(x$reference)) paste0(" Each arm of ", x$treatment,
                                           " is compared with the reference arm ",
                                           x$reference, "."),
         fixed_weights_note(x$design, x$m, isTRUE(x$bootstrap)))
}

#' Compare treatment effects across pooled Cox models
#'
#' `tbl_cox_compare()` stacks the treatment rows of several [mi_cox()]
#' results, such as a crude, an adjusted, a weighted and a matched model,
#' into one gtsummary table with one block per model.
#'
#' @param ... `mi_pooled` or `mi_single` objects from [mi_model()], ideally
#'   named (`Crude = fit1, ...`).
#' @param labels Model labels. Defaults to the argument names, or to the
#'   expressions passed.
#' @param include Name of the term to show. Defaults to each model's
#'   treatment (the treatment of [mi_match()] or [mi_weight()], or declared
#'   in [mi_impute()]); give it for other models.
#' @param exponentiate Show ratios? Defaults to `TRUE` except for linear models.
#' @return A `tbl_stack` gtsummary object.
#' @export
#' @examples
#' \donttest{
#' imp <- mi_impute(miclin_cohort, treatment = "treated", time = "time",
#'                  event = "event", id = "id", m_rule = "fixed", m = 3,
#'                  seed = 1, check = FALSE)
#' crude <- mi_cox(imp, survival::Surv(time, event) ~ treated)
#' adjusted <- mi_cox(imp, survival::Surv(time, event) ~ treated + age + stage)
#' tbl_cox_compare(Crude = crude, Adjusted = adjusted)
#' }
tbl_cox_compare <- function(..., labels = NULL, include = NULL,
                            exponentiate = NULL) {
  models <- list(...)
  if (length(models) == 0L) {
    cli::cli_abort("Give at least one model from {.fn mi_cox}.")
  }
  bad <- !vapply(models, inherits, logical(1), what = c("mi_pooled", "mi_single"))
  if (any(bad)) {
    cli::cli_abort("Every model must come from {.fn mi_cox}; argument{?s} {which(bad)} {?is/are} not.")
  }
  if (is.null(labels)) {
    exprs <- vapply(as.list(substitute(list(...)))[-1L],
                    function(e) paste(deparse(e), collapse = ""), character(1))
    nms <- names(models) %||% rep("", length(models))
    labels <- ifelse(nzchar(nms), nms, exprs)
  }
  if (length(labels) != length(models)) {
    cli::cli_abort("{.arg labels} must have one label per model.")
  }
  tbls <- lapply(models, function(fit) {
    term <- include %||% fit$treatment
    if (is.null(term) || anyNA(term)) {
      cli::cli_abort(c("Give {.arg include}: a model has no stored treatment.",
                       "i" = "Model terms: {.val {all.vars(fit$formula[[3]])}}."))
    }
    expo <- exponentiate %||% (fit$family != "linear")
    gtsummary::tbl_regression(fit, exponentiate = expo,
                              include = dplyr::all_of(term))
  })
  out <- gtsummary::tbl_stack(tbls, group_header = labels, quiet = TRUE)
  out
}
