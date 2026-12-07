#' Recommend an imputation plan
#'
#' `mi_recommend()` proposes everything [mi_impute()] needs: the number of
#' imputations `m`, a mice method for each variable, a predictor matrix and
#' the number of iterations, and records the reason for each choice. Print
#' the result to review it; change any element before imputing.
#'
#' @section Number of imputations:
#' * `"von_hippel"` (default): runs a quick pilot imputation with `pilot_m`
#'   imputations, fits the analysis model (a Cox model of `time` and `event`
#'   on `treatment` and the covariates, or a linear or logistic model of
#'   `outcome`), and applies [m_rule_von_hippel()] to the largest fraction of
#'   missing information. Without an outcome it falls back to `"white"`.
#' * `"white"`: [m_rule_white()], 100 times the share of incomplete rows.
#' * `"fixed"`: uses `m` as given.
#'
#' Run time and memory grow about linearly with `m` (and with `maxit` and
#' the number of rows), and every later analysis (matching, weighting,
#' models, tables) is repeated `m` times, so a large `m` (say over 50) on a
#' large cohort can take long. `print()` and [mi_impute()] state the `m`
#' chosen and why, and, after a pilot run, a rough run-time estimate.
#'
#' @section Methods:
#' Each incomplete variable gets `pmm` (continuous, counts and 0/1 numbers),
#' `logreg` (binary factors), `polyreg` (unordered factors), or `polr`
#' (ordered factors). Categorical variables with a level of under 10 cases,
#' and all variables when there are more than n/10 candidate predictors, get
#' `cart`. Complete variables, dates, `time`, `event` and `treatment` are not
#' imputed. `method_overrides` wins over every rule.
#'
#' @section Predictor matrix:
#' The imputation model should contain every variable of the analysis model
#' (it should be *congenial* with it), or the imputations can bias the
#' analysis towards the null. By default (`predictors = "auto"`) every
#' variable that is not excluded therefore predicts every other, as long as
#' there are at most 25 candidate predictors (factors counted by their
#' dummy columns). With more, or with `predictors = "quickpred"`, the matrix
#' starts from [mice::quickpred()] instead, which keeps only predictors
#' correlated with the variable or with its missingness. `predictors =
#' "all"` forces the full matrix.
#'
#' Whatever the choice, `treatment`, `event`, `outcome`, `covariates`,
#' `auxiliary` and the Nelson-Aalen cumulative hazard (the helper column
#' `.nelson_aalen`) always predict every imputed variable, as White and
#' Royston (2009) recommend for survival analyses. Name the covariates of
#' the analysis or propensity score model in `covariates` so they are never
#' dropped. `time` itself, `id`, `exclude` and date columns are never used
#' as predictors, but stay in the imputed data.
#'
#' With competing risks (an `event` with more than two values, or a
#' `competing` indicator), the single all-cause hazard is replaced by a
#' cause-specific Nelson-Aalen cumulative hazard (`.nelson_aalen_<cause>`)
#' and an indicator (`.event_<cause>`) for each cause, all used as
#' predictors, following Bartlett and Taylor (2016); the multi-cause
#' `event` column itself is then not a predictor.
#'
#' @param data A data frame.
#' @param treatment Name of the treatment column. Must be complete.
#' @param time,event Names of the follow-up time and event indicator for a
#'   survival outcome. Must be complete. `event` is 0/1, or, for competing
#'   risks, 0 = censored and 1, 2, ... for the causes (or a factor whose
#'   first level is censoring).
#' @param competing Optional name of a complete 0/1 indicator of a competing
#'   event, for a 0/1 `event`. See the section *Predictor matrix*.
#' @param outcome Name of a non-survival outcome column (numeric or binary).
#' @param auxiliary Names of extra columns used only as predictors.
#' @param covariates Names of the covariates of the analysis (outcome or
#'   propensity score) model. They are always used as predictors of every
#'   imputed variable, so the imputation model stays congenial with the
#'   analysis.
#' @param predictors How to build the predictor matrix: `"auto"` (the
#'   default; all variables when there are at most 25 candidate predictors,
#'   otherwise [mice::quickpred()]), `"all"` or `"quickpred"`. See the
#'   section *Predictor matrix*.
#' @param exclude Names of columns that are neither imputed nor used as
#'   predictors (for example dates or free text). They stay in the data.
#' @param id Name of an identifier column. It stays in the data but is
#'   neither imputed nor used as a predictor.
#' @param m_rule One of `"von_hippel"`, `"white"` or `"fixed"`.
#' @param m Number of imputations when `m_rule = "fixed"`.
#' @param target_cv Target coefficient of variation for the von Hippel rule.
#' @param m_min,m_max Bounds on `m`.
#' @param method_overrides Named character vector of mice methods, for
#'   example `c(bmi = "norm", egfr = "~ I(...)")`.
#' @param mincor,minpuc Passed to [mice::quickpred()] when it is used.
#' @param pilot_m Number of imputations in the von Hippel pilot run.
#' @param seed Seed for the pilot run.
#'
#' @return An object of class `mi_plan`, a list with `m`, `method`,
#'   `predictorMatrix`, `maxit`, `reasons` (a data frame with the variable,
#'   type, percent missing, method and reason), `m_details`, `roles`,
#'   `flags` and `diagnosis`.
#' @references
#' White IR, Royston P (2009). Imputing missing covariate values for the Cox
#' model. *Statistics in Medicine*, 28(15), 1982-1998.
#'
#' Bartlett JW, Taylor JMG (2016). Missing covariates in competing risks
#' analysis. *Biostatistics*, 17(4), 751-763.
#' @export
#' @examples
#' plan <- mi_recommend(
#'   miclin_cohort,
#'   treatment = "treated", time = "time", event = "event",
#'   id = "id", m_rule = "white"
#' )
#' plan
#'
#' # Change a method before imputing
#' plan$method["bmi"] <- "norm"
mi_recommend <- function(data,
                         treatment = NULL,
                         time = NULL, event = NULL,
                         competing = NULL,
                         outcome = NULL,
                         auxiliary = NULL,
                         covariates = NULL,
                         exclude = NULL,
                         id = NULL,
                         m_rule = c("von_hippel", "white", "fixed"),
                         m = NULL,
                         target_cv = 0.05,
                         m_min = 5L, m_max = 100L,
                         method_overrides = NULL,
                         predictors = c("auto", "all", "quickpred"),
                         mincor = 0.1, minpuc = 0.25,
                         pilot_m = 20L,
                         seed = NULL) {
  check_data_frame(data)
  m_rule <- match.arg(m_rule)
  predictors <- match.arg(predictors)
  for (arg in c("treatment", "time", "event", "competing", "outcome")) {
    val <- get(arg)
    if (!is.null(val) && length(val) != 1L) {
      cli::cli_abort("{.arg {arg}} must be a single column name.")
    }
    check_columns(val, data, arg)
  }
  check_columns(auxiliary, data, "auxiliary")
  check_columns(covariates, data, "covariates")
  check_columns(exclude, data, "exclude")
  check_columns(id, data, "id")
  if (!is.null(competing) && is.null(event)) {
    cli::cli_abort("{.arg competing} needs {.arg time} and {.arg event}.")
  }
  if (xor(is.null(time), is.null(event))) {
    cli::cli_abort("Give both {.arg time} and {.arg event}, or neither.")
  }
  if (!is.null(outcome) && !is.null(time)) {
    cli::cli_abort("Give either {.arg outcome} or {.arg time}/{.arg event}, not both.")
  }
  check_count(m_min, "m_min")
  check_count(m_max, "m_max")
  if (m_min > m_max) cli::cli_abort("{.arg m_min} must not exceed {.arg m_max}.")
  if (m_rule == "fixed") {
    if (is.null(m)) cli::cli_abort("{.arg m} is required when {.code m_rule = \"fixed\"}.")
    check_count(m, "m")
  }
  if (!is.null(method_overrides)) {
    if (!is.character(method_overrides) || is.null(names(method_overrides))) {
      cli::cli_abort("{.arg method_overrides} must be a named character vector.")
    }
    check_columns(names(method_overrides), data, "method_overrides")
  }

  # Required complete columns
  must_complete <- c(treatment, time, event, competing)
  n_bad <- vapply(must_complete, function(v) sum(is.na(data[[v]])), numeric(1))
  if (any(n_bad > 0)) {
    bad <- must_complete[n_bad > 0]
    cli::cli_abort(c(
      "Treatment and outcome timing must be complete before imputing.",
      "x" = "Missing values in {.val {bad}} ({sum(n_bad)} value{?s}).",
      "i" = "Decide how to handle these rows (usually exclude them) and rerun."
    ))
  }
  causes <- NULL
  if (!is.null(event)) {
    causes <- survival_causes(data[[event]],
                              if (!is.null(competing)) data[[competing]],
                              event, competing %||% "competing")
    if (!is.numeric(data[[time]])) cli::cli_abort("{.arg time} must be numeric.")
  }
  competing_risks <- !is.null(causes)

  keep_only <- unique(c(id, exclude))
  prep <- prepare_data(data, skip = c(time, event, competing, keep_only))
  d <- prep$data
  if (!is.null(event)) d <- add_survival_helpers(d, time, event, competing)
  helpers <- names(d)[is_helper_col(names(d))]

  dx <- mi_diagnose(d)
  vars <- names(d)
  types <- stats::setNames(dx$variables$type, dx$variables$variable)
  dates <- vars[types == "date"]

  # Predictor matrix ---------------------------------------------------------
  # With competing risks the multi-cause event column is replaced by one
  # indicator per cause.
  never <- unique(c(time, dates, keep_only,
                    if (competing_risks) c(event, competing)))
  bad_cov <- intersect(covariates, never)
  if (length(bad_cov)) {
    cli::cli_abort("{.arg covariates} must not include time, id, excluded or \\
                    date columns: {.val {bad_cov}}.")
  }
  always <- setdiff(intersect(c(treatment, event, helpers, outcome,
                                covariates, auxiliary), vars), never)
  # Count factor columns by their dummy columns.
  dummies <- vapply(vars, function(v) {
    if (is.factor(d[[v]])) max(nlevels(d[[v]]) - 1L, 1L) else 1L
  }, integer(1))
  p_candidates <- sum(dummies[setdiff(vars, never)])
  high_dim <- p_candidates > nrow(d) / 10
  use_quickpred <- predictors == "quickpred" ||
    (predictors == "auto" && p_candidates > 25L)
  if (use_quickpred) {
    pred <- mice::quickpred(d, mincor = mincor, minpuc = minpuc,
                            include = always, exclude = never)
  } else {
    pred <- matrix(1L, length(vars), length(vars), dimnames = list(vars, vars))
    diag(pred) <- 0L
  }
  pred[, always] <- 1L
  diag(pred) <- 0L

  # Methods ------------------------------------------------------------------
  not_imputed <- c(treatment, time, event, competing, helpers, keep_only)
  reasons <- lapply(vars, function(v) {
    info <- dx$variables[dx$variables$variable == v, ]
    if (v %in% not_imputed) {
      res <- c(method = "",
               reason = role_reason(v, treatment, time, event, id, exclude,
                                    competing))
    } else {
      res <- choose_method(
        info,
        numeric_binary = types[[v]] == "binary" && is.numeric(d[[v]]),
        high_dim = high_dim
      )
    }
    if (!is.null(method_overrides) && v %in% names(method_overrides)) {
      res <- c(method = unname(method_overrides[[v]]), reason = "user override")
    }
    data.frame(variable = v, type = info$type, pct_missing = info$pct_missing,
               method = res[["method"]], reason = res[["reason"]],
               stringsAsFactors = FALSE)
  })
  reasons <- do.call(rbind, reasons)
  rownames(reasons) <- NULL
  method <- stats::setNames(reasons$method, reasons$variable)

  # Variables imputed but not predicted by anything would get no model.
  pred[method == "", ] <- 0L
  pred[, never] <- 0L
  n_pred <- sum(colSums(pred) > 0)
  pred_details <- list(
    rule = if (use_quickpred) "quickpred" else "all",
    p_candidates = p_candidates,
    forced = always,
    reason = if (predictors != "auto") {
      "chosen by the user"
    } else if (use_quickpred) {
      paste0(p_candidates, " candidate predictors (> 25), so quickpred was used")
    } else {
      paste0(p_candidates, " candidate predictors (<= 25), so all are used")
    }
  )

  # maxit --------------------------------------------------------------------
  imputed <- reasons$method != ""
  max_miss <- if (any(imputed)) max(reasons$pct_missing[imputed]) else 0
  maxit <- if (max_miss > 0.3) 20L else 10L

  # m ------------------------------------------------------------------------
  analysis_vars <- setdiff(vars, c(auxiliary, helpers, competing, dates, keep_only))
  frac_incomplete <- mean(!complete.cases(d[analysis_vars]))
  m_white <- m_rule_white(frac_incomplete, m_min, m_max)
  m_details <- list(rule = m_rule, frac_incomplete = frac_incomplete,
                    m_white = m_white, fmi = NA_real_, fmi_upper = NA_real_,
                    pilot_m = NA_integer_, note = NULL)
  if (frac_incomplete == 0) {
    m_final <- m_min
    m_details$note <- "no incomplete rows; imputation is not needed"
  } else if (m_rule == "fixed") {
    m_final <- as.integer(m)
    if (m < m_white) {
      m_details$note <- paste0("m = ", m, " is below the White rule (",
                               m_white, ")")
    }
  } else if (m_rule == "white" || (is.null(event) && is.null(outcome))) {
    m_final <- m_white
    if (m_rule == "von_hippel") {
      m_details$rule <- "white"
      m_details$note <- "no outcome given, so the White rule was used"
    }
  } else {
    pilot <- pilot_fmi(d, method, pred, maxit = 5L, pilot_m = pilot_m,
                       treatment = treatment, time = time,
                       event = if (competing_risks) paste0(".event_", names(causes)[1]) else event,
                       outcome = outcome,
                       covariates = setdiff(analysis_vars,
                                            c(treatment, time, event, outcome)),
                       seed = seed)
    m_details$fmi <- pilot$fmi
    m_details$pilot_seconds <- pilot$seconds
    m_details$pilot_m <- as.integer(pilot_m)
    if (is.na(pilot$fmi)) {
      m_final <- m_white
      m_details$rule <- "white"
      m_details$note <- paste0("pilot model failed (", pilot$error,
                               "), so the White rule was used")
    } else {
      m_details$fmi_upper <- fmi_upper(pilot$fmi, pilot_m)
      m_final <- m_rule_von_hippel(pilot$fmi, pilot_m, target_cv,
                                   m_min = m_min, m_max = m_max)
    }
  }

  flags <- list(
    high_missing = reasons$variable[reasons$pct_missing > 0.5],
    collinear = collinear_pairs(d[setdiff(vars, c(helpers, keep_only))]),
    converted_to_factor = prep$converted,
    dates_ignored = dates,
    high_dim = high_dim
  )

  structure(
    list(
      m = as.integer(m_final),
      method = method,
      predictorMatrix = pred,
      maxit = maxit,
      reasons = reasons,
      m_details = m_details,
      roles = list(treatment = treatment, time = time, event = event,
                   competing = competing,
                   causes = if (competing_risks) names(causes),
                   outcome = outcome, auxiliary = auxiliary,
                   covariates = covariates, exclude = exclude, id = id),
      predictor_details = pred_details,
      flags = flags,
      diagnosis = dx,
      n_predictors = n_pred
    ),
    class = "mi_plan"
  )
}

# Why m was chosen, in words.
m_rule_text <- function(md) {
  switch(
    md$rule,
    von_hippel = paste0("von Hippel rule: pilot FMI ",
                        formatC(md$fmi, format = "f", digits = 2),
                        " (upper bound ",
                        formatC(md$fmi_upper, format = "f", digits = 2),
                        ") from ", md$pilot_m, " imputations"),
    white = paste0("White rule: ", fmt_pct(md$frac_incomplete),
                   " of rows incomplete"),
    fixed = "fixed by the user"
  )
}

# Rough run time of the full imputation, scaled from the pilot run
# (pilot_m imputations, 5 iterations). NULL without a pilot.
m_runtime_estimate <- function(md, m, maxit) {
  s <- md$pilot_seconds
  if (is.null(s) || !is.finite(s) || is.na(md$pilot_m)) return(NULL)
  s * (m / md$pilot_m) * (maxit / 5)
}

role_reason <- function(v, treatment, time, event, id = NULL, exclude = NULL,
                        competing = NULL) {
  if (identical(v, id)) return("identifier; kept in the data, not used")
  if (v %in% exclude) return("excluded by the user; kept in the data, not used")
  if (identical(v, .na_col)) return("helper: Nelson-Aalen cumulative hazard, predictor only")
  if (startsWith(v, ".nelson_aalen_")) {
    return("helper: cause-specific Nelson-Aalen cumulative hazard, predictor only")
  }
  if (startsWith(v, ".event_")) return("helper: cause indicator, predictor only")
  if (identical(v, competing)) return("competing event; complete, used through its indicator")
  if (identical(v, treatment)) return("treatment; complete, used as predictor")
  if (identical(v, time)) return("follow-up time; not imputed, not a predictor")
  if (identical(v, event)) return("event indicator; complete, used as predictor")
  ""
}

# Pilot imputation and analysis model; returns the largest FMI.
pilot_fmi <- function(d, method, pred, maxit, pilot_m, treatment, time, event,
                      outcome, covariates, seed) {
  rhs <- c(treatment, covariates)
  rhs <- if (length(rhs) == 0L) "1" else paste0("`", rhs, "`", collapse = " + ")
  if (!is.null(event)) {
    f <- paste0("survival::Surv(`", time, "`, `", event, "`) ~ ", rhs)
    fit_fun <- function(dd) survival::coxph(as.formula(f), data = dd)
  } else if (is.numeric(d[[outcome]]) && length(unique(stats::na.omit(d[[outcome]]))) > 2L) {
    f <- paste0("`", outcome, "` ~ ", rhs)
    fit_fun <- function(dd) stats::lm(as.formula(f), data = dd)
  } else {
    f <- paste0("`", outcome, "` ~ ", rhs)
    fit_fun <- function(dd) stats::glm(as.formula(f), data = dd,
                                       family = stats::binomial())
  }
  start <- Sys.time()
  tryCatch({
    imp <- mice::mice(d, m = pilot_m, method = method, predictorMatrix = pred,
                      maxit = maxit, seed = seed, printFlag = FALSE)
    fits <- lapply(seq_len(pilot_m), function(i) fit_fun(mice::complete(imp, i)))
    pooled <- suppressWarnings(mice::pool(mice::as.mira(fits)))
    fmi <- pooled$pooled$fmi
    fmi <- fmi[is.finite(fmi)]
    list(fmi = if (length(fmi)) max(fmi) else NA_real_, error = "no finite FMI",
         seconds = as.numeric(difftime(Sys.time(), start, units = "secs")))
  }, error = function(e) list(fmi = NA_real_, error = conditionMessage(e)))
}

#' @export
print.mi_plan <- function(x, ...) {
  md <- x$m_details
  cli::cli_h1("Imputation plan")
  rule_txt <- m_rule_text(md)
  cli::cli_bullets(c(
    "*" = "m = {x$m} ({rule_txt}).",
    "*" = "maxit = {x$maxit} (heuristic: 20 when a variable is over 30% \\
           missing, otherwise 10; check convergence with {.fn mi_check}).",
    "*" = if (!is.null(x$predictor_details)) "Predictor matrix: \\
           {x$predictor_details$rule} ({x$predictor_details$reason})."
  ))
  if (!is.null(md$note)) cli::cli_alert_info(md$note)
  r <- x$reasons
  complete_cov <- r$variable[r$reason == "no missing values"]
  shown <- r[r$reason != "no missing values", , drop = FALSE]
  cli::cli_h2("Methods")
  for (i in seq_len(nrow(shown))) {
    ri <- shown[i, ]
    meth <- if (ri$method == "") "not imputed" else ri$method
    cli::cli_bullets(c("*" = "{.field {ri$variable}} ({ri$type}, \\
                       {fmt_pct(ri$pct_missing)} missing): {.strong {meth}}; \\
                       {ri$reason}."))
  }
  if (length(complete_cov)) {
    cli::cli_bullets(c("*" = "Complete, used as predictors: \\
                       {.field {complete_cov}}."))
  }
  cli::cli_text("")
  f <- x$flags
  if (length(f$high_missing)) {
    cli::cli_alert_warning("Over 50% missing: {.val {f$high_missing}}.")
  }
  if (length(f$collinear)) {
    cli::cli_alert_warning("Nearly collinear (|r| > 0.95): {f$collinear}.")
  }
  if (length(f$converted_to_factor)) {
    cli::cli_alert_info("Converted to factor: {.val {f$converted_to_factor}}.")
  }
  if (length(f$dates_ignored)) {
    cli::cli_alert_info("Dates not imputed or used: {.val {f$dates_ignored}}.")
  }
  invisible(x)
}
