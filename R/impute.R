#' Impute missing data from a plan
#'
#' `mi_impute()` runs [mice::mice()] with the settings of an [mi_plan][mi_recommend]
#' and returns an `mi_mids` object. It is a `mids` object with the plan,
#' seed and run time attached, so every mice function (and later MatchThem
#' and cobalt) still works on it.
#'
#' @param data A data frame: the same data the plan was made from.
#' @param plan An `mi_plan` from [mi_recommend()]. If `NULL`, one is made
#'   with `mi_recommend(data, ...)`.
#' @param ... Passed to [mi_recommend()] when `plan` is `NULL`.
#' @param covariates Names of the covariates of the analysis or propensity
#'   score model. They are forced into the predictor matrix as predictors of
#'   every imputed variable (with the plan's treatment, event and
#'   Nelson-Aalen term), so the imputation model is congenial with the
#'   analysis. See [mi_recommend()].
#' @param maxit Number of mice iterations. Overrides the plan's `maxit`,
#'   which comes from a simple heuristic (20 when any variable is over 30%
#'   missing, otherwise 10); check convergence with [mi_check()] either way.
#' @param parallel If `TRUE`, run [mice::futuremice()] with the active
#'   `future` plan. Needs the 'future' and 'furrr' packages.
#' @param n_core Number of cores for `parallel = TRUE`.
#' @param seed Random seed. Strongly recommended; if `NULL`, one is drawn,
#'   stored on the result and reported in a message.
#' @param check If `TRUE` (the default), run [mi_check()] and warn about
#'   convergence or plausibility problems.
#' @param verbose If `TRUE`, show mice's iteration log.
#'
#' @section Cost:
#' Each imputation runs `maxit` rounds of chained equations over all
#' incomplete variables, so time grows with `m`, `maxit`, the number of
#' rows and the number of predictors; memory holds the `m` sets of imputed
#' values. Later steps call [mice::complete()] once per imputation, which
#' copies the whole data set each time; with a large cohort and large `m`
#' prefer `parallel = TRUE` and keep only the columns you need.
#'
#' @return An object of class `c("mi_mids", "mids")`. The plan, seed, run
#'   time and check result are stored in the attributes `mi_plan`, `mi_seed`,
#'   `mi_runtime` and `mi_check`. For survival plans the imputed data include
#'   the helper column `.nelson_aalen`; [mi_complete()] drops it.
#' @export
#' @examples
#' \donttest{
#' plan <- mi_recommend(miclin_cohort, treatment = "treated",
#'                      time = "time", event = "event", id = "id",
#'                      m_rule = "fixed", m = 5)
#' imp <- mi_impute(miclin_cohort, plan, seed = 2024)
#' imp
#' head(mi_complete(imp, action = 1))
#' }
mi_impute <- function(data, plan = NULL, ..., covariates = NULL, maxit = NULL,
                      parallel = FALSE, n_core = NULL,
                      seed = NULL, check = TRUE, verbose = FALSE) {
  check_data_frame(data)
  if (is.null(plan)) {
    plan <- mi_recommend(data, ..., covariates = covariates, seed = seed)
  } else if (!inherits(plan, "mi_plan")) {
    cli::cli_abort("{.arg plan} must be an {.cls mi_plan} from {.fn mi_recommend}.")
  } else {
    if (...length() > 0L) {
      cli::cli_warn("Arguments in {.arg ...} are ignored when {.arg plan} is given.")
    }
    plan <- force_predictors(plan, covariates)
  }
  if (!is.null(maxit)) {
    check_count(maxit, "maxit")
    plan$maxit <- as.integer(maxit)
  }
  est <- m_runtime_estimate(plan$m_details, plan$m, plan$maxit)
  cli::cli_inform(c("i" = paste0(
    "Creating m = {plan$m} imputation{?s} with maxit = {plan$maxit} ",
    "({m_rule_text(plan$m_details)})",
    if (!is.null(est)) "; estimated run time about {prettyunits_secs(est)}" else "",
    "."
  )))
  if (is.null(seed)) {
    seed <- sample.int(.Machine$integer.max, 1L)
    cli::cli_inform(c("i" = "No seed given; using {.code seed = {seed}}. \\
                       Pass it to reproduce these imputations."))
  }
  check_count(seed, "seed", min = 0L)

  d <- plan_data(data, plan)

  start <- Sys.time()
  if (parallel) {
    for (pkg in c("future", "furrr")) {
      if (!requireNamespace(pkg, quietly = TRUE)) {
        cli::cli_abort("{.code parallel = TRUE} needs the {.pkg {pkg}} package.")
      }
    }
    imp <- mice::futuremice(d, m = plan$m, method = plan$method,
                            predictorMatrix = plan$predictorMatrix,
                            maxit = plan$maxit, n.core = n_core,
                            parallelseed = seed)
  } else {
    imp <- mice::mice(d, m = plan$m, method = plan$method,
                      predictorMatrix = plan$predictorMatrix,
                      maxit = plan$maxit, seed = seed, printFlag = verbose)
  }
  runtime <- difftime(Sys.time(), start, units = "secs")

  report_logged_events(imp)

  class(imp) <- unique(c("mi_mids", class(imp)))
  attr(imp, "mi_plan") <- plan
  attr(imp, "mi_seed") <- seed
  attr(imp, "mi_runtime") <- runtime

  if (check) {
    chk <- mi_check(imp)
    attr(imp, "mi_check") <- chk
    warn_check(chk)
  }
  imp
}

# A duration in seconds as "12 seconds", "3.5 minutes" or "1.2 hours".
prettyunits_secs <- function(s) {
  if (s < 90) return(paste(signif(s, 2), "seconds"))
  if (s < 5400) return(paste(signif(s / 60, 2), "minutes"))
  paste(signif(s / 3600, 2), "hours")
}

# Make `covariates` (and the plan's treatment, event and Nelson-Aalen
# columns) predictors of every imputed variable.
force_predictors <- function(plan, covariates, call = rlang::caller_env()) {
  if (is.null(covariates)) return(plan)
  pred <- plan$predictorMatrix
  vars <- colnames(pred)
  bad <- setdiff(covariates, vars)
  if (length(bad)) {
    cli::cli_abort("{.arg covariates} not in the plan: {.val {bad}}.", call = call)
  }
  r <- plan$roles
  never <- c(r$time, r$id, r$exclude, plan$flags$dates_ignored,
             if (!is.null(r$causes)) c(r$event, r$competing))
  bad <- intersect(covariates, never)
  if (length(bad)) {
    cli::cli_abort("{.arg covariates} must not include time, id, excluded or \\
                    date columns: {.val {bad}}.", call = call)
  }
  force <- setdiff(intersect(c(r$treatment, r$event, vars[is_helper_col(vars)],
                               r$outcome, covariates), vars), never)
  imputed <- plan$method != ""
  pred[imputed, force] <- 1L
  diag(pred) <- 0L
  plan$predictorMatrix <- pred
  plan$roles$covariates <- unique(c(r$covariates, covariates))
  plan
}

# Rebuild the data exactly as mi_recommend() saw it.
plan_data <- function(data, plan) {
  r <- plan$roles
  prep <- prepare_data(data, skip = c(r$time, r$event, r$competing, r$id, r$exclude))
  d <- prep$data
  if (!is.null(r$event)) d <- add_survival_helpers(d, r$time, r$event, r$competing)
  if (!identical(names(d), names(plan$method))) {
    cli::cli_abort(c(
      "The data do not match the plan.",
      "i" = "Use the same data frame that was passed to {.fn mi_recommend}."
    ), call = rlang::caller_env())
  }
  d
}

report_logged_events <- function(imp) {
  le <- imp$loggedEvents
  if (is.null(le) || nrow(le) == 0L) return(invisible())
  msgs <- unique(paste0(le$meth, ": ", le$out))
  cli::cli_warn(c(
    "mice removed {nrow(le)} predictor{?s} during imputation \\
     (usually constant or collinear columns).",
    stats::setNames(utils::head(msgs, 5L), rep("*", min(5L, length(msgs)))),
    "i" = "See {.code imp$loggedEvents} for details."
  ))
}

#' Extract completed data
#'
#' A thin wrapper around [mice::complete()] that drops the package's helper
#' column `.nelson_aalen`.
#'
#' @param imp A `mids` or `mi_mids` object.
#' @param action,include Passed to [mice::complete()]. `action = "long"`
#'   stacks all imputations with `.imp` and `.id` columns; a number returns
#'   that single imputation.
#' @param drop_helpers If `TRUE` (the default), drop `.nelson_aalen`.
#'
#' @return A data frame (or a list of data frames for `action = "all"`).
#' @export
#' @examples
#' \donttest{
#' imp <- mi_impute(miclin_cohort, treatment = "treated", time = "time",
#'                  event = "event", id = "id", m_rule = "fixed", m = 2,
#'                  seed = 1)
#' long <- mi_complete(imp)
#' table(long$.imp)
#' }
mi_complete <- function(imp, action = "long", include = FALSE,
                        drop_helpers = TRUE) {
  if (!mice::is.mids(imp)) {
    cli::cli_abort("{.arg imp} must be a {.cls mids} object.")
  }
  out <- mice::complete(imp, action = action, include = include)
  if (!drop_helpers) return(out)
  drop <- function(df) df[, !is_helper_col(names(df)), drop = FALSE]
  if (is.data.frame(out)) drop(out) else lapply(out, drop)
}

#' @export
print.mi_mids <- function(x, ...) {
  plan <- attr(x, "mi_plan")
  cli::cli_h1("Multiply imputed data")
  imputed <- names(x$method)[x$method != ""]
  cli::cli_bullets(c(
    "*" = "{x$m} imputation{?s} of {nrow(x$data)} row{?s}, maxit = {x$iteration}.",
    "*" = "Imputed {length(imputed)} variable{?s}: {.val {imputed}}.",
    "*" = "Seed {attr(x, 'mi_seed')}; ran in \\
           {format(round(attr(x, 'mi_runtime'), 1))}."
  ))
  chk <- attr(x, "mi_check")
  if (!is.null(chk)) {
    n_flag <- sum(chk$convergence$flag) + sum(chk$plausibility$flag)
    if (!isTRUE(chk$assessable)) {
      cli::cli_alert_warning("Convergence not assessable: R-hat needs at least \\
                              2 imputations and 4 iterations.")
    }
    if (n_flag == 0L) {
      cli::cli_alert_success(if (isTRUE(chk$assessable))
        "No convergence or plausibility flags." else "No plausibility flags.")
    } else {
      cli::cli_alert_warning("{n_flag} flag{?s}; run {.code mi_check(imp)} for details.")
    }
  }
  if (!is.null(plan) && !is.null(plan$m_details$note)) {
    cli::cli_alert_info(plan$m_details$note)
  }
  invisible(x)
}
