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
#'   `future` plan. Needs the 'future' and 'furrr' packages. The parallel
#'   streams are seeded with `parallelseed = seed`, so the imputations are
#'   reproducible for the same `seed`, `n_core` and `m`, but they differ
#'   from the sequential imputations (`parallel = FALSE`) with the same
#'   `seed`: the two are equally valid draws, not the same numbers.
#' @param n_core Number of cores for `parallel = TRUE`.
#' @param seed Random seed. Strongly recommended; if `NULL`, one is drawn,
#'   stored on the result and reported in a message.
#' @param check If `TRUE` (the default), run [mi_check()] and warn about
#'   convergence or plausibility problems.
#' @param verbose If `TRUE`, show mice's iteration log.
#' @param engine `"mice"` (the default) or `"smcfcs"`; see "Substantive
#'   model compatible imputation".
#' @param smformula For `engine = "smcfcs"`: the substantive (analysis)
#'   model, such as `Surv(time, event) ~ treated + age + bmi` or
#'   `y ~ treated + age + bmi`.
#' @param smtype For `engine = "smcfcs"`: the type of substantive model,
#'   `"coxph"`, `"lm"`, `"logistic"` or `"poisson"`. Defaults to `"coxph"`
#'   for a `Surv()` outcome and must be given otherwise.
#' @param rjlimit For `engine = "smcfcs"`: the rejection sampling limit, see
#'   [smcfcs::smcfcs()].
#'
#' @section Substantive model compatible imputation:
#' With `engine = "smcfcs"`, the data are imputed with [smcfcs::smcfcs()]
#' (Bartlett et al. 2015): each partially observed covariate is imputed
#' from a model compatible with the substantive model `smformula`, which
#' is the better choice when that model has non-linear terms or
#' interactions of partially observed covariates, and for Cox models, where
#' it replaces the Nelson-Aalen approximation. The methods of the plan are
#' translated (`pmm` and `norm` to `"norm"`, `logreg` to `"logreg"`,
#' `polyreg` to `"mlogit"`, `polr` to `"podds"`), the outcome columns and
#' the Nelson-Aalen helper columns are left out of the covariate models (the
#' substantive model accounts for the outcome) and `maxit` sets the number
#' of iterations. Competing risks and `parallel = TRUE` are not supported.
#' The result is converted to a `mids` with [mice::as.mids()], so the rest
#' of the workflow is unchanged; mice's chain statistics are not available,
#' so [mi_check()] reports convergence as not assessable, and
#' [mi_sensitivity()] (which re-runs mice) is refused.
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
#'   the helper column `.nelson_aalen`; [mi_complete()] drops it. With
#'   `engine = "smcfcs"` the attributes `mi_engine`, `mi_smformula` and
#'   `mi_smcfcs` (the methods, the predictor matrix given to smcfcs and the
#'   substantive model coefficient chains) are added. The covariate model of
#'   each imputed covariate of `smformula` always includes the other
#'   covariates of `smformula`, even where the plan's predictor matrix
#'   (pruned by [mice::quickpred()]) leaves them out.
#' @references Bartlett JW, Seaman SR, White IR, Carpenter JR (2015).
#'   Multiple imputation of covariates by fully conditional specification:
#'   accommodating the substantive model. *Statistical Methods in Medical
#'   Research* 24, 462-487.
#' @export
#' @examples
#' \donttest{
#' plan <- mi_recommend(miclin_cohort, treatment = "treated",
#'                      time = "time", event = "event", id = "id",
#'                      m_rule = "fixed", m = 5)
#' imp <- mi_impute(miclin_cohort, plan, seed = 2024)
#' imp
#' head(mi_complete(imp, action = 1))
#' if (requireNamespace("smcfcs", quietly = TRUE)) {
#'   sm <- mi_impute(miclin_cohort, plan, engine = "smcfcs", maxit = 5,
#'                   smformula = survival::Surv(time, event) ~ treated + age +
#'                     bmi + stage + egfr,
#'                   seed = 2024)
#'   mi_cox(sm, survival::Surv(time, event) ~ treated + age + bmi + stage + egfr)
#' }
#' }
mi_impute <- function(data, plan = NULL, ..., covariates = NULL, maxit = NULL,
                      parallel = FALSE, n_core = NULL,
                      seed = NULL, check = TRUE, verbose = FALSE,
                      engine = c("mice", "smcfcs"), smformula = NULL,
                      smtype = NULL, rjlimit = 1000L) {
  check_data_frame(data)
  if (!is.null(seed)) {
    # A given seed makes the imputations reproducible without touching the
    # user's random number stream.
    genv <- globalenv()
    old_seed <- if (exists(".Random.seed", genv, inherits = FALSE)) get(".Random.seed", genv) else NULL
    on.exit({
      if (is.null(old_seed)) {
        if (exists(".Random.seed", genv, inherits = FALSE)) rm(".Random.seed", envir = genv)
      } else {
        assign(".Random.seed", old_seed, envir = genv)
      }
    }, add = TRUE)
  }
  engine <- rlang::arg_match(engine)
  if (engine == "smcfcs") {
    rlang::check_installed("smcfcs", reason = "for `engine = \"smcfcs\"`.")
    if (parallel) cli::cli_abort("{.code parallel = TRUE} is not available with {.code engine = \"smcfcs\"}.")
    if (!inherits(smformula, "formula") || length(smformula) != 3L) {
      cli::cli_abort("{.arg smformula} must be the substantive model formula for {.code engine = \"smcfcs\"}.")
    }
  }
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
  empty <- names(d)[vapply(d, function(v) all(is.na(v)), logical(1))]
  if (length(empty)) {
    cli::cli_abort(c(
      "{cli::qty(length(empty))}{.field {empty}} {?is/are} missing for every row and cannot be imputed.",
      "i" = "Remove {cli::qty(length(empty))}{?it/them} from {.arg data}."
    ))
  }
  warn_duplicate_id(d, plan$roles$id)

  start <- Sys.time()
  if (engine == "smcfcs") {
    sm <- run_smcfcs(d, plan, smformula, smtype, seed, rjlimit, verbose)
    imp <- sm$imp
  } else if (parallel) {
    for (pkg in c("future", "furrr")) {
      if (!requireNamespace(pkg, quietly = TRUE)) {
        cli::cli_abort("{.code parallel = TRUE} needs the {.pkg {pkg}} package.")
      }
    }
    imp <- mice::futuremice(d, m = plan$m, method = plan$method,
                            predictorMatrix = plan$predictorMatrix,
                            visitSequence = plan$visitSequence,
                            maxit = plan$maxit, n.core = n_core,
                            parallelseed = seed)
  } else {
    imp <- mice::mice(d, m = plan$m, method = plan$method,
                      predictorMatrix = plan$predictorMatrix,
                      visitSequence = plan$visitSequence,
                      maxit = plan$maxit, seed = seed, printFlag = verbose)
  }
  runtime <- difftime(Sys.time(), start, units = "secs")

  report_logged_events(imp)

  class(imp) <- unique(c("mi_mids", class(imp)))
  attr(imp, "mi_plan") <- plan
  attr(imp, "mi_seed") <- seed
  attr(imp, "mi_runtime") <- runtime
  if (engine == "smcfcs") {
    attr(imp, "mi_engine") <- "smcfcs"
    attr(imp, "mi_smformula") <- smformula
    attr(imp, "mi_smcfcs") <- sm$info
  }

  if (check) {
    chk <- mi_check(imp)
    attr(imp, "mi_check") <- chk
    warn_check(chk)
  }
  imp
}

# Impute with smcfcs using the plan's methods and predictors, and return a
# mids. `d` is the data as mi_recommend() saw it (with helper columns).
run_smcfcs <- function(d, plan, smformula, smtype, seed, rjlimit, verbose,
                       call = rlang::caller_env()) {
  r <- plan$roles
  if (!is.null(r$causes)) {
    cli::cli_abort("Competing risks are not supported with {.code engine = \"smcfcs\"}.",
                   call = call)
  }
  lhs <- smformula[[2]]
  is_surv <- is.call(lhs) && as.character(lhs[[1]])[length(as.character(lhs[[1]]))] == "Surv"
  smtype <- smtype %||% if (is_surv) "coxph" else NULL
  ok_types <- c("coxph", "lm", "logistic", "poisson")
  if (is.null(smtype) || !smtype %in% ok_types) {
    cli::cli_abort("{.arg smtype} must be one of {.val {ok_types}}.", call = call)
  }
  if (is_surv != (smtype == "coxph")) {
    cli::cli_abort("A {.code Surv()} outcome needs {.code smtype = \"coxph\"}, and only it.",
                   call = call)
  }
  d <- d[, !is_helper_col(names(d)), drop = FALSE]
  outcome <- all.vars(lhs)
  check_columns(all.vars(smformula), d, "smformula", call = call)
  if (anyNA(d[, outcome, drop = FALSE])) {
    cli::cli_abort("The outcome of {.arg smformula} must be fully observed.", call = call)
  }
  meth <- plan$method[names(d)]
  map <- c(pmm = "norm", norm = "norm", logreg = "logreg", polyreg = "mlogit",
           polr = "podds")
  todo <- meth != ""
  bad <- unique(meth[todo & !meth %in% names(map)])
  if (length(bad)) {
    cli::cli_abort(c(
      "{.code engine = \"smcfcs\"} cannot use the method{?s} {.val {bad}}.",
      "i" = "Change them with {.arg method_overrides} in {.fn mi_recommend}."
    ), call = call)
  }
  sm_meth <- ifelse(todo, map[meth], "")
  sm_meth[outcome] <- ""
  names(sm_meth) <- names(d)
  pred <- plan$predictorMatrix[names(d), names(d), drop = FALSE]
  pred[, outcome] <- 0L
  pred[!todo, ] <- 0L
  pred <- force_sm_predictors(pred, smformula, outcome, todo)
  # smcfcs reads the formula as text and expects a bare Surv().
  sm_text <- gsub("survival::Surv(", "Surv(",
                  paste(deparse(smformula, width.cutoff = 500L), collapse = ""), fixed = TRUE)

  genv <- globalenv()
  old_seed <- if (exists(".Random.seed", genv, inherits = FALSE)) get(".Random.seed", genv) else NULL
  on.exit({
    if (is.null(old_seed)) {
      if (exists(".Random.seed", genv, inherits = FALSE)) rm(".Random.seed", envir = genv)
    } else {
      assign(".Random.seed", old_seed, envir = genv)
    }
  }, add = TRUE)
  set.seed(seed)
  run <- function() {
    smcfcs::smcfcs(d, smtype = smtype, smformula = sm_text,
                   method = unname(sm_meth), predictorMatrix = unname(pred),
                   m = plan$m, numit = plan$maxit, rjlimit = rjlimit, noisy = FALSE)
  }
  res <- if (verbose) run() else quietly(run())
  n <- nrow(d)
  long <- do.call(rbind, c(
    list(cbind(.imp = 0L, .id = seq_len(n), d)),
    lapply(seq_along(res$impDatasets), function(i) {
      cbind(.imp = i, .id = seq_len(n), res$impDatasets[[i]][, names(d), drop = FALSE])
    })
  ))
  imp <- mice::as.mids(long)
  imp$iteration <- plan$maxit
  imp$m <- as.integer(imp$m)
  # as.mids() leaves empty chain statistics; smcfcs has none of mice's.
  imp$chainMean <- NULL
  imp$chainVar <- NULL
  list(imp = imp, info = list(method = sm_meth[sm_meth != ""], smtype = smtype,
                              predictorMatrix = pred, smCoefIter = res$smCoefIter))
}

# The covariate model of each imputed substantive-model covariate must
# include the other substantive-model covariates (smcfcs's own default);
# a pruned predictor matrix (quickpred) may have dropped some.
force_sm_predictors <- function(pred, smformula, outcome, todo) {
  sm_covs <- intersect(setdiff(all.vars(smformula[[3]]), outcome), colnames(pred))
  for (v in intersect(sm_covs, rownames(pred)[todo])) {
    pred[v, setdiff(sm_covs, v)] <- 1L
  }
  pred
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
  # Keep passive variables out of the models of their own components.
  for (v in names(plan$passive)) {
    pred[plan$passive[[v]], v] <- 0L
    pred[v, ] <- 0L
  }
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
      cli::cli_alert_warning(not_assessable_text(chk))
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
