#' Store and re-run a whole analysis
#'
#' `mi_spec()` records an analysis as data: the imputation, the matching or
#' weighting, the descriptive table and the outcome analyses, with one seed.
#' `mi_run(spec, data)` runs it on a data set, so the same analysis can be
#' repeated on refreshed data, on a subset or by a reviewer, and gives the
#' same results for the same data. The spec prints as a short methods
#' description, and [saveRDS()] stores it.
#'
#' Each step is a list of arguments to a miclin function; `data` (or `x`) is
#' supplied by `mi_run()`:
#'
#' * `impute`: arguments to [mi_impute()], or `NULL` to analyse the data as
#'   they are (complete data);
#' * `design`: `type = "weight"` or `"match"` and the arguments to
#'   [mi_weight()] or [mi_match()], or `NULL` for none;
#' * `table`: arguments to [tbl_summary_mi()], or `NULL`;
#' * `analyses`: a named list of analyses, each a list with `fn`, the name of
#'   a miclin analysis function (such as `"mi_cox"`, `"mi_km"`,
#'   `"mi_rmst"`, `"mi_surv_contrast"`, `"mi_weighted_cr"`), and its
#'   arguments.
#'
#' The seed is used for the imputation and passed to every analysis that
#' takes one (`seed`), and `mi_run()` leaves the session's random number
#' stream as it was. The result records the versions of R, miclin and the
#' packages it relies on.
#'
#' @param impute,design,table,analyses The steps; see Details.
#' @param seed A single whole number.
#' @param spec A result of `mi_spec()`.
#' @param data A data frame.
#' @param x A result of `mi_spec()` or `mi_run()`.
#' @param ... Not used.
#' @return `mi_spec()`: an object of class `"mi_spec"`. `mi_run()`: an
#'   object of class `"mi_run"`, a list with `spec`, `imputed` (or `NULL`),
#'   `design` (or `NULL`), `balance`, `table`, `results` (named like
#'   `analyses`), `versions` and `time`.
#' @export
#' @examples
#' spec <- mi_spec(
#'   impute = NULL,
#'   design = list(type = "weight", formula = treated ~ age + sex + diabetes + stage),
#'   table = list(by = "treated", include = c("age", "sex", "stage")),
#'   analyses = list(
#'     hr = list(fn = "mi_cox", formula = survival::Surv(time, event) ~ treated),
#'     rmst = list(fn = "mi_rmst", formula = survival::Surv(time, event) ~ treated, tau = 3)
#'   ),
#'   seed = 2026
#' )
#' spec
#' cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
#' run <- mi_run(spec, cc)
#' run$results$hr
mi_spec <- function(impute = NULL, design = NULL, table = NULL, analyses = list(),
                    seed = 1L) {
  check_count(seed, "seed", min = 0L)
  for (nm in c("impute", "design", "table")) {
    v <- get(nm)
    if (!is.null(v) && (!is.list(v) || (length(v) && is.null(names(v))))) {
      cli::cli_abort("{.arg {nm}} must be a named list of arguments or {.code NULL}.")
    }
  }
  if (!is.null(design)) {
    if (!design$type %in% c("weight", "match") || length(design$type) != 1L) {
      cli::cli_abort("{.arg design} needs {.code type = \"weight\"} or {.code \"match\"}.")
    }
    if (!inherits(design$formula, "formula")) {
      cli::cli_abort("{.arg design} needs a propensity score {.arg formula}.")
    }
  }
  if (!is.list(analyses) || (length(analyses) && (is.null(names(analyses)) ||
                                                  any(names(analyses) == "")))) {
    cli::cli_abort("{.arg analyses} must be a named list.")
  }
  for (nm in names(analyses)) {
    a <- analyses[[nm]]
    if (!is.list(a) || !is.character(a$fn) || length(a$fn) != 1L) {
      cli::cli_abort("Analysis {.val {nm}} needs {.code fn}, the name of a miclin function.")
    }
    if (!a$fn %in% spec_functions) {
      cli::cli_abort(c("Analysis {.val {nm}}: {.fn {a$fn}} is not a miclin analysis function.",
                       "i" = "Use one of {.fn {spec_functions}}."))
    }
  }
  structure(list(impute = impute, design = design, table = table, analyses = analyses,
                 seed = as.integer(seed), created = Sys.time(),
                 miclin_version = as.character(utils::packageVersion("miclin"))),
            class = "mi_spec")
}

spec_functions <- c("mi_cox", "mi_finegray", "mi_model", "mi_km", "mi_cif", "mi_rmst",
                    "mi_surv_contrast", "mi_weighted_cr", "mi_bootstrap", "mi_rosenbaum",
                    "mi_dose_response", "mi_overlap", "mi_dist_balance", "mi_ess",
                    "mi_prognostic_balance", "mi_negative_control", "mi_quasi_independence")

#' @rdname mi_spec
#' @export
mi_run <- function(spec, data) {
  if (!inherits(spec, "mi_spec")) cli::cli_abort("{.arg spec} must come from {.fn mi_spec}.")
  check_data_frame(data)
  started <- Sys.time()
  out <- with_kept_seed(spec$seed, {
    imputed <- NULL
    x <- data
    if (!is.null(spec$impute)) {
      args <- spec$impute
      args$seed <- args$seed %||% spec$seed
      imputed <- do.call(mi_impute, c(list(data), args))
      x <- imputed
    }
    design <- NULL
    balance <- NULL
    if (!is.null(spec$design)) {
      args <- spec$design
      fn <- if (args$type == "weight") mi_weight else mi_match
      args$type <- NULL
      design <- do.call(fn, c(list(x), args))
      x <- design
      balance <- tryCatch(mi_balance(design), error = function(e) NULL)
    }
    tbl <- if (!is.null(spec$table)) do.call(tbl_summary_mi, c(list(x), spec$table))
    results <- lapply(spec$analyses, function(a) {
      fn <- getExportedValue("miclin", a$fn)
      args <- a[setdiff(names(a), "fn")]
      if ("seed" %in% names(formals(fn)) && is.null(args$seed)) args$seed <- spec$seed
      do.call(fn, c(list(x), args))
    })
    list(imputed = imputed, design = design, balance = balance, table = tbl,
         results = results)
  })
  pkgs <- c("miclin", "mice", "MatchIt", "MatchThem", "WeightIt", "cobalt", "survival",
            "gtsummary")
  versions <- c(R = paste(R.version$major, R.version$minor, sep = "."),
                vapply(pkgs, function(p) as.character(utils::packageVersion(p)), character(1)))
  structure(c(list(spec = spec), out, list(versions = versions,
                                          time = difftime(Sys.time(), started))),
            class = "mi_run")
}

spec_lines <- function(spec) {
  f <- function(x) paste(deparse(x, width.cutoff = 500L), collapse = " ")
  imp <- if (is.null(spec$impute)) "none (complete data)" else {
    a <- spec$impute
    paste0("mi_impute(", paste(names(a), vapply(a, f, character(1)), sep = " = ", collapse = ", "), ")")
  }
  des <- if (is.null(spec$design)) "none" else {
    a <- spec$design
    what <- if (a$type == "weight") "weighting" else "matching"
    rest <- a[setdiff(names(a), c("type", "formula"))]
    paste0(what, " on ", f(a$formula),
           if (length(rest)) paste0(" (", paste(names(rest), vapply(rest, f, character(1)),
                                                sep = " = ", collapse = ", "), ")") else "")
  }
  an <- vapply(names(spec$analyses), function(nm) {
    a <- spec$analyses[[nm]]
    rest <- a[setdiff(names(a), "fn")]
    paste0(nm, ": ", a$fn, "(", paste(names(rest), vapply(rest, f, character(1)),
                                    sep = " = ", collapse = ", "), ")")
  }, character(1))
  list(impute = imp, design = des, table = !is.null(spec$table), analyses = an)
}

#' @rdname mi_spec
#' @export
print.mi_spec <- function(x, ...) {
  l <- spec_lines(x)
  cli::cli_h1("Analysis specification")
  cli::cli_bullets(c(
    "*" = "Seed: {x$seed}.",
    "*" = "Imputation: {l$impute}.",
    "*" = "Design: {l$design}.",
    "*" = "Descriptive table: {if (l$table) 'yes' else 'no'}."
  ))
  if (length(l$analyses)) {
    cli::cli_text("Analyses:")
    cli::cli_ul(unname(l$analyses))
  }
  invisible(x)
}

#' @rdname mi_spec
#' @export
print.mi_run <- function(x, ...) {
  print(x$spec)
  m <- if (!is.null(x$imputed)) x$imputed$m else 1L
  cli::cli_h2("Run")
  cli::cli_bullets(c(
    "*" = "{if (m > 1L) paste(m, 'imputations') else 'Complete data'}; \\
           {length(x$results)} analys{?is/es} in {format(round(x$time, 1))}.",
    "*" = "R {x$versions[['R']]}, miclin {x$versions[['miclin']]}.",
    "i" = "Results are in {.code $results}; the design in {.code $design}."
  ))
  invisible(x)
}
