#' Summarise missingness and variable types
#'
#' `mi_diagnose()` describes how much is missing, where, and what kind of
#' variable each column is. [mi_recommend()] builds its plan from this
#' summary, so it is a good first look at a dataset before imputing.
#'
#' Variable types are:
#' * `"continuous"`: numeric with more than two distinct values.
#' * `"count"`: whole, non-negative numbers where over 30% are zero.
#' * `"binary"`: two distinct values (factor, logical, character or 0/1).
#' * `"nominal"`: an unordered factor or character with three or more levels.
#' * `"ordinal"`: an ordered factor with three or more levels.
#' * `"date"`: `Date` or `POSIXt`; never imputed or used as a predictor.
#' * `"other"`: anything else; never imputed.
#'
#' @param data A data frame.
#' @param vars Character vector of columns to describe. Defaults to all
#'   columns except `id`.
#' @param id Optional name of an identifier column, left out of the summary.
#'
#' @return An object of class `mi_diagnosis`, a list with:
#' * `variables`: a data frame with one row per variable: `variable`,
#'   `type`, `n_missing`, `pct_missing`, `n_levels` and `min_level_n`
#'   (size of the smallest observed level, for categorical variables).
#' * `n`: number of rows.
#' * `n_complete_cases`, `frac_incomplete_cases`: rows with no missing value
#'   among `vars`.
#' * `frac_missing_cells`: share of all cells in `vars` that are missing.
#' * `pattern`: the missing-data pattern from [mice::md.pattern()].
#' @export
#' @examples
#' dx <- mi_diagnose(miclin_cohort, id = "id")
#' dx
#' dx$variables
mi_diagnose <- function(data, vars = NULL, id = NULL) {
  check_data_frame(data)
  check_columns(id, data, "id")
  vars <- vars %||% setdiff(names(data), id)
  check_columns(vars, data, "vars")
  if (length(vars) == 0L) {
    cli::cli_abort("No variables left to describe.")
  }

  d <- data[, vars, drop = FALSE]
  info <- lapply(vars, function(v) describe_variable(d[[v]], v))
  variables <- do.call(rbind, info)
  rownames(variables) <- NULL

  miss <- is.na(d)
  incomplete <- rowSums(miss) > 0L
  pattern <- suppressWarnings(
    mice::md.pattern(d, plot = FALSE, rotate.names = FALSE)
  )

  structure(
    list(
      variables = variables,
      n = nrow(d),
      n_complete_cases = sum(!incomplete),
      frac_incomplete_cases = mean(incomplete),
      frac_missing_cells = mean(miss),
      pattern = pattern
    ),
    class = "mi_diagnosis"
  )
}

describe_variable <- function(x, name) {
  type <- var_type(x)
  obs <- x[!is.na(x)]
  n_levels <- NA_integer_
  min_level_n <- NA_integer_
  if (type %in% c("binary", "nominal", "ordinal")) {
    tab <- table(as.character(obs))
    n_levels <- length(tab)
    min_level_n <- if (length(tab) > 0L) as.integer(min(tab)) else NA_integer_
  }
  data.frame(
    variable = name,
    type = type,
    n_missing = sum(is.na(x)),
    pct_missing = mean(is.na(x)),
    n_levels = n_levels,
    min_level_n = min_level_n,
    stringsAsFactors = FALSE
  )
}

# Classify a single vector into one of the documented types.
var_type <- function(x) {
  if (inherits(x, c("Date", "POSIXt"))) return("date")
  obs <- x[!is.na(x)]
  n_unique <- length(unique(obs))
  if (is.logical(x)) return("binary")
  if (is.factor(x) || is.character(x)) {
    if (n_unique <= 2L) return("binary")
    if (is.ordered(x)) return("ordinal")
    return("nominal")
  }
  if (is.numeric(x)) {
    if (n_unique <= 2L) return("binary")
    whole <- all(obs == round(obs))
    if (whole && all(obs >= 0) && mean(obs == 0) > 0.3) return("count")
    return("continuous")
  }
  "other"
}

#' @export
print.mi_diagnosis <- function(x, ...) {
  v <- x$variables
  incomplete <- v[v$n_missing > 0L, , drop = FALSE]
  cli::cli_h1("Missing data diagnosis")
  cli::cli_bullets(c(
    "*" = "{x$n} row{?s}, {nrow(v)} variable{?s}.",
    "*" = "{x$n_complete_cases} complete case{?s}; \\
           {fmt_pct(x$frac_incomplete_cases)} of rows have a missing value.",
    "*" = "{fmt_pct(x$frac_missing_cells)} of cells are missing.",
    "*" = "{nrow(incomplete)} variable{?s} with missing values."
  ))
  if (nrow(incomplete) > 0L) {
    out <- incomplete[order(-incomplete$pct_missing),
                      c("variable", "type", "n_missing", "pct_missing")]
    out$pct_missing <- fmt_pct(out$pct_missing)
    cli::cli_text("")
    print(out, row.names = FALSE)
  }
  invisible(x)
}
