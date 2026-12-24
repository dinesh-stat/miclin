#' Summary table for multiply imputed data
#'
#' `tbl_summary_mi()` makes a baseline table from a `mids` object. It looks
#' and behaves like [gtsummary::tbl_summary()] on complete data, so
#' `modify_*()`, `bold_labels()`, `add_overall()`, `add_n()`, `tbl_merge()`
#' and `as_gt()` keep working.
#'
#' The table is built in three steps:
#'
#' 1. [gtsummary::tbl_summary()] runs on each completed dataset, giving one
#'    analysis results data set (ARD) per imputation with the same statistic
#'    definitions, types, digits and levels.
#' 2. The ARDs are pooled: counts, percentages, means and other statistics
#'    are averaged over the `m` imputations; standard deviations are pooled as
#'    the square root of the mean variance; medians, quartiles, other
#'    percentiles, minima and maxima come from the stacked imputed data
#'    (`pool_quantiles = "stacked"`) or are averaged (`"average"`).
#' 3. The pooled cells replace the cells of a `tbl_summary()` template, so
#'    layout, headers and styling are exactly those of `tbl_summary()`. The
#'    template is the original (unimputed) data when `missing = "original"`
#'    and the first imputation otherwise.
#'
#' Averaged counts can be fractional. They are shown rounded to whole
#' numbers, and percentages are averaged from the unrounded values.
#'
#' Conventions, stated in the table footnote: in tables of observed data the
#' percentages are of patients with a known value (the Unknown row is
#' excluded from the denominator); after imputation they are of all
#' patients. Numbers are rounded half up (as [gtsummary::style_number()]
#' does). No small-cell suppression is applied: suppress small counts
#' yourself before sharing tables outside the study team. Factor levels
#' with no patients in the data or any imputation are dropped unless
#' `keep_empty_levels = TRUE`.
#'
#' @param data A `mids` or `mi_mids` object, or a matched or weighted
#'   object from [mi_match()] or [mi_weight()]. For the latter, statistics are
#'   weighted with the matching or balancing weights (via
#'   [gtsummary::tbl_svysummary()], which needs the 'survey' package),
#'   averaged over imputations; medians and other quantiles are averaged
#'   per imputation; no Unknown rows are shown; include defaults to the
#'   covariates of the propensity score model; and show = "both" puts the
#'   unweighted imputed data ("Before") next to the matched or weighted data
#'   ("After matching" or "After weighting").
#' @param by Optional name of a column to stratify by, typically the
#'   treatment. It must have no missing values.
#' @param include Character vector of columns to summarise. Defaults to every
#'   column except `by`, the helper column `.nelson_aalen` and, for an
#'   `mi_mids` object, the identifier, time, event and excluded columns of
#'   its plan.
#' @param statistic,digits,label,type,value,sort Passed to
#'   [gtsummary::tbl_summary()]; see there.
#' @param percent One of `"column"`, `"row"` or `"cell"`.
#' @param missing `"original"` (the default) adds the usual "Unknown" rows
#'   with the number missing in the original data; `"no"` shows none.
#' @param show `"imputed"` (the default) shows pooled statistics;
#'   `"observed"` returns `tbl_summary()` of the original data; `"both"`
#'   merges the two side by side under the spanning headers "Observed" and
#'   "Imputed (m = ...)".
#' @param keep_empty_levels Keep factor levels with no patients in the data
#'   or any imputation? With `TRUE` they are shown as "0 (0%)" rows, as
#'   [gtsummary::tbl_summary()] does; by default they are dropped. Not used
#'   after matching or weighting.
#' @param drop_empty_levels Deprecated: use `keep_empty_levels`
#'   (`drop_empty_levels = FALSE` is `keep_empty_levels = TRUE`). Still
#'   accepted, with a warning.
#' @param pool_quantiles How to pool medians, percentiles, minima and maxima:
#'   `"stacked"` computes them on all imputations stacked together,
#'   `"average"` averages the per-imputation values.
#'
#' @return For `show = "imputed"`, an object of class
#'   `c("tbl_summary_mi", "tbl_summary", "gtsummary")`. For `"observed"`, a
#'   `tbl_summary`. For `"both"`, a `tbl_merge`.
#' @seealso [add_p_mi()] for p-values pooled over imputations.
#' @export
#' @examples
#' \donttest{
#' imp <- mi_impute(miclin_cohort, treatment = "treated", time = "time",
#'                  event = "event", id = "id", m_rule = "fixed", m = 5,
#'                  seed = 1, check = FALSE)
#' tbl <- tbl_summary_mi(imp, by = "treated",
#'                       include = c("age", "sex", "bmi", "smoking", "crp"))
#' tbl
#'
#' tbl |>
#'   gtsummary::add_overall() |>
#'   add_p_mi() |>
#'   gtsummary::bold_labels()
#'
#' tbl_summary_mi(imp, by = "treated", include = c("bmi", "smoking"),
#'                show = "both")
#' }
tbl_summary_mi <- function(data, by = NULL, include = NULL, statistic = NULL,
                           digits = NULL, label = NULL, type = NULL,
                           value = NULL, sort = NULL,
                           percent = c("column", "row", "cell"),
                           missing = c("original", "no"),
                           show = c("imputed", "observed", "both"),
                           pool_quantiles = c("stacked", "average"),
                           keep_empty_levels = FALSE, drop_empty_levels = NULL) {
  drop_empty_levels <- resolve_empty_levels(keep_empty_levels, drop_empty_levels,
                                            keep_given = !missing(keep_empty_levels))
  percent <- rlang::arg_match(percent)
  missing <- rlang::arg_match(missing)
  show <- rlang::arg_match(show)
  pool_quantiles <- rlang::arg_match(pool_quantiles)
  if (is.data.frame(data)) {
    return(tbl_summary_df(
      data, by = by, include = include, statistic = statistic,
      digits = digits, label = label, type = type, value = value,
      sort = sort, percent = percent, missing = missing,
      drop_empty_levels = drop_empty_levels
    ))
  }
  if (is_causal(data)) {
    return(tbl_summary_causal(
      data, by = by, include = include, statistic = statistic,
      digits = digits, label = label, type = type, value = value,
      sort = sort, percent = percent, show = show
    ))
  }
  check_mids(data)

  obs <- data$data
  check_columns(by, obs, "by")
  if (length(by) > 1L) {
    cli::cli_abort("{.arg by} must be a single column name.")
  }
  if (!is.null(by) && anyNA(obs[[by]])) {
    cli::cli_abort(c(
      "{.arg by} must have no missing values.",
      "x" = "{.val {by}} has {sum(is.na(obs[[by]]))} missing value{?s}."
    ))
  }
  include <- include %||% default_include(data, by)
  check_columns(include, obs, "include")
  include <- setdiff(include, by)
  include <- include[!is_helper_col(include)]
  if (length(include) == 0L) {
    cli::cli_abort("No variables left to summarise.")
  }
  cols <- c(by, include)
  obs <- obs[, cols, drop = FALSE]
  obs_missing <- if (missing == "original") "ifany" else "no"

  args <- list(by = by, include = include, statistic = statistic,
               digits = digits, label = label, type = type, value = value,
               sort = sort, percent = percent)
  args <- args[!vapply(args, is.null, logical(1))]

  completed <- lapply(seq_len(data$m), function(i) complete_cols(data, i, cols))
  # Factor levels with no patient in the data or any imputation would show
  # as empty rows ("0 (0%)"): drop them everywhere.
  if (drop_empty_levels) {
    keep <- used_levels(c(list(obs), completed))
    obs <- set_levels(obs, keep)
    completed <- lapply(completed, set_levels, keep = keep)
  }

  if (show == "observed") {
    return(observed_note(summary_tbl(obs, args, missing = obs_missing)))
  }

  # Imputation 1 fixes the types, levels, statistics and digits; every other
  # table reuses these resolved settings so the ARDs line up.
  first <- summary_tbl(completed[[1]], args, missing = "no")
  resolved <- first$inputs
  resolved$data <- NULL
  resolved$missing <- NULL

  ards <- c(
    list(first$cards$tbl_summary),
    lapply(completed[-1], function(d) {
      summary_tbl(d, resolved, missing = "no")$cards$tbl_summary
    })
  )
  stacked <- NULL
  if (pool_quantiles == "stacked" && data$m > 1L) {
    stacked <- summary_tbl(do.call(rbind, completed), resolved,
                           missing = "no")$cards$tbl_summary
  }
  pooled <- pool_ards(ards, stacked)

  # do.call() passes `by` and `include` as values, not as symbols that
  # tidyselect would treat as external vectors.
  rendered <- do.call(gtsummary::tbl_ard_summary, list(
    cards = pooled, by = by, statistic = resolved$statistic,
    type = resolved$type, missing = "no", include = include
  ))

  template <- if (missing == "original") {
    summary_tbl(obs, resolved, missing = "ifany")
  } else {
    first
  }
  x <- splice_stats(template, rendered)
  x$cards$tbl_summary <- pooled
  x$inputs$data <- data
  x$inputs_mi <- list(data = data, by = by, include = include,
                      statistic = statistic, digits = digits, label = label,
                      type = type, value = value, sort = sort,
                      percent = percent, missing = missing,
                      pool_quantiles = pool_quantiles)
  x$call_list <- list(tbl_summary_mi = match.call())
  class(x) <- c("tbl_summary_mi", setdiff(class(x), "tbl_summary_mi"))

  note <- paste0("Statistics averaged over m = ", data$m, " imputations",
                 if (!is.null(stacked)) {
                   "; medians, percentiles and ranges from the stacked imputed data"
                 },
                 if (any(x$table_body$row_type == "missing")) {
                   paste0("; Unknown = number missing in the original data, before ",
                          "imputation; percentages are of all patients, as every ",
                          "value is filled in after imputation")
                 },
                 ". ", rounding_note())
  x <- gtsummary::modify_source_note(x, note)

  if (show == "both") {
    observed <- observed_note(summary_tbl(obs, resolved, missing = obs_missing))
    return(merge_parts(
      list(observed, x),
      c("**Observed**", paste0("**Imputed (m = ", data$m, ")**"))
    ))
  }
  x
}

check_mids <- function(x, arg = "data", call = rlang::caller_env()) {
  if (!mice::is.mids(x)) {
    cli::cli_abort(
      "{.arg {arg}} must be a {.cls mids} object, not {.cls {class(x)[1]}}.",
      call = call
    )
  }
  invisible(x)
}

default_include <- function(imp, by) {
  drop <- c(by, names(imp$data)[is_helper_col(names(imp$data))])
  plan <- attr(imp, "mi_plan")
  if (!is.null(plan)) {
    r <- plan$roles
    drop <- c(drop, r$id, r$time, r$event, r$exclude)
  }
  setdiff(names(imp$data), drop)
}

# Completed data for one imputation, keeping the column attributes (such as
# variable labels) of the original data.
complete_cols <- function(imp, i, cols) {
  d <- mice::complete(imp, action = i)[, cols, drop = FALSE]
  for (v in cols) {
    lab <- attr(imp$data[[v]], "label", exact = TRUE)
    if (!is.null(lab)) attr(d[[v]], "label") <- lab
  }
  d
}

# Levels of each factor that occur in at least one of the data sets.
used_levels <- function(datasets) {
  d1 <- datasets[[1]]
  facs <- names(d1)[vapply(d1, is.factor, logical(1))]
  stats::setNames(lapply(facs, function(v) {
    seen <- unique(unlist(lapply(datasets, function(d) as.character(d[[v]]))))
    levels(d1[[v]])[levels(d1[[v]]) %in% seen]
  }), facs)
}

set_levels <- function(d, keep) {
  for (v in names(keep)) {
    lab <- attr(d[[v]], "label", exact = TRUE)
    d[[v]] <- factor(d[[v]], levels = keep[[v]], ordered = is.ordered(d[[v]]))
    if (!is.null(lab)) attr(d[[v]], "label") <- lab
  }
  d
}

rounding_note <- function() {
  "Percentages are rounded half up; no small-cell suppression is applied."
}

# Conventions of a table of observed (unimputed) data.
observed_note <- function(x) {
  unknown <- any(x$table_body$row_type == "missing")
  gtsummary::modify_source_note(x, paste0(
    if (unknown) "Percentages are of patients with a known value (Unknown excluded). " else "",
    rounding_note()
  ))
}

summary_tbl <- function(data, args, missing) {
  args$data <- data
  args$missing <- missing
  do.call(gtsummary::tbl_summary, args)
}

# One string per ARD row identifying its group, variable, level and statistic.
ard_key <- function(ard) {
  cols <- c(grep("^group[0-9]+(_level)?$", names(ard), value = TRUE),
            "variable", "variable_level", "context", "stat_name")
  cols <- intersect(cols, names(ard))
  parts <- lapply(cols, function(col) {
    x <- ard[[col]]
    if (is.list(x)) {
      vapply(x, function(e) paste(format(e), collapse = "\u001f"), character(1))
    } else {
      as.character(x)
    }
  })
  do.call(paste, c(parts, sep = "\u001e"))
}

is_scalar_number <- function(x) is.numeric(x) && length(x) == 1L

# Pool a list of ARDs with identical structure. `stacked`, if given, is the
# ARD of the stacked imputed data and supplies quantile-type statistics.
pool_ards <- function(ards, stacked = NULL) {
  base <- ards[[1]]
  key <- ard_key(base)
  numeric_row <- vapply(base$stat, is_scalar_number, logical(1))

  vals <- vapply(ards, function(a) {
    s <- a$stat[match(key, ard_key(a))]
    vapply(s, function(e) if (is_scalar_number(e)) as.numeric(e) else NA_real_,
           numeric(1))
  }, numeric(length(key)))
  vals <- matrix(vals, nrow = length(key))

  name <- base$stat_name
  pooled <- rowMeans(vals, na.rm = TRUE)
  is_sd <- name == "sd"
  pooled[is_sd] <- sqrt(rowMeans(vals[is_sd, , drop = FALSE]^2, na.rm = TRUE))

  if (!is.null(stacked)) {
    is_q <- name %in% c("median", "min", "max") | grepl("^p[0-9]+$", name)
    s <- stacked$stat[match(key, ard_key(stacked))]
    s <- vapply(s, function(e) if (is_scalar_number(e)) as.numeric(e) else NA_real_,
                numeric(1))
    use <- is_q & !is.na(s)
    pooled[use] <- s[use]
  }
  pooled[is.nan(pooled)] <- NA_real_

  base$stat[numeric_row] <- as.list(pooled[numeric_row])
  base
}

# Copy the statistic cells of `rendered` into `template`, row by row. Missing
# ("Unknown") rows of the template are kept as they are.
splice_stats <- function(template, rendered) {
  row_key <- function(tb) {
    paste(tb$variable, tb$row_type,
          ifelse(tb$row_type == "level", tb$label, ""), sep = "\u001e")
  }
  tb <- template$table_body
  rb <- rendered$table_body
  stat_cols <- grep("^stat_[0-9]+$", names(tb), value = TRUE)
  idx <- match(row_key(tb), row_key(rb))
  rows <- tb$row_type != "missing"
  if (anyNA(idx[rows]) || !all(stat_cols %in% names(rb))) {
    cli::cli_abort(
      "Internal error: the pooled table does not line up with the template.",
      .internal = TRUE
    )
  }
  for (col in stat_cols) {
    tb[[col]][rows] <- rb[[col]][idx[rows]]
  }
  template$table_body <- tb
  template
}

#' gtsummary methods for `tbl_summary_mi` tables
#'
#' These methods keep [gtsummary::add_overall()], [gtsummary::add_n()] and
#' [gtsummary::add_p()] correct for tables made by [tbl_summary_mi()].
#'
#' * `add_overall()` adds a column pooled over imputations without `by`.
#' * `add_n()` adds the number of non-missing values per variable *in the
#'   original data*, before imputation. `statistic` may use `{N_obs}`,
#'   `{N_miss}`, `{N_nonmiss}`, `{p_miss}` and `{p_nonmiss}`.
#' * `add_p()` works for tables of a data frame; for imputed or weighted
#'   tables it errors and points to [add_p_mi()] or [add_smd_mi()].
#'
#' @param x A `tbl_summary_mi` object.
#' @param last If `TRUE`, put the new column last.
#' @param col_label Column header, as in gtsummary.
#' @param statistic,digits For `add_overall()`: optional replacements for the
#'   statistics and digits of the overall column. For `add_n()`: a glue-style
#'   string.
#' @param footnote For `add_n()`: add a footnote to the column header.
#' @param ... Not used.
#' @return A `tbl_summary_mi` object.
#' @name tbl_summary_mi_methods
#' @examples
#' \donttest{
#' imp <- mi_impute(miclin_cohort, treatment = "treated", time = "time",
#'                  event = "event", id = "id", m_rule = "fixed", m = 3,
#'                  seed = 1, check = FALSE)
#' tbl_summary_mi(imp, by = "treated", include = c("bmi", "smoking")) |>
#'   gtsummary::add_overall() |>
#'   gtsummary::add_n()
#' }
NULL

#' @rdname tbl_summary_mi_methods
#' @exportS3Method gtsummary::add_overall
add_overall.tbl_summary_mi <- function(x, last = FALSE,
                                       col_label = "**Overall**  \nN = {style_number(N)}",
                                       statistic = NULL, digits = NULL, ...) {
  rlang::check_dots_empty()
  if ("add_overall" %in% names(x$call_list)) {
    cli::cli_abort("{.fn add_overall} has already been called on this table.")
  }
  args <- x$inputs_mi
  if (is.null(args$by)) {
    cli::cli_inform(c(
      "Cannot add an overall column to a table without {.arg by}.",
      "i" = "Returning the table unchanged."
    ))
    return(x)
  }
  args <- args[intersect(names(args), names(formals(tbl_summary_mi)))]
  args$by <- NULL
  args$show <- "imputed"
  if (!is.null(statistic)) args$statistic <- statistic
  if (!is.null(digits)) args$digits <- digits
  overall <- do.call(tbl_summary_mi, args)

  id_cols <- c("row_type", "variable", "label")
  if (!identical(as.data.frame(x$table_body[id_cols]),
                 as.data.frame(overall$table_body[id_cols]))) {
    cli::cli_abort(c(
      "The overall column cannot be added.",
      "i" = "Have the variable labels changed since {.fn tbl_summary_mi}?"
    ))
  }
  x$cards$add_overall <- overall$cards$tbl_summary
  x$table_body$stat_0 <- overall$table_body$stat_0
  for (style in names(x$table_styling)) {
    s <- overall$table_styling[[style]]
    if (is.data.frame(s) && "column" %in% names(s)) {
      rows <- s[s$column %in% "stat_0", , drop = FALSE]
      if (nrow(rows) > 0L) {
        x$table_styling[[style]] <- dplyr::bind_rows(x$table_styling[[style]], rows)
      }
    }
  }
  if (!isTRUE(last)) {
    x$table_body <- dplyr::relocate(x$table_body, "stat_0", .before = "stat_1")
  }
  x <- gtsummary::modify_header(x, stat_0 = col_label)
  x$call_list$add_overall <- match.call()
  x
}

#' @rdname tbl_summary_mi_methods
#' @exportS3Method gtsummary::add_n
add_n.tbl_summary_mi <- function(x, statistic = "{N_nonmiss}",
                                 col_label = "**N**", footnote = FALSE,
                                 last = FALSE, ...) {
  rlang::check_dots_empty()
  if (!is.character(statistic) || length(statistic) != 1L) {
    cli::cli_abort("{.arg statistic} must be a single string.")
  }
  obs <- x$inputs_mi$observed %||% x$inputs_mi$data$data
  vars <- x$inputs_mi$include
  stats <- lapply(vars, function(v) {
    n_miss <- sum(is.na(obs[[v]]))
    n <- nrow(obs)
    c(N_obs = gtsummary::style_number(n),
      N_miss = gtsummary::style_number(n_miss),
      N_nonmiss = gtsummary::style_number(n - n_miss),
      p_miss = gtsummary::style_percent(n_miss / n, suffix = "%"),
      p_nonmiss = gtsummary::style_percent(1 - n_miss / n, suffix = "%"))
  })
  names(stats) <- vars
  fields <- regmatches(statistic, gregexpr("\\{[^}]+\\}", statistic))[[1]]
  fields <- gsub("[{}]", "", fields)
  bad <- setdiff(fields, names(stats[[1]]))
  if (length(fields) == 0L || length(bad) > 0L) {
    cli::cli_abort(c(
      "{.arg statistic} must use only {.val {names(stats[[1]])}} in braces.",
      "x" = if (length(bad)) "Unknown: {.val {bad}}." else "No fields found."
    ))
  }
  n_col <- vapply(vars, function(v) {
    out <- statistic
    for (f in fields) out <- gsub(paste0("{", f, "}"), stats[[v]][[f]], out, fixed = TRUE)
    out
  }, character(1))

  x <- gtsummary::modify_table_body(x, function(tb) {
    tb$n <- ifelse(tb$row_type == "label", unname(n_col[tb$variable]), NA_character_)
    if (!isTRUE(last)) tb <- dplyr::relocate(tb, "n", .after = "label")
    tb
  })
  x <- gtsummary::modify_header(x, n = col_label)
  if (isTRUE(footnote)) {
    x <- gtsummary::modify_footnote_header(
      x, footnote = "Counts in the original data, before imputation",
      columns = "n"
    )
  }
  x$call_list$add_n <- match.call()
  x
}

#' @rdname tbl_summary_mi_methods
#' @exportS3Method gtsummary::add_p
add_p.tbl_summary_mi <- function(x, ...) {
  if (is.data.frame(x$inputs_mi$data) && !isTRUE(x$inputs_mi$weighted)) {
    class(x) <- setdiff(class(x), "tbl_summary_mi")
    return(gtsummary::add_p(x, ...))
  }
  cli::cli_abort(c(
    "{.fn add_p} would ignore the imputations.",
    "i" = "Use {.fn add_p_mi} for p-values pooled over imputations."
  ))
}

#' Add p-values pooled over imputations
#'
#' `add_p_mi()` adds a p-value column to a [tbl_summary_mi()] table with a
#' binary `by` variable. For each summarised variable it fits, in each
#' imputed dataset, a logistic regression of `by` on the variable and pools
#' the comparison with the intercept-only model by Rubin's rules:
#' `pool = "D1"` uses the multivariate Wald test [mice::D1()], `"D2"` pools
#' the chi-square statistics with [mice::D2()]. When a variable carries no
#' missing information (for example, it was fully observed) the test uses an
#' F distribution with infinite denominator degrees of freedom. Pooling needs
#' the 'mitml' package.
#'
#' @param x A `tbl_summary_mi` table with a binary `by` variable.
#' @param test Reserved for future use; must be `NULL`.
#' @param pool `"D1"` (the default) or `"D2"`.
#' @return `x` with a `p.value` column.
#' @export
#' @examples
#' \donttest{
#' imp <- mi_impute(miclin_cohort, treatment = "treated", time = "time",
#'                  event = "event", id = "id", m_rule = "fixed", m = 5,
#'                  seed = 1, check = FALSE)
#' tbl_summary_mi(imp, by = "treated", include = c("age", "bmi", "smoking")) |>
#'   add_p_mi()
#' }
add_p_mi <- function(x, test = NULL, pool = c("D1", "D2")) {
  if (!inherits(x, "tbl_summary_mi")) {
    cli::cli_abort("{.arg x} must be a table from {.fn tbl_summary_mi}.")
  }
  if (!is.null(test)) {
    cli::cli_abort("{.arg test} must be {.code NULL} in this version of miclin.")
  }
  pool <- rlang::arg_match(pool)
  rlang::check_installed("mitml", reason = "to pool tests with mice::D1() and mice::D2().")
  if ("add_p_mi" %in% names(x$call_list)) {
    cli::cli_abort("{.fn add_p_mi} has already been called on this table.")
  }
  if (isTRUE(x$inputs_mi$weighted)) {
    cli::cli_abort(c(
      "{.fn add_p_mi} does not test matched or weighted tables.",
      "i" = "P-values do not measure balance; use {.fn add_smd_mi} instead."
    ))
  }
  imp <- x$inputs_mi$data
  if (!mice::is.mids(imp)) {
    cli::cli_abort(c(
      "{.fn add_p_mi} is for imputed data.",
      "i" = "For a data frame use {.fn gtsummary::add_p}."
    ))
  }
  by <- x$inputs_mi$by
  if (is.null(by)) {
    cli::cli_abort("{.fn add_p_mi} needs a table made with {.arg by}.")
  }
  by_x <- imp$data[[by]]
  lv <- if (is.factor(by_x)) levels(droplevels(by_x)) else sort(unique(by_x))
  if (length(lv) != 2L) {
    cli::cli_abort(c(
      "{.fn add_p_mi} supports only a binary {.arg by} variable.",
      "x" = "{.val {by}} has {length(lv)} level{?s}."
    ))
  }
  if (imp$m < 2L) {
    cli::cli_abort("{.fn add_p_mi} needs at least 2 imputations.")
  }
  vars <- x$inputs_mi$include
  completed <- lapply(seq_len(imp$m), function(i) mice::complete(imp, action = i))
  p <- vapply(vars, function(v) pooled_p(completed, by, lv[2], v, pool),
              numeric(1))

  x <- gtsummary::modify_table_body(x, function(tb) {
    tb$p.value <- ifelse(tb$row_type == "label", unname(p[tb$variable]),
                         NA_real_)
    tb
  })
  x <- gtsummary::modify_header(x, p.value = "**p-value**")
  x <- gtsummary::modify_fmt_fun(
    x, p.value = gtsummary::label_style_pvalue(digits = 1)
  )
  method <- if (pool == "D1") "pooled Wald test (D1)" else "pooled likelihood ratio chi-square (D2)"
  x <- gtsummary::modify_footnote_header(
    x,
    footnote = paste0("Logistic regression of ", by, " on each variable; ",
                      method, " over ", imp$m, " imputations"),
    columns = "p.value"
  )
  x$call_list$add_p_mi <- match.call()
  x
}

pooled_p <- function(completed, by, event_level, v, pool) {
  fit <- function(d, null) {
    dd <- data.frame(.y = as.integer(d[[by]] == event_level), .x = d[[v]])
    f <- if (null) .y ~ 1 else .y ~ .x
    stats::glm(f, family = stats::binomial(), data = dd)
  }
  fit1 <- mice::as.mira(lapply(completed, fit, null = FALSE))
  fit0 <- mice::as.mira(lapply(completed, fit, null = TRUE))
  res <- if (pool == "D1") mice::D1(fit1, fit0) else mice::D2(fit1, fit0)
  r <- res$result[1, ]
  # With no missing information (a fully observed variable, or identical
  # imputations) the denominator df is infinite and mice returns NaN.
  if (!is.finite(r[["df2"]])) {
    return(stats::pf(r[["F.value"]], r[["df1"]], Inf, lower.tail = FALSE))
  }
  unname(r[["P(>F)"]])
}

# keep_empty_levels is the argument; drop_empty_levels its deprecated
# opposite. Returns whether to drop empty levels.
resolve_empty_levels <- function(keep, drop, keep_given, call = rlang::caller_env()) {
  check_flag(keep, "keep_empty_levels", call = call)
  if (is.null(drop)) return(!keep)
  check_flag(drop, "drop_empty_levels", call = call)
  if (keep_given && keep == drop) {
    cli::cli_abort("{.arg keep_empty_levels} and {.arg drop_empty_levels} disagree; give {.arg keep_empty_levels} only.",
                   call = call)
  }
  cli::cli_warn(c("{.arg drop_empty_levels} is deprecated; use {.code keep_empty_levels = {!drop}}."),
                class = c("miclin_deprecated", "deprecatedWarning"), call = call)
  drop
}
