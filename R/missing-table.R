#' Table of missing data by treatment arm
#'
#' `mi_missing_table()` summarises missing data before imputation: for each
#' variable the number and percentage of patients with it missing, overall
#' and by arm, as a gtsummary table. With `pattern = TRUE` it adds the
#' missing-data patterns (which variables are missing together, as in
#' [mice::md.pattern()]), the most common first, with their frequency by
#' arm. Differences in missingness between arms are a reason to include the
#' treatment, the outcome and auxiliary variables in the imputation model.
#'
#' @param x A data frame, or a `mids` object (its original data are used).
#' @param by Name of the treatment (or other grouping) column; `NULL` for no
#'   split. Patients with a missing `by` are shown as `"Unknown"`.
#' @param include Names of the variables to summarise; all but `by` by
#'   default.
#' @param pattern Add the missing-data patterns?
#' @param max_patterns The most common patterns to show; the rest are
#'   grouped as `"Other patterns"`.
#' @param drop_complete Leave out variables with no missing values?
#' @return A `gtsummary` table (`tbl_summary`, or a `tbl_stack` with the
#'   patterns).
#' @export
#' @examples
#' mi_missing_table(miclin_cohort, by = "treated",
#'                  include = c("age", "sex", "bmi", "stage", "diabetes"))
#' mi_missing_table(miclin_cohort, by = "treated", pattern = TRUE,
#'                  include = c("age", "bmi", "stage"))
mi_missing_table <- function(x, by = NULL, include = NULL, pattern = FALSE,
                             max_patterns = 10L, drop_complete = FALSE) {
  d <- if (mice::is.mids(x)) x$data else x
  if (!is.data.frame(d)) {
    cli::cli_abort("{.arg x} must be a data frame or a {.cls mids} object.")
  }
  d <- as.data.frame(d)
  if (!is.null(by)) check_columns(by, d, "by")
  include <- include %||% setdiff(names(d), by)
  check_columns(include, d, "include")
  include <- setdiff(include, by)
  if (!length(include)) cli::cli_abort("{.arg include} has no variables.")
  check_flag(pattern, "pattern")
  check_flag(drop_complete, "drop_complete")
  check_count(max_patterns, "max_patterns", min = 1L)
  miss <- as.data.frame(lapply(d[include], is.na))
  names(miss) <- include
  if (drop_complete) {
    miss <- miss[, colSums(miss) > 0, drop = FALSE]
    if (!ncol(miss)) cli::cli_abort("No variable has missing values.")
  }
  vars <- names(miss)
  labels <- lapply(vars, function(v) {
    lab <- attr(d[[v]], "label", exact = TRUE)
    stats::as.formula(paste0("`", v, "` ~ ", deparse(lab %||% v)))
  })
  if (!is.null(by)) {
    g <- d[[by]]
    g <- if (is.factor(g)) addNA(g, ifany = TRUE) else factor(g, exclude = NULL)
    levels(g)[is.na(levels(g))] <- "Unknown"
    miss[[".by"]] <- g
  }
  tbl <- gtsummary::tbl_summary(
    miss, by = if (!is.null(by)) ".by", label = labels,
    type = gtsummary::everything() ~ "dichotomous",
    value = gtsummary::everything() ~ TRUE,
    statistic = gtsummary::everything() ~ "{n} ({p}%)",
    missing = "no"
  )
  if (!is.null(by)) tbl <- gtsummary::add_overall(tbl, last = FALSE)
  tbl <- gtsummary::modify_header(tbl, label = "**Variable**")
  tbl <- gtsummary::modify_footnote_header(
    tbl, "Patients with the variable missing, n (%)",
    columns = gtsummary::all_stat_cols()
  )
  if (!pattern) return(tbl)

  pat <- apply(as.matrix(miss[vars]), 1L, function(r) {
    if (!any(r)) "None (complete)" else paste(vars[r], collapse = ", ")
  })
  freq <- sort(table(pat), decreasing = TRUE)
  keep <- names(freq)[seq_len(min(max_patterns, length(freq)))]
  pat[!pat %in% keep] <- "Other patterns"
  lev <- c(keep, if (any(pat == "Other patterns")) "Other patterns")
  pd <- data.frame(pattern = factor(pat, levels = lev))
  if (!is.null(by)) pd$.by <- miss$.by
  ptbl <- gtsummary::tbl_summary(
    pd, by = if (!is.null(by)) ".by",
    label = list(pattern = "Missing-data pattern (variables missing)"),
    statistic = gtsummary::all_categorical() ~ "{n} ({p}%)", missing = "no"
  )
  if (!is.null(by)) ptbl <- gtsummary::add_overall(ptbl, last = FALSE)
  ptbl <- gtsummary::modify_header(ptbl, label = "**Variable**")
  gtsummary::tbl_stack(list(tbl, ptbl), group_header = c("Missing values", "Patterns"))
}
