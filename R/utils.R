# Internal helpers ---------------------------------------------------------

`%||%` <- function(x, y) if (is.null(x)) y else x

# Name of the helper column holding the Nelson-Aalen cumulative hazard.
.na_col <- ".nelson_aalen"

check_data_frame <- function(data, arg = "data", call = rlang::caller_env()) {
  if (!is.data.frame(data)) {
    cli::cli_abort(
      "{.arg {arg}} must be a data frame, not {.cls {class(data)[1]}}.",
      call = call
    )
  }
  if (nrow(data) == 0L) {
    cli::cli_abort("{.arg {arg}} has no rows.", call = call)
  }
  invisible(data)
}

check_columns <- function(cols, data, arg, call = rlang::caller_env()) {
  if (is.null(cols)) return(invisible(NULL))
  if (!is.character(cols)) {
    cli::cli_abort(
      "{.arg {arg}} must be a character vector of column names.",
      call = call
    )
  }
  missing_cols <- setdiff(cols, names(data))
  if (length(missing_cols) > 0L) {
    cli::cli_abort(
      c("{.arg {arg}} names column{?s} not found in the data:",
        "x" = "{.val {missing_cols}}"),
      call = call
    )
  }
  invisible(cols)
}

check_count <- function(x, arg, min = 1L, call = rlang::caller_env()) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || x < min ||
      x != round(x)) {
    cli::cli_abort(
      "{.arg {arg}} must be a single whole number of at least {min}.",
      call = call
    )
  }
  invisible(as.integer(x))
}


# Convert character and logical columns to factors, as mice expects.
# Returns the converted data and the names of converted columns.
prepare_data <- function(data, skip = character()) {
  converted <- character()
  for (v in setdiff(names(data), skip)) {
    x <- data[[v]]
    if (is.character(x) || is.logical(x)) {
      data[[v]] <- factor(x)
      converted <- c(converted, v)
    }
  }
  list(data = data, converted = converted)
}

# Nelson-Aalen cumulative hazard at each subject's own time.
nelson_aalen <- function(time, event) {
  fit <- survival::survfit(survival::Surv(time, event) ~ 1)
  stats::stepfun(fit$time, c(0, fit$cumhaz))(time)
}

check_event <- function(event, arg = "event", call = rlang::caller_env()) {
  ok <- is.logical(event) ||
    (is.numeric(event) && all(event[!is.na(event)] %in% c(0, 1)))
  if (!ok) {
    cli::cli_abort(
      "{.arg {arg}} must be coded 0/1 or TRUE/FALSE.",
      call = call
    )
  }
  invisible(event)
}

fmt_pct <- function(x, digits = 1) {
  paste0(formatC(100 * x, format = "f", digits = digits), "%")
}
