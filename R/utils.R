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

check_flag <- function(x, arg, call = rlang::caller_env()) {
  if (!is.logical(x) || length(x) != 1L || is.na(x)) {
    cli::cli_abort("{.arg {arg}} must be {.code TRUE} or {.code FALSE}.", call = call)
  }
  invisible(x)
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

# Is a column one of the package's helper columns (Nelson-Aalen hazards
# and cause indicators)? They are predictors only and dropped from output.
is_helper_col <- function(x) {
  x == .na_col | startsWith(x, ".nelson_aalen_") | startsWith(x, ".event_")
}

# Cause indicators for competing risks, or NULL for a single 0/1 event.
# `event` may be 0/1 with a separate 0/1 `competing` indicator, or coded
# 0 = censored and 1, 2, ... (or a factor whose first level is censoring)
# for the causes.
survival_causes <- function(event, competing = NULL, event_name = "event",
                            competing_name = "competing",
                            call = rlang::caller_env()) {
  if (!is.null(competing)) {
    check_event(event, "event", call = call)
    check_event(competing, "competing", call = call)
    if (any(event == 1 & competing == 1)) {
      cli::cli_abort("A patient cannot have both the event and the competing event.",
                     call = call)
    }
    out <- list(as.integer(event == 1), as.integer(competing == 1))
    names(out) <- make.names(c(event_name, competing_name))
    return(out)
  }
  if (is.factor(event)) {
    if (nlevels(event) <= 2L) return(NULL)
    check_censor_first(event, "event", call = call)
    causes <- levels(event)[-1]
    out <- lapply(causes, function(k) as.integer(event == k))
    names(out) <- make.names(causes)
    return(out)
  }
  if (is.logical(event) || (is.numeric(event) && all(event %in% c(0, 1)))) return(NULL)
  if (!is.numeric(event) || any(event < 0) || any(event != round(event))) {
    cli::cli_abort(c(
      "{.arg event} must be 0/1, or 0 = censored and 1, 2, ... for competing causes.",
      "i" = "A factor whose first level is censoring also works."
    ), call = call)
  }
  causes <- sort(unique(event[event > 0]))
  out <- lapply(causes, function(k) as.integer(event == k))
  names(out) <- paste0("cause", causes)
  out
}

# Add the Nelson-Aalen helper columns: one all-cause hazard for a single
# event, or a cause-specific hazard and indicator per cause (Bartlett and
# Taylor 2016).
add_survival_helpers <- function(d, time, event, competing = NULL,
                                 call = rlang::caller_env()) {
  causes <- survival_causes(d[[event]], if (!is.null(competing)) d[[competing]],
                            event, competing %||% "competing", call = call)
  if (is.null(causes)) {
    d[[.na_col]] <- nelson_aalen(d[[time]], d[[event]])
    return(d)
  }
  for (k in names(causes)) {
    d[[paste0(".event_", k)]] <- causes[[k]]
    d[[paste0(".nelson_aalen_", k)]] <- nelson_aalen(d[[time]], causes[[k]])
  }
  d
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
