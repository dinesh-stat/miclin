#' Inverse probability weights for missingness, selection and censoring
#'
#' Helpers for the other common inverse probability weights. Each returns a
#' numeric vector with one weight per row of `data` (zero for rows that do
#' not contribute), which can be passed to [mi_model()] through its
#' `weights` argument, or multiplied with treatment weights by
#' [combine_weights()].
#'
#' * `ipmw_weights()`: inverse probability of **missingness** weights for a
#'   complete-case analysis. A logistic model of being a complete case on
#'   fully observed predictors gives \eqn{p_i}; complete cases get
#'   \eqn{1 / p_i} (times the share of complete cases when stabilized) and
#'   incomplete cases get 0.
#' * `ipsw_weights()`: inverse probability of **selection** (sampling)
#'   weights. `data` stacks the analysed sample (`selection` = 1) and the
#'   target population (`selection` = 0). With `target = "population"`
#'   sample members get the odds \eqn{(1 - p_i) / p_i}, which transports
#'   results to the target rows; with `target = "all"` they get
#'   \eqn{1 / p_i}, which generalises to sample and target together. Rows
#'   not in the sample get 0.
#' * `ipcw_weights()`: inverse probability of **censoring** weights at fixed
#'   horizons. For a horizon \eqn{t}, a patient with an event at
#'   \eqn{T_i \le t} gets \eqn{1 / G(T_i^-)}, a patient still followed at
#'   \eqn{t} (\eqn{T_i > t}) gets \eqn{1 / G(t)}, and a patient censored at
#'   or before \eqn{t} gets 0. \eqn{G} is the probability of remaining
#'   uncensored, estimated by Kaplan-Meier (`method = "km"`, no covariates)
#'   or by a Cox model of censoring on the covariates in `formula`
#'   (`method = "cox"`). These weights give unbiased estimates for binary
#'   "event by \eqn{t}" outcomes, for example with
#'   `mi_model(..., family = "logistic", weights = ...)`. For time-varying
#'   weights over the whole follow-up, for survival curves and Cox models,
#'   use [ipcw_split()].
#'
#' @param data A data frame.
#' @param formula A one-sided formula `~ predictors` for the model of
#'   missingness, selection or censoring. The predictors must be fully
#'   observed.
#' @param complete For `ipmw_weights()`: the name of a logical or 0/1 column
#'   that marks the complete cases, or `NULL` to use
#'   [stats::complete.cases()] over all columns.
#' @param selection For `ipsw_weights()`: name of the 0/1 column that is 1
#'   for members of the analysed sample.
#' @param target For `ipsw_weights()`: `"population"` or `"all"`.
#' @param stabilize Multiply the weights by the marginal probability, so they
#'   average about 1 over the contributing rows.
#' @param time,event For `ipcw_weights()`: names of the follow-up time and
#'   0/1 event columns.
#' @param times For `ipcw_weights()`: one or more horizons.
#' @param method For `ipcw_weights()`: `"km"` or `"cox"`.
#'
#' @return `ipmw_weights()` and `ipsw_weights()`: a numeric vector.
#'   `ipcw_weights()`: a numeric vector for one horizon, or a matrix with one
#'   column per horizon.
#' @name ip_weights
#' @examples
#' d <- miclin_cohort
#' d$w_miss <- ipmw_weights(d, ~ age + sex + stage + treated)
#' summary(d$w_miss[d$w_miss > 0])
#'
#' d$w_cens <- ipcw_weights(d, "time", "event", times = 3)
#' d$event3 <- as.integer(d$event == 1 & d$time <= 3)
#' w <- combine_weights(d$w_miss, d$w_cens)
#' summary(w[w > 0])
NULL

#' @rdname ip_weights
#' @export
ipmw_weights <- function(data, formula, complete = NULL, stabilize = TRUE) {
  check_data_frame(data)
  check_one_sided(formula)
  r <- if (is.null(complete)) {
    stats::complete.cases(data)
  } else {
    check_columns(complete, data, "complete")
    as.logical(data[[complete]])
  }
  if (anyNA(r) || all(r) || !any(r)) {
    cli::cli_abort("The complete-case indicator must be TRUE/FALSE with both values present.")
  }
  p <- fit_probability(data, formula, as.integer(r))
  w <- ifelse(r, 1 / p, 0)
  if (stabilize) w <- w * mean(r)
  w
}

#' @rdname ip_weights
#' @export
ipsw_weights <- function(data, formula, selection,
                         target = c("population", "all"), stabilize = FALSE) {
  check_data_frame(data)
  check_one_sided(formula)
  target <- rlang::arg_match(target)
  check_columns(selection, data, "selection")
  s <- data[[selection]]
  if (!all(s %in% c(0, 1)) || length(unique(s)) != 2L) {
    cli::cli_abort("{.arg selection} must be a 0/1 column with both values present.")
  }
  p <- fit_probability(data, formula, s)
  w <- if (target == "population") (1 - p) / p else 1 / p
  w[s == 0] <- 0
  if (stabilize) {
    w <- w * if (target == "population") mean(s) / mean(1 - s) else mean(s)
  }
  w
}

#' @rdname ip_weights
#' @export
ipcw_weights <- function(data, time, event, formula = ~1, times,
                         method = c("km", "cox")) {
  check_data_frame(data)
  check_columns(c(time, event), data, "time/event")
  check_one_sided(formula)
  method <- rlang::arg_match(method)
  if (missing(times) || !is.numeric(times) || anyNA(times)) {
    cli::cli_abort("{.arg times} must be one or more numeric horizons.")
  }
  tt <- data[[time]]
  ev <- data[[event]]
  check_event(ev)
  ev <- as.integer(ev)
  cens <- 1L - ev
  has_covs <- length(all.vars(formula)) > 0L
  if (method == "km" && has_covs) {
    cli::cli_warn(c(
      "{.code method = \"km\"} ignores the covariates in {.arg formula}.",
      "i" = "Use {.code method = \"cox\"} for a covariate model of censoring."
    ))
  }

  G <- censoring_survival(data, tt, cens, formula, method)
  out <- vapply(times, function(t) {
    event_before <- tt <= t & ev == 1L
    at_risk <- tt > t
    w <- numeric(length(tt))
    w[event_before] <- 1 / G(tt, left = TRUE)[event_before]
    w[at_risk] <- 1 / G(rep(t, length(tt)), left = FALSE)[at_risk]
    w[!is.finite(w)] <- 0
    w
  }, numeric(nrow(data)))
  if (length(times) == 1L) {
    out <- as.vector(out)
  } else {
    out <- matrix(out, nrow = nrow(data))
    colnames(out) <- paste0("t", format(times))
  }
  out
}

# The probability of remaining uncensored, G_i(s), for each patient i at a
# time s of their own: the left limit G_i(s-) when `left = TRUE`, the value
# at s otherwise. Kaplan-Meier of censoring, or a Cox model of censoring on
# the covariates of `formula`.
censoring_survival <- function(data, tt, cens, formula, method) {
  has_covs <- length(all.vars(formula)) > 0L
  if (method == "km" || !has_covs) {
    fit <- survival::survfit(survival::Surv(tt, cens) ~ 1)
    return(function(s, left, rows = NULL) {
      stats::stepfun(fit$time, c(1, fit$surv), right = left)(s)
    })
  }
  d <- data
  d$.time <- tt
  d$.cens <- cens
  f <- stats::update(formula, survival::Surv(.time, .cens) ~ .)
  environment(f) <- environment()
  fit <- survival::coxph(f, data = d)
  bh <- survival::basehaz(fit, centered = FALSE)
  risk <- exp(stats::predict(fit, type = "lp", reference = "zero"))
  function(s, left, rows = seq_along(risk)) {
    h0 <- stats::stepfun(bh$time, c(0, bh$hazard), right = left)(s)
    exp(-h0 * risk[rows])
  }
}

#' Time-varying inverse probability of censoring weights
#'
#' `ipcw_split()` extends [ipcw_weights()] from fixed horizons to whole
#' follow-up: it splits each patient's follow-up into intervals (counting
#' process, or start-stop, format) and gives each interval the weight
#' \eqn{1 / G_i(t^-)}, where \eqn{t} is the end of the interval and
#' \eqn{G_i} the probability of patient \eqn{i} remaining uncensored,
#' estimated by Kaplan-Meier (`method = "km"`) or by a Cox model of censoring
#' on the covariates in `formula` (`method = "cox"`). Weighted Kaplan-Meier
#' curves and Cox models fitted to the result correct for censoring that
#' depends on those covariates, as long as they are measured at baseline
#' (Robins and Finkelstein 2000).
#'
#' With `times = NULL` the follow-up is split at every distinct event time,
#' so the weights are exact at every time where the risk set matters; with a
#' grid of `times` (fewer rows) they are evaluated at the end of each
#' interval, an approximation that improves as the grid gets finer. With
#' Kaplan-Meier weights every patient at risk at a time has the same weight,
#' so the weighted Kaplan-Meier curve equals the unweighted one; the
#' weights matter with `method = "cox"`.
#'
#' Use the result with a start-stop outcome and a variance clustered on the
#' patient, for example
#' `mi_cox(long, Surv(tstart, time, event) ~ treated, weights = "ipcw", cluster = "id")`
#' or `survival::survfit(Surv(tstart, time, event) ~ treated, data = long, weights = ipcw, id = id)`.
#' For imputed data, call it on each completed data set (the censoring model
#' needs fully observed covariates).
#'
#' @inheritParams ip_weights
#' @param times Cut points, or `NULL` (the default) to split at every
#'   distinct event time.
#' @param id Name of the patient identifier column. If `NULL`, a column
#'   `.id` (the row number) is added.
#' @param stabilize Multiply each weight by the Kaplan-Meier probability of
#'   remaining uncensored at the same time, so the weights average about 1?
#'   Only changes anything with `method = "cox"`.
#' @param trim Optional upper quantile, such as `0.99`, at which to
#'   truncate the weights (of intervals with a positive weight). Weights in
#'   late intervals, where few patients remain uncensored, can be extreme;
#'   with `method = "cox"` a warning is given when the largest weight is
#'   above 20.
#' @param start,weight Names of the new interval start and weight columns.
#' @return A data frame with one row per patient and interval: the columns
#'   of `data`, `start` (the start of the interval), the `time` column
#'   holding its end, the `event` column set to 1 only in the interval that
#'   ends with the event, and the weight column. The attribute
#'   `ipcw_summary` holds the minimum, mean, median, 99th percentile and
#'   maximum of the positive weights (after truncation), and `ipcw_trim`
#'   the truncation value, if any.
#' @references Robins JM, Finkelstein DM (2000). Correcting for
#'   noncompliance and dependent censoring in an AIDS clinical trial with
#'   inverse probability of censoring weighted (IPCW) log-rank tests.
#'   *Biometrics* 56, 779-788.
#' @export
#' @examples
#' d <- miclin_cohort[, c("id", "age", "stage", "treated", "time", "event")]
#' long <- ipcw_split(d, "time", "event", formula = ~ age + stage + treated,
#'                    method = "cox", times = seq(0, 10, by = 0.5), id = "id")
#' head(long)
#' fit <- survival::coxph(survival::Surv(tstart, time, event) ~ treated,
#'                        data = long, weights = ipcw, cluster = id)
#' summary(fit)$conf.int
ipcw_split <- function(data, time, event, formula = ~1, times = NULL,
                       method = c("km", "cox"), id = NULL, stabilize = FALSE,
                       trim = NULL, start = "tstart", weight = "ipcw") {
  check_data_frame(data)
  if (!is.null(trim) && (!is.numeric(trim) || length(trim) != 1L || is.na(trim) ||
                         trim <= 0.5 || trim >= 1)) {
    cli::cli_abort("{.arg trim} must be an upper quantile between 0.5 and 1, such as 0.99.")
  }
  check_columns(c(time, event, id), data, "time/event/id")
  check_one_sided(formula)
  method <- rlang::arg_match(method)
  for (nm in list(start, weight)) {
    if (!is.character(nm) || length(nm) != 1L || !nzchar(nm)) {
      cli::cli_abort("{.arg start} and {.arg weight} must be single column names.")
    }
  }
  clash <- intersect(c(start, weight), names(data))
  if (length(clash)) {
    cli::cli_abort("{.arg data} already has column{?s} {.val {clash}}; choose other names.")
  }
  tt <- data[[time]]
  if (!is.numeric(tt) || anyNA(tt) || any(tt < 0)) {
    cli::cli_abort("{.arg time} must be non-negative and not missing.")
  }
  ev <- data[[event]]
  check_event(ev)
  if (anyNA(ev)) cli::cli_abort("{.arg event} must not be missing.")
  ev <- as.integer(ev)
  if (!is.null(times) && (!is.numeric(times) || anyNA(times))) {
    cli::cli_abort("{.arg times} must be numeric cut points or {.code NULL}.")
  }
  has_covs <- length(all.vars(formula)) > 0L
  if (method == "km" && has_covs) {
    cli::cli_warn(c(
      "{.code method = \"km\"} ignores the covariates in {.arg formula}.",
      "i" = "Use {.code method = \"cox\"} for a covariate model of censoring."
    ))
  }
  if (has_covs) {
    check_columns(all.vars(formula), data, "formula")
    if (anyNA(data[, all.vars(formula), drop = FALSE])) {
      cli::cli_abort("The predictors in {.arg formula} must be fully observed.")
    }
  }
  G <- censoring_survival(data, tt, 1L - ev, formula, method)
  G0 <- if (stabilize && method == "cox" && has_covs) {
    censoring_survival(data, tt, 1L - ev, ~1, "km")
  }

  cuts <- if (is.null(times)) unique(tt[ev == 1L]) else times
  cuts <- sort(unique(cuts[cuts > 0]))
  d <- data
  d$.row <- seq_len(nrow(d))
  if (is.null(id)) {
    if (".id" %in% names(d)) cli::cli_abort("{.arg data} has a column {.val .id}; give {.arg id}.")
    d$.id <- d$.row
  }
  d$.time <- tt
  d$.event <- ev
  long <- survival::survSplit(data = d, cut = cuts,
                              start = start, end = ".time", event = ".event")
  long[[time]] <- long$.time
  long[[event]] <- long$.event
  w <- 1 / G(long$.time, left = TRUE, rows = long$.row)
  if (!is.null(G0)) w <- w * G0(long$.time, left = TRUE)
  w[!is.finite(w)] <- 0
  cap <- NULL
  if (!is.null(trim)) {
    cap <- unname(stats::quantile(w[w > 0], trim))
    w <- pmin(w, cap)
  }
  long[[weight]] <- w
  long$.time <- long$.event <- long$.row <- NULL
  first <- c(if (is.null(id)) ".id" else id, start, time, event)
  long <- long[, c(intersect(first, names(long)), setdiff(names(long), first)), drop = FALSE]
  rownames(long) <- NULL
  pos <- w[w > 0]
  smry <- c(min = min(pos), mean = mean(pos), median = stats::median(pos),
            q99 = unname(stats::quantile(pos, 0.99)), max = max(pos))
  attr(long, "ipcw_summary") <- smry
  attr(long, "ipcw_trim") <- cap
  # Kaplan-Meier weights are equal across a risk set and cannot change the
  # estimates, so only covariate (Cox) weights are checked.
  if (method == "cox" && has_covs && smry[["max"]] > ipcw_extreme) {
    cli::cli_warn(c(
      "The largest censoring weight is {signif(smry[['max']], 3)} (mean \\
       {signif(smry[['mean']], 3)}, 99th percentile {signif(smry[['q99']], 3)}).",
      "i" = "Late intervals with little follow-up left get extreme weights; \\
             consider {.arg trim} (for example {.code trim = 0.99}) or a shorter horizon."
    ))
  }
  long
}

# Largest censoring weight before ipcw_split() warns.
ipcw_extreme <- 20

#' Combine weights
#'
#' Multiplies weight vectors, for example treatment weights from
#' [mi_weight()] with missingness or censoring weights, and optionally
#' stabilizes and trims the product.
#'
#' @param ... Numeric weight vectors of the same length.
#' @param stabilize Divide by the mean of the non-zero weights?
#' @param trim Optional quantile, such as `0.99`, at which to cap the
#'   non-zero weights.
#' @return A numeric vector.
#' @export
#' @examples
#' combine_weights(c(1, 2, 0, 4), c(1, 0.5, 3, 1))
#' combine_weights(c(1, 2, 0, 40), stabilize = TRUE, trim = 0.75)
combine_weights <- function(..., stabilize = FALSE, trim = NULL) {
  ws <- list(...)
  if (length(ws) == 0L) cli::cli_abort("Give at least one weight vector.")
  if (!all(vapply(ws, is.numeric, logical(1)))) {
    cli::cli_abort("All weights must be numeric vectors.")
  }
  n <- unique(lengths(ws))
  if (length(n) != 1L) cli::cli_abort("All weight vectors must have the same length.")
  for (i in seq_along(ws)) check_weights(ws[[i]], paste0("weight vector ", i))
  w <- Reduce(`*`, ws)
  pos <- w > 0
  if (!is.null(trim)) {
    if (!is.numeric(trim) || length(trim) != 1L || trim <= 0 || trim >= 1) {
      cli::cli_abort("{.arg trim} must be a quantile between 0 and 1.")
    }
    cap <- stats::quantile(w[pos], trim, names = FALSE)
    w[pos] <- pmin(w[pos], cap)
  }
  if (stabilize) w[pos] <- w[pos] / mean(w[pos])
  w
}

# Weights must be numeric, finite, non-negative and not missing, with at
# least one positive value: NA weights would silently drop patients and
# negative or infinite ones give meaningless estimates.
check_weights <- function(w, what = "weights", call = rlang::caller_env()) {
  if (!is.numeric(w)) {
    cli::cli_abort("The {what} must be numeric.", call = call)
  }
  bad <- c(missing = sum(is.na(w)),
           `non-finite` = sum(!is.na(w) & !is.finite(w)),
           negative = sum(!is.na(w) & is.finite(w) & w < 0))
  if (any(bad > 0)) {
    bad <- bad[bad > 0]
    cli::cli_abort(c(
      "The {what} must be finite, non-negative and not missing.",
      "x" = "Found {paste(bad, names(bad), collapse = ', ')} value{?s}."
    ), call = call)
  }
  if (length(w) && !any(w > 0)) {
    cli::cli_abort("All {what} are zero.", call = call)
  }
  invisible(w)
}

check_one_sided <- function(formula, call = rlang::caller_env()) {
  if (!inherits(formula, "formula") || length(formula) != 2L) {
    cli::cli_abort("{.arg formula} must be a one-sided formula such as {.code ~ age + sex}.",
                   call = call)
  }
  invisible(formula)
}

fit_probability <- function(data, formula, y, call = rlang::caller_env()) {
  vars <- all.vars(formula)
  check_columns(vars, data, "formula", call = call)
  if (length(vars) && anyNA(data[, vars, drop = FALSE])) {
    cli::cli_abort("The predictors in {.arg formula} must be fully observed.", call = call)
  }
  d <- data
  d$.y <- y
  f <- stats::update(formula, .y ~ .)
  environment(f) <- environment()
  fit <- stats::glm(f, family = stats::binomial(), data = d)
  stats::fitted(fit)
}
