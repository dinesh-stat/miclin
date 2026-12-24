#' Kaplan-Meier and cumulative incidence curves, weighted and pooled
#'
#' `mi_km()` estimates survival curves and `mi_cif()` cumulative incidence
#' curves for competing risks (Aalen-Johansen), with [survival::survfit()].
#'
#' * After [mi_match()] or [mi_weight()], or with `weights`, the curves are
#'   weighted and their standard errors robust (clustered on matched sets
#'   for matching without replacement).
#' * On complete data the result is the `survfit` estimate.
#' * On imputed data the curve is estimated in each imputation and pooled at
#'   each time by Rubin's rules on the complementary log-log scale,
#'   \eqn{\log(-\log S(t))} (for incidence, \eqn{\log(-\log(1 - F(t)))}),
#'   with the delta-method variance \eqn{se(S)^2 / (S \log S)^2}; the pooled
#'   estimate and confidence limits are transformed back. Where some
#'   imputation has a survival of exactly 0 or 1 or a zero standard error
#'   (typically before the first event), Rubin's rules are applied on the
#'   probability scale instead and the interval is clamped to lie between
#'   0 and 1. Median (and other
#'   quantile) times are read off the pooled curve and its confidence
#'   limits.
#'
#' @param x A data frame, `mids`, or a result of [mi_match()] or
#'   [mi_weight()].
#' @param formula `Surv(time, event) ~ group` (or `~ 1`). For `mi_cif()`,
#'   `Surv(time, status) ~ group` with `status` a factor whose first level is
#'   censoring.
#' @param weights For a data frame or `mids`: optional name of a weight
#'   column.
#' @param cause For `mi_cif()`: the event of interest.
#' @param conf.level Confidence level.
#' @param entry For `mi_km()`: optional name of a column with the time each
#'   patient enters follow-up, for delayed entry (left truncation): the
#'   curve is the Kaplan-Meier estimate of `Surv(entry, time, event)`, with
#'   patients in the risk set only from their entry. The quasi-independence
#'   of entry and event times is tested ([mi_quasi_independence()]) and a
#'   warning given if it is rejected.
#'
#' @return An object of class `"mi_curve"`: a list with `curves` (a data
#'   frame with `strata`, `time`, `estimate`, `conf.low`, `conf.high`),
#'   `fits` (the `survfit` objects), `type` (`"km"` or `"cif"`), `m`,
#'   `design` and the inputs. Use [tbl_km()], [tbl_cif()] and [mi_plot_curve()].
#' @export
#' @examples
#' cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
#' w <- mi_weight(cc, treated ~ age + sex + diabetes + stage)
#' km <- mi_km(w, survival::Surv(time, event) ~ treated)
#' tbl_km(km, times = c(1, 3, 5))
mi_km <- function(x, formula, weights = NULL, conf.level = 0.95, entry = NULL) {
  if (!is.null(entry)) {
    formula <- prepare_entry(x, formula, entry)
  }
  curve_fit(x, formula, type = "km", weights = weights, cause = NULL,
            conf.level = conf.level)
}

prepare_entry <- function(x, formula, entry, call = rlang::caller_env()) {
  f <- add_entry(formula, entry, call = call)
  d1 <- causal_data(x, 1L)
  check_columns(entry, d1, "entry", call = call)
  check_entry_times(d1, f, call = call)
  warn_quasi_independence(x, formula, entry, call = call)
  f
}

#' @rdname mi_km
#' @export
mi_cif <- function(x, formula, cause, weights = NULL, conf.level = 0.95) {
  curve_fit(x, formula, type = "cif", weights = weights, cause = cause,
            conf.level = conf.level)
}

curve_fit <- function(x, formula, type, weights, cause, conf.level,
                      call = rlang::caller_env()) {
  if (!is.data.frame(x) && !mice::is.mids(x) && !is_causal(x)) {
    cli::cli_abort(
      "{.arg x} must be a data frame, a {.cls mids} object, or come from {.fn mi_match} or {.fn mi_weight}.",
      call = call
    )
  }
  if (!inherits(formula, "formula") || length(formula) != 3L) {
    cli::cli_abort("{.arg formula} must be a formula such as {.code Surv(time, event) ~ group}.",
                   call = call)
  }
  causal <- is_causal(x)
  if (causal && !is.null(weights)) {
    cli::cli_abort("{.arg weights} cannot be combined with matching or weighting.", call = call)
  }
  info <- if (causal) causal_info(x) else NULL
  if (causal && isTRUE(info$continuous) && info$treatment %in% all.vars(formula[[3]])) {
    cli::cli_abort(c("Curves cannot be split by a continuous treatment.",
                     "i" = "Use {.fn mi_dose_response} for the effect of the dose."), call = call)
  }
  weighted <- causal || !is.null(weights)
  cluster <- if (causal && info$type == "matching" && !isTRUE(info$replace)) "subclass" else NULL
  m <- n_imputations(x)

  dropped <- numeric(m)
  fits <- lapply(seq_len(m), function(i) {
    d <- causal_data(x, i)
    if (!is.null(weights)) {
      check_columns(weights, d, "weights", call = call)
      d$weights <- d[[weights]]
    }
    if (weighted) {
      what <- if (m > 1L) paste0("weights in imputation ", i) else "weights"
      check_weights(d$weights, what, call = call)
      check_level_weights(d, formula, what, call = call)
      d <- d[d$weights > 0, , drop = FALSE]
    }
    ar <- analysis_rows(d, formula, extra = cluster)
    d <- ar$data
    dropped[i] <<- ar$dropped
    check_surv_data(d, formula, type, call = call)
    if (type == "cif") check_status(d, formula, cause, call = call)
    warn_no_events(d, formula, type, cause, i, m, call = call)
    fit_survfit(d, formula, weighted, cluster)
  })

  inform_dropped(dropped, m, call = call)
  grid <- sort(unique(unlist(lapply(fits, function(f) f$time))))
  curves <- pool_curves(fits, grid, type, cause, conf.level)
  attr(curves, "beyond") <- NULL
  structure(
    list(curves = curves, fits = fits, type = type, m = m,
         design = if (causal) info$type else if (weighted) "weights" else "none",
         estimand = if (causal) info$estimand else NA_character_,
         estimand_label = if (causal) estimand_label(x) else NA_character_,
         weighted = weighted, formula = formula, cause = cause,
         conf.level = conf.level, x = x, weights = weights,
         imputed = mice::is.mids(x) || is_mi_causal(x)),
    class = "mi_curve"
  )
}

check_status <- function(d, formula, cause, call) {
  status <- all.vars(formula[[2]])[2]
  if (!is.factor(d[[status]])) {
    cli::cli_abort("The status {.val {status}} must be a factor whose first level is censoring.",
                   call = call)
  }
  check_censor_first(d[[status]], status, call = call)
  if (is.null(cause) || !cause %in% levels(d[[status]])[-1]) {
    cli::cli_abort("{.arg cause} must be one of {.val {levels(d[[status]])[-1]}}.", call = call)
  }
}

# Name of the event column and the number of events of interest in d.
count_events <- function(d, formula, family, cause) {
  lhs <- formula[[2]]
  y <- if (is.call(lhs) && family %in% c("cox", "finegray", "km", "cif")) {
    utils::tail(all.vars(lhs), 1L)
  } else {
    all.vars(lhs)[1]
  }
  v <- d[[y]]
  if (is.null(v)) return(NA_integer_)
  if (is.factor(v)) {
    if (is.null(cause)) return(sum(as.integer(v) > 1L))
    return(sum(v == cause))
  }
  if (is.logical(v)) return(sum(v))
  if (family %in% c("linear")) return(NA_integer_)
  sum(v > 0)
}

# Models cannot be estimated without events: stop with a clear message
# (a Cox model would otherwise return NA coefficients without an error).
check_events <- function(d, formula, family, cause, i, m, call) {
  if (!family %in% c("cox", "finegray", "logistic", "poisson")) return(invisible())
  k <- count_events(d, formula, family, cause)
  if (is.na(k) || k > 0) return(invisible())
  where <- if (m > 1L) paste0(" in imputation ", i) else ""
  what <- if (family == "finegray") paste0("events of cause ", encodeString(cause, quote = '"')) else "events"
  cli::cli_abort(c(
    "There are no {what}{where}; the {family} model cannot be estimated.",
    "i" = "Check the outcome coding and any restriction or matching that dropped patients."
  ), call = call)
}

warn_no_events <- function(d, formula, type, cause, i, m, call) {
  k <- count_events(d, formula, type, cause)
  if (is.na(k) || k > 0 || i > 1L) return(invisible())
  what <- if (type == "cif") paste0("events of cause ", encodeString(cause, quote = '"')) else "events"
  cli::cli_warn(c(
    "There are no {what}; the curve is flat.",
    "i" = "Check the outcome coding."
  ), call = call)
}

fit_survfit <- function(d, formula, weighted, cluster) {
  environment(formula) <- environment()
  if (!is.null(cluster)) d$.cluster <- d[[cluster]]
  args <- list(formula, data = quote(d))
  if (weighted) {
    args$weights <- quote(weights)
    args$robust <- TRUE
  }
  if (!is.null(cluster)) args$cluster <- quote(.cluster)
  eval(as.call(c(list(quote(survival::survfit)), args)))
}

# Survival (or 1 - incidence) and its standard error at `times`, one data
# frame per fit with columns strata, time, s, se.
curve_at <- function(fit, times, type, cause) {
  sm <- summary(fit, times = times, extend = TRUE)
  strata <- if (is.null(sm$strata)) rep("Overall", length(sm$time)) else as.character(sm$strata)
  if (type == "km") {
    s <- sm$surv
    se <- sm$std.err
  } else {
    k <- match(cause, fit$states)
    s <- 1 - sm$pstate[, k]
    se <- sm$std.err[, k]
  }
  n <- if (is.null(fit$strata)) rep(sum(fit$n), length(strata)) else
    unname(fit$n[match(strata, names(fit$strata))])
  data.frame(strata = strata, time = sm$time, s = s, se = se, n = n,
             stringsAsFactors = FALSE)
}

pool_curves <- function(fits, times, type, cause, conf.level) {
  per <- lapply(fits, curve_at, times = times, type = type, cause = cause)
  ref <- per[[1]]
  nk <- nrow(ref)
  key <- NULL
  # the rows are usually in the same order in every imputation; match by
  # stratum and time only when they are not
  column <- function(p, col) {
    if (identical(p$strata, ref$strata) && identical(p$time, ref$time)) return(p[[col]])
    key <<- key %||% paste(ref$strata, ref$time, sep = "\r")
    p[[col]][match(key, paste(p$strata, p$time, sep = "\r"))]
  }
  s <- matrix(vapply(per, column, numeric(nk), col = "s"), nrow = nk)
  se <- matrix(vapply(per, column, numeric(nk), col = "se"), nrow = nk)
  n <- matrix(vapply(per, column, numeric(nk), col = "n"), nrow = nk)
  res <- pool_cloglog_rows(s, se, rowMeans(n), conf.level)
  est <- res[, 1]
  lo <- res[, 2]
  hi <- res[, 3]
  if (type == "cif") {
    out <- data.frame(estimate = 1 - est, conf.low = 1 - hi, conf.high = 1 - lo)
  } else {
    out <- data.frame(estimate = est, conf.low = lo, conf.high = hi)
  }
  out <- cbind(data.frame(strata = per[[1]]$strata, time = per[[1]]$time,
                          stringsAsFactors = FALSE), out)
  # Beyond the last follow-up of a group (in any imputation) the curve is
  # not estimable: survfit() would carry the last value forward.
  beyond <- out$time > stratum_last(fits)[out$strata]
  beyond[is.na(beyond)] <- FALSE
  out[beyond, c("estimate", "conf.low", "conf.high")] <- NA_real_
  attr(out, "beyond") <- beyond
  out
}

# Last follow-up time of each group (survfit stratum), the smallest over
# imputations; named by stratum ("Overall" without groups).
stratum_last <- function(fits) {
  per <- lapply(fits, function(f) {
    if (is.null(f$strata)) return(c(Overall = max(f$time)))
    arm <- factor(rep(names(f$strata), f$strata), levels = names(f$strata))
    vapply(split(f$time, arm), max, numeric(1))
  })
  nm <- names(per[[1]])
  vapply(nm, function(k) min(vapply(per, function(p) p[[k]] %||% NA_real_, numeric(1)),
                             na.rm = TRUE), numeric(1))
}

# Error for contrasts at times beyond the follow-up of a group.
check_within_followup <- function(fits, times, call = rlang::caller_env()) {
  last <- stratum_last(fits)
  if (all(times <= min(last))) return(invisible())
  bad <- names(last)[vapply(last, function(l) any(times > l), logical(1))]
  cli::cli_abort(c(
    "{.arg times} goes beyond the follow-up of {cli::qty(length(bad))}group{?s} \
     {.val {strata_label(bad)}}.",
    "x" = "The shortest per-group follow-up is {signif(min(last), 4)}; the curves \
           would be extrapolated past it.",
    "i" = "Choose times <= {signif(min(last), 4)}."
  ), call = call)
}

# Pool survival probabilities on the complementary log-log scale. `n` is
# the number of patients in the group, the complete-data sample size for
# the Barnard-Rubin degrees of freedom.
# pool_cloglog() for every row of matrices of survival probabilities and
# their standard errors (one column per imputation) at once; rows that need
# special handling (an imputation without a value, a probability of 0 or
# 1, a zero standard error) go through pool_cloglog().
pool_cloglog_rows <- function(s, se, n, conf.level) {
  z <- stats::qnorm(1 - (1 - conf.level) / 2)
  m <- ncol(s)
  out <- matrix(NA_real_, nrow(s), 3L)
  regular <- rowSums(!(is.finite(s) & s > 0 & s < 1 & is.finite(se) & se > 0)) == 0L
  if (any(regular)) {
    sr <- s[regular, , drop = FALSE]
    q <- log(-log(sr))
    u <- (se[regular, , drop = FALSE] / (sr * log(sr)))^2
    qbar <- rowMeans(q)
    if (m == 1L) {
      half <- z * sqrt(u[, 1])
    } else {
      ubar <- rowMeans(u)
      b <- rowSums((q - qbar)^2) / (m - 1)
      tv <- ubar + (m + 1) * b / m
      # Barnard-Rubin degrees of freedom, as mice::pool.scalar(n = n, k = 1)
      dfcom <- n[regular] - 1
      lambda <- (1 + 1 / m) * b / tv
      dfold <- (m - 1) / lambda^2
      tmp <- (1 - lambda) * (1 + dfcom) * dfcom
      df <- ifelse(is.infinite(dfcom), dfold,
                   (m - 1) * tmp / ((dfcom + 3) * (m - 1) + lambda^2 * tmp))
      crit <- ifelse(is.finite(df), stats::qt(1 - (1 - conf.level) / 2, df), z)
      half <- crit * sqrt(tv)
    }
    back <- function(v) exp(-exp(v))
    out[regular, ] <- cbind(back(qbar), back(qbar + half), back(qbar - half))
  }
  for (r in which(!regular)) {
    out[r, ] <- pool_cloglog(s[r, ], se[r, ], conf.level, z, n = n[r])
  }
  out
}

pool_cloglog <- function(s, se, conf.level, z, n = Inf) {
  keep <- is.finite(s)
  s <- s[keep]
  se <- se[keep]
  if (length(s) == 0L) return(c(NA_real_, NA_real_, NA_real_))
  if (all(s >= 1)) return(c(1, 1, 1))
  if (all(s <= 0)) return(c(0, 0, 0))
  se[!is.finite(se)] <- 0
  ok <- s > 0 & s < 1 & se > 0
  if (!all(ok)) return(pool_plain(s, se, conf.level, z))
  q <- log(-log(s))
  u <- (se / (s * log(s)))^2
  if (length(s) == 1L) {
    qbar <- q
    half <- z * sqrt(u)
  } else {
    p <- mice::pool.scalar(q, u, n = n, k = 1)
    df <- p$df
    crit <- if (is.finite(df)) stats::qt(1 - (1 - conf.level) / 2, df) else z
    qbar <- p$qbar
    half <- crit * sqrt(p$t)
  }
  back <- function(v) exp(-exp(v))
  c(back(qbar), back(qbar + half), back(qbar - half))
}

# Fallback when some imputations have a survival of exactly 0 or 1 or a zero
# standard error (for example early times with no events yet): Rubin's
# rules on the probability scale, with the interval clamped to [0, 1].
pool_plain <- function(s, se, conf.level, z) {
  m <- length(s)
  qbar <- mean(s)
  ubar <- mean(se^2)
  b <- if (m > 1L) stats::var(s) else 0
  t_ <- ubar + (1 + 1 / m) * b
  crit <- if (m > 1L && b > 0) {
    r <- (1 + 1 / m) * b / max(ubar, .Machine$double.eps)
    stats::qt(1 - (1 - conf.level) / 2, (m - 1) * (1 + 1 / r)^2)
  } else {
    z
  }
  half <- crit * sqrt(t_)
  c(qbar, max(0, qbar - half), min(1, qbar + half))
}

#' Tables and plots of survival and cumulative incidence curves
#'
#' `tbl_km()` and `tbl_cif()` make a gtsummary table with one row per group:
#' the survival (or cumulative incidence) at chosen times with its
#' confidence interval, and median (or other quantile) times. `mi_plot_curve()`
#' draws the curves with ggplot2.
#'
#' For Kaplan-Meier tables `add_p = TRUE` adds a p-value comparing the
#' groups: the log-rank test for unweighted complete data; the robust score
#' test of a weighted Cox model after matching or weighting; and, for imputed
#' data, the Wald test of a Cox model pooled by Rubin's rules (multivariate
#' D1 test when the grouping has more than two levels). For cumulative
#' incidence tables it adds Gray's test ([mi_gray_test()], combined over
#' imputations by the D2 rule); it is not available for weighted curves.
#'
#' @param x An `mi_curve` from [mi_km()] or [mi_cif()].
#' @param times Times at which to report the estimates. A time beyond the last
#'   follow-up of a group is shown as "NE" (not estimable), with a footnote.
#' @param probs Quantiles of the time to event to report; `0.5` gives the
#'   median. Use `NULL` for none.
#' @param add_p Add a p-value? For `tbl_cif()` this needs 'cmprsk'.
#' @param label Label for the times columns; `"{time}"` is replaced by each
#'   time.
#' @param conf.int For `mi_plot_curve()`: draw confidence bands?
#' @param risk.table For `mi_plot_curve()`: add the numbers at risk under
#'   the plot? They are pooled over imputations and are sums of weights for
#'   weighted curves; see [mi_km_plot()] and [mi_risk_table()].
#' @param ... For `mi_plot_curve()` with `risk.table = TRUE`: passed to
#'   [mi_km_plot()] (`times`, `digits`).
#' @return `tbl_km()`, `tbl_cif()`: a gtsummary object of class
#'   `c("tbl_curve", "gtsummary")`. `mi_plot_curve()`: a ggplot.
#' @export
#' @examples
#' cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
#' km <- mi_km(cc, survival::Surv(time, event) ~ treated)
#' tbl_km(km, times = c(1, 3, 5))
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   mi_plot_curve(km)
#'   mi_plot_curve(km, risk.table = TRUE, times = 0:5)
#' }
tbl_km <- function(x, times, probs = 0.5, add_p = TRUE,
                   label = "**Time {time}**") {
  check_curve(x, "km")
  tbl_curve(x, times, probs, add_p, label)
}

#' @rdname tbl_km
#' @export
tbl_cif <- function(x, times, probs = NULL, label = "**Time {time}**",
                    add_p = FALSE) {
  check_curve(x, "cif")
  if (isTRUE(add_p) && x$weighted) gray_weighted_abort()
  tbl_curve(x, times, probs, add_p, label)
}

check_curve <- function(x, type, call = rlang::caller_env()) {
  if (!inherits(x, "mi_curve")) {
    cli::cli_abort("{.arg x} must come from {.fn mi_km} or {.fn mi_cif}.", call = call)
  }
  if (x$type != type) {
    fn <- if (type == "km") "tbl_cif" else "tbl_km"
    cli::cli_abort("Use {.fn {fn}} for this curve.", call = call)
  }
}

tbl_curve <- function(x, times, probs, add_p, label) {
  if (missing(times) || !is.numeric(times) || anyNA(times)) {
    cli::cli_abort("{.arg times} must be numeric times.")
  }
  at <- pool_curves(x$fits, times, x$type, x$cause, x$conf.level)
  strata <- unique(x$curves$strata)
  beyond <- attr(at, "beyond")
  fmt <- function(e, l, h, out) {
    ifelse(out, "NE", ifelse(is.na(e), NA_character_,
           ifelse(is.na(l),
                  paste0(gtsummary::style_percent(e, digits = 0), "%"),
                  paste0(gtsummary::style_percent(e, digits = 0), "% (",
                         gtsummary::style_percent(l, digits = 0), "%, ",
                         gtsummary::style_percent(h, digits = 0), "%)"))))
  }
  stat_cols <- paste0("stat_", seq_along(times))
  rows <- lapply(strata, function(s) {
    sel <- at$strata == s
    a <- at[sel, , drop = FALSE]
    vals <- fmt(a$estimate, a$conf.low, a$conf.high, beyond[sel])
    names(vals) <- stat_cols
    q <- if (length(probs)) {
      vapply(probs, function(p) curve_quantile(x$curves[x$curves$strata == s, ], p, x$type),
             character(1))
    } else {
      character()
    }
    if (length(probs)) names(q) <- paste0("quantile_", seq_along(probs))
    c(label = strata_label(s), vals, q)
  })
  body <- as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE)
  group_var <- all.vars(x$formula[[3]])
  has_groups <- length(group_var) > 0L
  body <- cbind(data.frame(variable = if (has_groups) paste(group_var, collapse = ", ") else "Overall",
                           row_type = if (has_groups) "level" else "label",
                           stringsAsFactors = FALSE), body)
  if (has_groups) {
    head <- body[1, , drop = FALSE]
    head[1, ] <- NA
    head$variable <- body$variable[1]
    head$row_type <- "label"
    head$label <- paste(group_var, collapse = ", ")
    body <- rbind(head, body)
  }
  body$p.value <- NA_real_
  if (add_p && has_groups) {
    body$p.value[1] <- curve_p(x)
  }
  body <- dplyr::as_tibble(body)

  tbl <- gtsummary::as_gtsummary(body)
  tbl <- gtsummary::modify_column_hide(tbl, c("variable", "row_type"))
  headers <- stats::setNames(
    as.list(vapply(times, function(t) gsub("{time}", format(t), label, fixed = TRUE),
                   character(1))),
    stat_cols
  )
  headers$label <- "**Characteristic**"
  if (length(probs)) {
    qnames <- paste0("quantile_", seq_along(probs))
    ci <- paste0(round(100 * x$conf.level), "% CI")
    headers[qnames] <- ifelse(probs == 0.5, paste0("**Median (", ci, ")**"),
                              paste0("**", probs * 100, "th percentile (", ci, ")**"))
    if (x$type == "cif") headers[qnames] <- gsub("Median", "Median time", headers[qnames])
  }
  tbl <- do.call(gtsummary::modify_header, c(list(tbl), headers))
  if (add_p && has_groups) {
    tbl <- gtsummary::modify_header(tbl, p.value = "**p-value**")
    tbl <- gtsummary::modify_fmt_fun(tbl, p.value = gtsummary::label_style_pvalue(digits = 1))
  } else {
    tbl <- gtsummary::modify_column_hide(tbl, "p.value")
  }
  tbl <- gtsummary::modify_table_styling(
    tbl, columns = "label", rows = row_type == "level", indent = 4L
  )
  tbl <- gtsummary::modify_source_note(tbl, curve_note(x, add_p && has_groups,
                                                     ne = any(beyond)))
  class(tbl) <- c("tbl_curve", "gtsummary")
  tbl
}

strata_label <- function(s) sub("^[^=]+=", "", s)

curve_quantile <- function(cv, p, type) {
  hit <- function(v) {
    idx <- if (type == "km") which(v <= 1 - p) else which(v >= p)
    if (length(idx)) cv$time[min(idx)] else NA_real_
  }
  est <- hit(cv$estimate)
  # The lower survival limit reaches the threshold first (earlier time).
  if (type == "km") {
    lo <- hit(cv$conf.low)
    hi <- hit(cv$conf.high)
  } else {
    lo <- hit(cv$conf.high)
    hi <- hit(cv$conf.low)
  }
  f <- function(v) if (is.na(v)) "NR" else gtsummary::style_sigfig(v, digits = 2)
  paste0(f(est), " (", f(lo), ", ", f(hi), ")")
}

curve_p <- function(x) {
  if (x$type == "cif") {
    g <- mi_gray_test(x)
    return(g$p.value[1])
  }
  f <- stats::update(x$formula, . ~ .)
  if (x$m == 1L && !x$weighted) {
    d <- causal_data(x$x, 1)
    environment(f) <- environment()
    sd <- eval(as.call(list(quote(survival::survdiff), f, data = quote(d))))
    return(stats::pchisq(sd$chisq, length(sd$n) - 1L, lower.tail = FALSE))
  }
  fit <- tryCatch(
    mi_model(x$x, f, family = "cox", weights = x$weights),
    error = function(e) NULL
  )
  if (is.null(fit)) return(NA_real_)
  if (inherits(fit, "mi_single")) {
    s <- summary(fit$fit)
    test <- if (!is.null(s$robscore)) s$robscore else s$sctest
    return(unname(test[["pvalue"]]))
  }
  k <- nrow(fit$pooled$pooled)
  if (k == 1L) return(summary(fit$pooled)$p.value[1])
  # Multivariate Wald test pooled over imputations (D1).
  tryCatch({
    q <- t(vapply(fit$fits$analyses, stats::coef, numeric(k)))
    u <- lapply(fit$fits$analyses, stats::vcov)
    mitml_d1(q, u)
  }, error = function(e) NA_real_)
}

# D1 test that all coefficients are zero (Li, Raghunathan and Rubin 1991).
mitml_d1 <- function(q, u) {
  m <- nrow(q)
  k <- ncol(q)
  qbar <- colMeans(q)
  ubar <- Reduce(`+`, u) / m
  b <- stats::cov(q)
  r <- (1 + 1 / m) * sum(diag(b %*% solve(ubar))) / k
  stat <- drop(t(qbar) %*% solve(ubar) %*% qbar) / (k * (1 + r))
  t_ <- k * (m - 1)
  df2 <- if (t_ > 4) 4 + (t_ - 4) * (1 + (1 - 2 / t_) / r)^2 else t_ * (1 + 1 / k) * (1 + 1 / r)^2 / 2
  stats::pf(stat, k, df2, lower.tail = FALSE)
}

curve_note <- function(x, with_p, ne = FALSE) {
  what <- if (x$type == "km") "Kaplan-Meier survival" else
    paste0("Aalen-Johansen cumulative incidence of ", x$cause)
  design <- switch(x$design,
                   matching = paste0(", weighted by matching (", x$estimand_label %||% x$estimand, ")"),
                   weighting = paste0(", weighted (", x$estimand_label %||% x$estimand, ")"),
                   weights = ", weighted",
                   "")
  pooled <- if (x$m > 1L) {
    paste0("; pooled over m = ", x$m,
           " imputations by Rubin's rules on the complementary log-log scale, ",
           "with Barnard-Rubin degrees of freedom")
  } else {
    ""
  }
  ptest <- if (!with_p) "" else if (x$type == "cif") {
    paste0("; p: Gray's test", if (x$m > 1L) " combined over imputations (D2 rule)" else "")
  } else if (x$m == 1L && !x$weighted) "; p: log-rank test" else
    if (x$m == 1L) "; p: robust score test of a weighted Cox model" else
      "; p: Wald test of a Cox model pooled over imputations"
  se <- if (x$weighted) {
    paste0("robust (infinitesimal jackknife", if (identical(x$design, "matching") && !isTRUE(causal_info(x$x)$replace)) ", clustered on matched sets" else "", ")")
  } else if (x$type == "cif") "infinitesimal jackknife" else "Greenwood"
  ci <- paste0(" ", round(100 * x$conf.level), "% CIs on the complementary log-log scale, with ",
               se, " standard errors.")
  paste0(what, design, pooled, ptest, ".", ci, " NR = not reached.",
         if (ne) " NE = not estimable: the time is beyond the last follow-up of the group." else "",
         fixed_weights_note(x$design, x$m, model = FALSE))
}

#' @rdname tbl_km
#' @export
mi_plot_curve <- function(x, conf.int = TRUE, risk.table = FALSE, ...) {
  if (!inherits(x, "mi_curve")) {
    cli::cli_abort("{.arg x} must come from {.fn mi_km} or {.fn mi_cif}.")
  }
  if (!is.logical(risk.table) || length(risk.table) != 1L || is.na(risk.table)) {
    cli::cli_abort("{.arg risk.table} must be {.code TRUE} or {.code FALSE}.")
  }
  rlang::check_installed("ggplot2", reason = "to plot curves.")
  if (risk.table) return(mi_km_plot(x, conf.int = conf.int, risk_table = TRUE, ...))
  if (...length() > 0L) {
    cli::cli_warn("Arguments in {.arg ...} are only used with {.code risk.table = TRUE}.")
  }
  curve_plot(x, conf.int) + ggplot2::coord_cartesian(ylim = c(0, 1))
}

curve_plot <- function(x, conf.int) {
  cv <- x$curves
  start <- unique(cv["strata"])
  start$time <- 0
  start$estimate <- if (x$type == "km") 1 else 0
  start$conf.low <- start$estimate
  start$conf.high <- start$estimate
  cv <- rbind(start[, names(cv)], cv)
  cv <- cv[order(cv$strata, cv$time), ]
  cv$strata <- strata_label(cv$strata)
  ylab <- if (x$type == "km") "Survival probability" else
    paste("Cumulative incidence of", x$cause)
  p <- ggplot2::ggplot(cv, ggplot2::aes(x = .data$time, y = .data$estimate,
                                        colour = .data$strata, fill = .data$strata))
  if (conf.int) {
    p <- p + ggplot2::geom_ribbon(
      ggplot2::aes(ymin = .data$conf.low, ymax = .data$conf.high),
      alpha = 0.15, colour = NA, outline.type = "full", stat = "identity",
      na.rm = TRUE
    )
  }
  p + ggplot2::geom_step(na.rm = TRUE) +
    ggplot2::labs(x = "Time", y = ylab, colour = NULL, fill = NULL,
                  caption = if (x$m > 1L) paste0("Pooled over m = ", x$m, " imputations") else NULL) +
    ggplot2::theme_minimal()
}

# Numbers at risk and cumulative numbers of events and censorings by group
# at `times`, averaged over imputations (sums of weights when the curves are
# weighted).
risk_table <- function(x, times) {
  times <- sort(unique(times))
  per <- lapply(x$fits, function(f) {
    sm <- summary(f, times = times, extend = TRUE)
    first_col <- function(v) if (is.matrix(v)) v[, 1] else v
    n <- first_col(sm$n.risk)
    ev <- if (is.matrix(sm$n.event)) rowSums(sm$n.event) else sm$n.event
    ce <- first_col(sm$n.censor %||% rep(0, length(n)))
    strata <- if (is.null(sm$strata)) rep("Overall", length(sm$time)) else as.character(sm$strata)
    # summary() counts events and censorings since the previous time.
    cum <- function(v) stats::ave(v, strata, FUN = cumsum)
    data.frame(strata = strata, time = sm$time, n.risk = n, n.event = cum(ev),
               n.censor = cum(ce), stringsAsFactors = FALSE)
  })
  out <- per[[1]]
  key <- paste(out$strata, out$time, sep = "\r")
  for (v in c("n.risk", "n.event", "n.censor")) {
    n <- vapply(per, function(p) p[[v]][match(key, paste(p$strata, p$time, sep = "\r"))],
                numeric(length(key)))
    out[[v]] <- rowMeans(matrix(n, nrow = length(key)), na.rm = TRUE)
  }
  out$strata <- strata_label(out$strata)
  out
}

#' Numbers at risk, pooled over imputations
#'
#' `mi_risk_table()` gives the numbers at risk under a survival or
#' cumulative incidence curve at chosen times, with the cumulative numbers
#' of events (all causes for [mi_cif()]) and censorings up to each time. For
#' imputed data they are averaged over imputations; for curves after
#' matching or weighting, or with `weights`, they are sums of the weights of
#' the patients, so they need not be whole numbers. These are the numbers
#' drawn by [mi_km_plot()] and `mi_plot_curve(risk.table = TRUE)`.
#'
#' @param x An `mi_curve` from [mi_km()] or [mi_cif()].
#' @param times Times at which to count. Defaults to about five round times
#'   across the follow-up.
#' @return A data frame with columns `strata`, `time`, `n.risk`, `n.event`
#'   and `n.censor`.
#' @export
#' @examples
#' cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
#' km <- mi_km(cc, survival::Surv(time, event) ~ treated)
#' mi_risk_table(km, times = 0:5)
mi_risk_table <- function(x, times = NULL) {
  if (!inherits(x, "mi_curve")) {
    cli::cli_abort("{.arg x} must come from {.fn mi_km} or {.fn mi_cif}.")
  }
  times <- times %||% default_risk_times(x)
  if (!is.numeric(times) || length(times) == 0L || anyNA(times)) {
    cli::cli_abort("{.arg times} must be numeric times.")
  }
  out <- risk_table(x, times)
  rownames(out) <- NULL
  out
}

default_risk_times <- function(x) {
  times <- pretty(c(0, max(x$curves$time)), n = 5)
  times[times <= max(x$curves$time)]
}

#' Plot pooled survival curves with a risk table
#'
#' `mi_km_plot()` draws the curves of [mi_km()] (or [mi_cif()]) by group,
#' with pooled confidence bands, and adds the numbers at risk under the
#' plot. For imputed data the numbers at risk are averaged over imputations;
#' for weighted curves they are the sums of the weights of the patients at
#' risk, so they need not be whole numbers. `autoplot()` on an `mi_curve`
#' draws the same plot.
#'
#' The risk table is drawn inside the same ggplot (below the time axis), so
#' only ggplot2 is needed and the result can be modified and saved like any
#' ggplot. Use [tidy()] with `times` to get the numbers as a data frame.
#'
#' @param x,object An `mi_curve` object from [mi_km()] or [mi_cif()].
#' @param times Times for the risk table. Defaults to about five round
#'   times across the follow-up.
#' @param risk_table Add the numbers at risk?
#' @param conf.int Draw confidence bands?
#' @param digits Decimal places for the numbers at risk; defaults to 0 for
#'   unweighted complete data and 1 otherwise.
#' @param ... Passed to `mi_km_plot()`.
#' @return A ggplot.
#' @export
#' @examples
#' cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
#' km <- mi_km(cc, survival::Surv(time, event) ~ treated)
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   mi_km_plot(km, times = 0:5)
#' }
mi_km_plot <- function(x, times = NULL, risk_table = TRUE, conf.int = TRUE,
                       digits = NULL) {
  if (!inherits(x, "mi_curve")) {
    cli::cli_abort("{.arg x} must come from {.fn mi_km} or {.fn mi_cif}.")
  }
  rlang::check_installed("ggplot2", reason = "to plot curves.")
  p <- curve_plot(x, conf.int)
  if (!risk_table) return(p + ggplot2::coord_cartesian(ylim = c(0, 1)))
  times <- times %||% default_risk_times(x)
  if (!is.numeric(times) || anyNA(times)) {
    cli::cli_abort("{.arg times} must be numeric times.")
  }
  digits <- digits %||% if (x$m == 1L && !x$weighted) 0L else 1L
  rt <- risk_table(x, times)
  groups <- unique(rt$strata)
  step <- 0.07
  rt$y <- -0.12 - step * (match(rt$strata, groups) - 1)
  rt$label <- formatC(rt$n.risk, format = "f", digits = digits)
  ymin <- min(rt$y) - step / 2
  p + ggplot2::geom_text(
    data = rt, ggplot2::aes(x = .data$time, y = .data$y, label = .data$label,
                            colour = .data$strata),
    inherit.aes = FALSE, size = 3, show.legend = FALSE
  ) +
    ggplot2::annotate("text", x = min(times), y = -0.06, label = "Number at risk",
                      hjust = 0, size = 3, fontface = "bold") +
    ggplot2::geom_hline(yintercept = 0, colour = "grey80") +
    ggplot2::scale_y_continuous(breaks = seq(0, 1, by = 0.25)) +
    ggplot2::scale_x_continuous(breaks = times) +
    ggplot2::coord_cartesian(ylim = c(ymin, 1), clip = "off")
}

#' @rdname mi_km_plot
#' @exportS3Method ggplot2::autoplot
autoplot.mi_curve <- function(object, ...) {
  mi_km_plot(object, ...)
}

#' @export
print.mi_curve <- function(x, ...) {
  what <- if (x$type == "km") "Kaplan-Meier curve" else "Cumulative incidence curve"
  cli::cli_h1(what)
  cli::cli_bullets(c(
    "*" = if (x$m > 1L) "Pooled over {x$m} imputations." else if (isTRUE(x$imputed))
      "One imputation (no between-imputation variance)." else "Complete data.",
    "*" = "Groups: {.val {unique(strata_label(x$curves$strata))}}.",
    "i" = "Use {.fn tbl_km}, {.fn tbl_cif} or {.fn mi_plot_curve}."
  ))
  invisible(x)
}
