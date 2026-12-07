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
#'
#' @return An object of class `"mi_curve"`: a list with `curves` (a data
#'   frame with `strata`, `time`, `estimate`, `conf.low`, `conf.high`),
#'   `fits` (the `survfit` objects), `type` (`"km"` or `"cif"`), `m`,
#'   `design` and the inputs. Use [tbl_km()], [tbl_cif()] and [plot_km()].
#' @export
#' @examples
#' cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
#' w <- mi_weight(cc, treated ~ age + sex + diabetes + stage)
#' km <- mi_km(w, survival::Surv(time, event) ~ treated)
#' tbl_km(km, times = c(1, 3, 5))
mi_km <- function(x, formula, weights = NULL, conf.level = 0.95) {
  curve_fit(x, formula, type = "km", weights = weights, cause = NULL,
            conf.level = conf.level)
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
  weighted <- causal || !is.null(weights)
  cluster <- if (causal && info$type == "matching" && !isTRUE(info$replace)) "subclass" else NULL
  m <- n_imputations(x)

  fits <- lapply(seq_len(m), function(i) {
    d <- causal_data(x, i)
    if (!is.null(weights)) {
      check_columns(weights, d, "weights", call = call)
      d$weights <- d[[weights]]
    }
    if (weighted) d <- d[d$weights > 0, , drop = FALSE]
    if (type == "cif") check_status(d, formula, cause, call = call)
    fit_survfit(d, formula, weighted, cluster)
  })

  grid <- sort(unique(unlist(lapply(fits, function(f) f$time))))
  curves <- pool_curves(fits, grid, type, cause, conf.level)
  structure(
    list(curves = curves, fits = fits, type = type, m = m,
         design = if (causal) info$type else if (weighted) "weights" else "none",
         estimand = if (causal) info$estimand else NA_character_,
         estimand_label = if (causal) estimand_label(x) else NA_character_,
         weighted = weighted, formula = formula, cause = cause,
         conf.level = conf.level, x = x, weights = weights),
    class = "mi_curve"
  )
}

check_status <- function(d, formula, cause, call) {
  status <- all.vars(formula[[2]])[2]
  if (!is.factor(d[[status]])) {
    cli::cli_abort("The status {.val {status}} must be a factor whose first level is censoring.",
                   call = call)
  }
  if (is.null(cause) || !cause %in% levels(d[[status]])[-1]) {
    cli::cli_abort("{.arg cause} must be one of {.val {levels(d[[status]])[-1]}}.", call = call)
  }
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
  data.frame(strata = strata, time = sm$time, s = s, se = se,
             stringsAsFactors = FALSE)
}

pool_curves <- function(fits, times, type, cause, conf.level) {
  per <- lapply(fits, curve_at, times = times, type = type, cause = cause)
  key <- paste(per[[1]]$strata, per[[1]]$time, sep = "\r")
  s <- vapply(per, function(p) p$s[match(key, paste(p$strata, p$time, sep = "\r"))],
              numeric(length(key)))
  se <- vapply(per, function(p) p$se[match(key, paste(p$strata, p$time, sep = "\r"))],
               numeric(length(key)))
  s <- matrix(s, nrow = length(key))
  se <- matrix(se, nrow = length(key))
  z <- stats::qnorm(1 - (1 - conf.level) / 2)
  res <- t(vapply(seq_len(nrow(s)), function(r) {
    pool_cloglog(s[r, ], se[r, ], conf.level, z)
  }, numeric(3)))
  est <- res[, 1]
  lo <- res[, 2]
  hi <- res[, 3]
  if (type == "cif") {
    out <- data.frame(estimate = 1 - est, conf.low = 1 - hi, conf.high = 1 - lo)
  } else {
    out <- data.frame(estimate = est, conf.low = lo, conf.high = hi)
  }
  cbind(data.frame(strata = per[[1]]$strata, time = per[[1]]$time,
                   stringsAsFactors = FALSE), out)
}

# Pool survival probabilities on the complementary log-log scale.
pool_cloglog <- function(s, se, conf.level, z) {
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
    p <- mice::pool.scalar(q, u, n = Inf)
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
#' confidence interval, and median (or other quantile) times. `plot_km()`
#' draws the curves with ggplot2.
#'
#' For Kaplan-Meier tables `add_p = TRUE` adds a p-value comparing the
#' groups: the log-rank test for unweighted complete data; the robust score
#' test of a weighted Cox model after matching or weighting; and, for imputed
#' data, the Wald test of a Cox model pooled by Rubin's rules (multivariate
#' D1 test when the grouping has more than two levels).
#'
#' @param x An `mi_curve` from [mi_km()] or [mi_cif()].
#' @param times Times at which to report the estimates.
#' @param probs Quantiles of the time to event to report; `0.5` gives the
#'   median. Use `NULL` for none.
#' @param add_p For `tbl_km()`: add a p-value?
#' @param label Label for the times columns; `"{time}"` is replaced by each
#'   time.
#' @param conf.int For `plot_km()`: draw confidence bands?
#' @return `tbl_km()`, `tbl_cif()`: a gtsummary object of class
#'   `c("tbl_curve", "gtsummary")`. `plot_km()`: a ggplot.
#' @export
#' @examples
#' cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
#' km <- mi_km(cc, survival::Surv(time, event) ~ treated)
#' tbl_km(km, times = c(1, 3, 5))
#' if (requireNamespace("ggplot2", quietly = TRUE)) plot_km(km)
tbl_km <- function(x, times, probs = 0.5, add_p = TRUE,
                   label = "**Time {time}**") {
  check_curve(x, "km")
  tbl_curve(x, times, probs, add_p, label)
}

#' @rdname tbl_km
#' @export
tbl_cif <- function(x, times, probs = NULL, label = "**Time {time}**") {
  check_curve(x, "cif")
  tbl_curve(x, times, probs, add_p = FALSE, label)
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
  fmt <- function(e, l, h) {
    ifelse(is.na(e), NA_character_,
           ifelse(is.na(l),
                  paste0(gtsummary::style_percent(e, digits = 0), "%"),
                  paste0(gtsummary::style_percent(e, digits = 0), "% (",
                         gtsummary::style_percent(l, digits = 0), "%, ",
                         gtsummary::style_percent(h, digits = 0), "%)")))
  }
  stat_cols <- paste0("stat_", seq_along(times))
  rows <- lapply(strata, function(s) {
    a <- at[at$strata == s, , drop = FALSE]
    vals <- fmt(a$estimate, a$conf.low, a$conf.high)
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
  tbl <- gtsummary::modify_source_note(tbl, curve_note(x, add_p && has_groups))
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
    d1 <- mitml_d1(q, u)
    d1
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

curve_note <- function(x, with_p) {
  what <- if (x$type == "km") "Kaplan-Meier survival" else
    paste0("Aalen-Johansen cumulative incidence of ", x$cause)
  design <- switch(x$design,
                   matching = paste0(", weighted by matching (", x$estimand_label %||% x$estimand, ")"),
                   weighting = paste0(", weighted (", x$estimand_label %||% x$estimand, ")"),
                   weights = ", weighted",
                   "")
  pooled <- if (x$m > 1L) {
    paste0("; pooled over m = ", x$m,
           " imputations by Rubin's rules on the complementary log-log scale")
  } else {
    ""
  }
  ptest <- if (!with_p) "" else if (x$m == 1L && !x$weighted) "; p: log-rank test" else
    if (x$m == 1L) "; p: robust score test of a weighted Cox model" else
      "; p: Wald test of a Cox model pooled over imputations"
  paste0(what, design, pooled, ptest, ". NR = not reached.")
}

#' @rdname tbl_km
#' @export
plot_km <- function(x, conf.int = TRUE) {
  if (!inherits(x, "mi_curve")) {
    cli::cli_abort("{.arg x} must come from {.fn mi_km} or {.fn mi_cif}.")
  }
  rlang::check_installed("ggplot2", reason = "to plot curves.")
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
    ggplot2::coord_cartesian(ylim = c(0, 1)) +
    ggplot2::labs(x = "Time", y = ylab, colour = NULL, fill = NULL,
                  caption = if (x$m > 1L) paste0("Pooled over m = ", x$m, " imputations") else NULL) +
    ggplot2::theme_minimal()
}

#' @export
print.mi_curve <- function(x, ...) {
  what <- if (x$type == "km") "Kaplan-Meier curve" else "Cumulative incidence curve"
  cli::cli_h1(what)
  cli::cli_bullets(c(
    "*" = if (x$m > 1L) "Pooled over {x$m} imputations." else "Complete data.",
    "*" = "Groups: {.val {unique(strata_label(x$curves$strata))}}.",
    "i" = "Use {.fn tbl_km}, {.fn tbl_cif} or {.fn plot_km}."
  ))
  invisible(x)
}
