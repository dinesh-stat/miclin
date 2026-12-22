#' Negative control outcome analysis
#'
#' `mi_negative_control()` repeats the primary analysis for one or more
#' **negative control outcomes**: outcomes that the treatment cannot
#' affect, but that share the confounding structure of the outcome of
#' interest (Lipsitch, Tchetgen Tchetgen and Cohen 2010). After adequate
#' adjustment their effect estimates should be close to the null; an
#' estimate whose confidence interval excludes the null points to residual
#' confounding or other bias in the design.
#'
#' Each outcome is analysed with [mi_model()] on the same `x`: the same
#' imputations and the same matching or weighting, pooled by Rubin's rules.
#'
#' With three or more negative controls on a ratio (or difference) scale,
#' an **empirical null distribution** is estimated: the log estimates are
#' modelled as normal with mean \eqn{\mu} (systematic error) and variance
#' \eqn{\tau^2} plus their own squared standard error, fitted by maximum
#' likelihood (Schuemie et al. 2014). When `primary` is given, its estimate
#' is then **calibrated**: the log estimate minus \eqn{\mu}, with standard
#' error \eqn{\sqrt{se^2 + \tau^2 + se(\hat\mu)^2}}{sqrt(se^2 + tau^2 + se(mu)^2)},
#' where \eqn{se(\hat\mu)} is the standard error of the estimated
#' systematic error, giving a calibrated confidence interval and p-value.
#' With fewer than 5 negative controls a warning says that the empirical
#' null is imprecise (its SD is often estimated as 0); treat the calibration
#' as a sensitivity analysis.
#'
#' @param x A data frame, a `mids` or `mi_mids`, or a result of [mi_match()]
#'   or [mi_weight()]: the data and design of the primary analysis.
#' @param outcomes A (named) list of outcome model formulas, one per
#'   negative control, with the treatment on the right, such as
#'   `list(fracture = Surv(time_fx, fx) ~ treated)`.
#' @param family Model family, as in [mi_model()]: one value, or one per
#'   outcome.
#' @param term Coefficient to report. Defaults to the treatment of `x` (after
#'   matching or weighting, or declared in [mi_impute()]); otherwise it must
#'   be given.
#' @param primary Optional result of [mi_model()] (or [mi_bootstrap()]) for
#'   the outcome of interest, to calibrate with the empirical null.
#' @param conf.level Confidence level.
#' @param ... Passed to [mi_model()].
#' @return An object of class `"mi_negative_control"`: a list with
#'   `estimates` (one row per negative control with `outcome`, `term`,
#'   `estimate`, `std.error` (log scale for ratios), `conf.low`,
#'   `conf.high`, `p.value` and `excludes_null`), `null` (the empirical null
#'   `mean`, `sd` and the standard error of the mean `se_mean`, on the log
#'   scale, or `NULL` with fewer than three
#'   outcomes) and `calibrated` (the calibrated primary estimate, or
#'   `NULL`). It has `print()` and `tidy()` methods.
#' @references Lipsitch M, Tchetgen Tchetgen E, Cohen T (2010). Negative
#'   controls: a tool for detecting confounding and bias in observational
#'   studies. *Epidemiology* 21, 383-388.
#'
#'   Schuemie MJ, Ryan PB, DuMouchel W, Suchard MA, Madigan D (2014).
#'   Interpreting observational studies: why empirical calibration is needed
#'   to correct p-values. *Statistics in Medicine* 33, 209-218.
#' @export
#' @examples
#' cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
#' set.seed(1)
#' # Outcomes that depend on the confounders but not on treatment.
#' for (k in 1:3) {
#'   rate <- exp(-4 + 0.03 * cc$age + 0.4 * (cc$diabetes == "Yes"))
#'   cc[[paste0("nc_time", k)]] <- pmin(rexp(nrow(cc), rate), 8)
#'   cc[[paste0("nc_event", k)]] <- as.integer(cc[[paste0("nc_time", k)]] < 8)
#' }
#' w <- mi_weight(cc, treated ~ age + sex + diabetes + stage)
#' nc <- mi_negative_control(w, list(
#'   nc1 = survival::Surv(nc_time1, nc_event1) ~ treated,
#'   nc2 = survival::Surv(nc_time2, nc_event2) ~ treated,
#'   nc3 = survival::Surv(nc_time3, nc_event3) ~ treated
#' ), primary = mi_cox(w, survival::Surv(time, event) ~ treated))
#' nc
mi_negative_control <- function(x, outcomes, family = "cox", term = NULL,
                                primary = NULL, conf.level = 0.95, ...) {
  if (inherits(outcomes, "formula")) outcomes <- list(outcomes)
  if (!is.list(outcomes) || length(outcomes) == 0L ||
      !all(vapply(outcomes, inherits, logical(1), "formula"))) {
    cli::cli_abort("{.arg outcomes} must be a list of outcome model formulas.")
  }
  nm <- names(outcomes) %||% rep("", length(outcomes))
  nm[!nzchar(nm)] <- vapply(outcomes[!nzchar(nm)], function(f) {
    paste(deparse(f[[2]], width.cutoff = 500L), collapse = "")
  }, character(1))
  names(outcomes) <- nm
  if (!length(family) %in% c(1L, length(outcomes))) {
    cli::cli_abort("{.arg family} must have one value or one per outcome.")
  }
  family <- rep_len(family, length(outcomes))
  ok_fam <- c("cox", "logistic", "linear", "poisson")
  if (!all(family %in% ok_fam)) {
    cli::cli_abort("{.arg family} must be one of {.val {ok_fam}}.")
  }
  ratio <- family != "linear"
  if (length(unique(ratio)) > 1L) {
    cli::cli_abort("Mix ratio families with {.val linear} in separate calls; their scales differ.")
  }
  ratio <- ratio[1]
  check_conf_level(conf.level)
  if (!is.null(primary) && !inherits(primary, c("mi_pooled", "mi_single"))) {
    cli::cli_abort("{.arg primary} must be a model from {.fn mi_model} or {.fn mi_bootstrap}.")
  }

  rows <- lapply(seq_along(outcomes), function(k) {
    fit <- mi_model(x, outcomes[[k]], family = family[k], ...)
    s <- tidy(fit, conf.int = TRUE, conf.level = conf.level, exponentiate = ratio)
    trm <- term %||% fit$treatment
    i <- resolve_term(trm, as.character(s$term), given = !is.null(term))
    data.frame(outcome = nm[k], term = as.character(s$term[i]), estimate = s$estimate[i],
               std.error = s$std.error[i], conf.low = s$conf.low[i],
               conf.high = s$conf.high[i], p.value = s$p.value[i],
               stringsAsFactors = FALSE)
  })
  est <- do.call(rbind, rows)
  null_value <- if (ratio) 1 else 0
  est$excludes_null <- est$conf.low > null_value | est$conf.high < null_value
  rownames(est) <- NULL

  emp <- NULL
  cal <- NULL
  if (nrow(est) >= 3L) {
    b <- if (ratio) log(est$estimate) else est$estimate
    emp <- empirical_null(b, est$std.error)
    warn_empirical_null(emp, nrow(est))
    if (!is.null(primary)) {
      ps <- tidy(primary, conf.int = TRUE, conf.level = conf.level, exponentiate = ratio)
      trm <- term %||% primary$treatment
      i <- resolve_term(trm, as.character(ps$term), given = !is.null(term))
      bp <- if (ratio) log(ps$estimate[i]) else ps$estimate[i]
      se <- sqrt(ps$std.error[i]^2 + emp[["sd"]]^2 + emp[["se_mean"]]^2)
      bc <- bp - emp[["mean"]]
      z <- stats::qnorm(1 - (1 - conf.level) / 2)
      back <- if (ratio) exp else identity
      cal <- data.frame(term = as.character(ps$term[i]), estimate = back(bp),
                        calibrated = back(bc), std.error = se,
                        conf.low = back(bc - z * se), conf.high = back(bc + z * se),
                        p.value = 2 * stats::pnorm(-abs(bc / se)),
                        stringsAsFactors = FALSE)
    }
  } else if (!is.null(primary)) {
    cli::cli_warn("Calibration needs at least three negative control outcomes; {.arg primary} is ignored.")
  }
  structure(list(estimates = est, null = emp, calibrated = cal, ratio = ratio,
                 family = family, conf.level = conf.level),
            class = "mi_negative_control")
}

# Say when the empirical null is imprecise (few controls) or has SD 0.
warn_empirical_null <- function(emp, k) {
  if (k < 5L) {
    cli::cli_warn(c(
      "Only {k} negative control outcomes: the empirical null is imprecise{if (emp[['sd']] == 0) ' and its SD is estimated as 0' else ''}.",
      "i" = "Use 5 or more for calibration; the calibrated interval includes the \\
             uncertainty of the null mean but not of its SD."
    ))
  } else if (emp[["sd"]] == 0) {
    cli::cli_warn(c(
      "The empirical null SD is estimated as 0: the negative control estimates \\
       vary no more than their standard errors.",
      "i" = "Calibration then only shifts the estimate by the null mean and adds \\
             its standard error."
    ))
  }
  invisible()
}

# Maximum likelihood estimate of the empirical null: b_i ~ N(mu, tau^2 +
# se_i^2). For a given tau the MLE of mu is the precision-weighted mean, so
# the likelihood is profiled over tau (which may be 0).
empirical_null <- function(b, se) {
  mu_at <- function(tau) {
    w <- 1 / (tau^2 + se^2)
    sum(w * b) / sum(w)
  }
  nll <- function(tau) -sum(stats::dnorm(b, mu_at(tau), sqrt(tau^2 + se^2), log = TRUE))
  upper <- max(stats::sd(b) * 3, max(se), 1e-3)
  tau <- stats::optimize(nll, c(0, upper), tol = 1e-8)$minimum
  if (nll(0) <= nll(tau)) tau <- 0
  # Standard error of the estimated systematic error mu: never zero, so the
  # calibrated interval keeps the uncertainty of the null even when tau = 0.
  c(mean = mu_at(tau), sd = tau, se_mean = sqrt(1 / sum(1 / (tau^2 + se^2))))
}

#' @export
print.mi_negative_control <- function(x, ...) {
  cli::cli_h1("Negative control outcomes")
  est <- x$estimates
  k <- sum(est$excludes_null)
  null_value <- if (x$ratio) 1 else 0
  cli::cli_bullets(c(
    "*" = "{nrow(est)} negative control outcome{?s}; {k} with a {round(100 * x$conf.level)}% CI excluding {null_value}.",
    if (k > 0) c("!" = "An association with a negative control suggests residual confounding or other bias.")
  ))
  show <- est
  show[] <- lapply(show, function(v) if (is.numeric(v)) signif(v, 3) else v)
  cli::cli_text("")
  print(show, row.names = FALSE)
  if (!is.null(x$null)) {
    scale <- if (x$ratio) "log scale" else "difference scale"
    cli::cli_text("")
    cli::cli_bullets(c("*" = "Empirical null ({scale}): mean {signif(x$null[['mean']], 3)}, \\
                       SD {signif(x$null[['sd']], 3)}."))
  }
  if (!is.null(x$calibrated)) {
    cal <- x$calibrated
    cal[] <- lapply(cal, function(v) if (is.numeric(v)) signif(v, 3) else v)
    cli::cli_text("Calibrated primary estimate:")
    print(cal, row.names = FALSE)
  }
  invisible(x)
}

#' @export
tidy.mi_negative_control <- function(x, ...) {
  dplyr::as_tibble(x$estimates)
}
