#' E-values for unmeasured confounding
#'
#' `mi_evalue()` computes the E-value of VanderWeele and Ding (2017): the
#' minimum strength of association, on the risk ratio scale, that an
#' unmeasured confounder would need to have with both the treatment and the
#' outcome, conditional on the measured covariates, to fully explain away
#' the observed association. It is given for the point estimate and for the
#' confidence limit closest to the null (1 when the interval includes the
#' null).
#'
#' For a risk ratio \eqn{RR > 1}, \eqn{E = RR + \sqrt{RR (RR - 1)}}; ratios
#' below 1 are inverted first. Odds and hazard ratios are converted to the
#' risk ratio scale first:
#'
#' * rare outcome (`rare = TRUE`, under about 15% by the end of follow-up):
#'   used as they are;
#' * common outcome: \eqn{RR \approx \sqrt{OR}} and
#'   \eqn{RR \approx (1 - 0.5^{\sqrt{HR}}) / (1 - 0.5^{\sqrt{1/HR}})}.
#'
#' Differences are converted to the risk ratio scale as well:
#'
#' * a **risk difference** \eqn{RD} with reference-group risk \eqn{p_0}
#'   gives \eqn{RR = (p_0 + RD) / p_0}, applied to the estimate and to each
#'   confidence limit with \eqn{p_0} treated as known. For
#'   [mi_surv_contrast()] \eqn{p_0} is the reference group's risk of the
#'   event at each time (one minus survival, or the cumulative incidence),
#'   averaged over imputations, and a difference in survival is read as minus
#'   the difference in risk;
#' * a **mean difference** \eqn{MD} (such as an RMST difference) is
#'   standardized by the outcome's standard deviation, \eqn{d = MD / SD}, and
#'   converted with \eqn{RR \approx \exp(0.91 d)} (VanderWeele and Ding
#'   2017, after Hasselblad and Hedges 1995), as in `EValue::evalues.MD()`.
#'   For [mi_rmst()] the SD is that of the restricted survival time
#'   \eqn{\min(T, \tau)}, from the Kaplan-Meier curves
#'   (\eqn{2\int_0^\tau t S(t) dt - RMST^2}), pooled over the groups and
#'   imputations. The conversion assumes a roughly normal outcome, which a
#'   restricted time with many patients at \eqn{\tau} is not, so read it as
#'   approximate.
#'
#' @param x An `mi_pooled` or `mi_single` model (Cox, Fine-Gray, logistic or
#'   Poisson), a result of [mi_surv_contrast()] or [mi_rmst()], or a single
#'   estimate.
#' @param conf.low,conf.high For a numeric `x`: its confidence limits.
#' @param type `"HR"`, `"OR"`, `"RR"`, `"RD"` (risk difference) or `"MD"`
#'   (mean difference). Taken from `x` when it is a model or a result.
#' @param rare Is the outcome rare? Matters for hazard and odds ratios.
#' @param term For a model: the coefficient. Defaults to the treatment (of
#'   [mi_match()] or [mi_weight()], or declared in [mi_impute()]); for other
#'   models give it explicitly.
#' @param true The value to test against: by default 1 for ratios and 0
#'   for differences (no effect).
#' @param p0 For `type = "RD"` with a number: the risk in the reference
#'   group.
#' @param sd For `type = "MD"` with a number, or to override the default
#'   for an RMST difference: the standard deviation of the outcome.
#' @param ... Not used.
#' @return An object of class `"mi_evalue"`: a data frame with `type`,
#'   `estimate`, `conf.low`, `conf.high`, `rr` (the estimate on the risk
#'   ratio scale), `evalue_estimate` and `evalue_ci`.
#' @references VanderWeele TJ, Ding P (2017). Sensitivity analysis in
#'   observational research: introducing the E-value. *Annals of Internal
#'   Medicine* 167, 268-274. \doi{10.7326/M16-2607}
#' @export
#' @examples
#' mi_evalue(3.9, 1.8, 8.7, type = "RR")
#' mi_evalue(0.70, 0.55, 0.89, type = "HR")
#' mi_evalue(-0.08, -0.14, -0.02, type = "RD", p0 = 0.27)
#' cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
#' w <- mi_weight(cc, treated ~ age + sex + diabetes + stage)
#' mi_evalue(mi_cox(w, survival::Surv(time, event) ~ treated))
mi_evalue <- function(x, conf.low = NULL, conf.high = NULL, type = NULL,
                      rare = FALSE, term = NULL, true = NULL, p0 = NULL, sd = NULL, ...) {
  if (inherits(x, "mi_surv_contrast")) return(evalue_surv_contrast(x, rare, true))
  if (inherits(x, "mi_rmst")) return(evalue_rmst(x, true, sd))
  if (inherits(x, c("mi_pooled", "mi_single"))) {
    type <- type %||% switch(x$family, cox = "HR", finegray = "HR",
                             logistic = "OR", poisson = "RR",
                             cli::cli_abort("E-values need a ratio; linear models are not supported."))
    s <- summary(x)
    k <- resolve_term(term %||% x$treatment, s$term,
                      given = !is.null(term))
    est <- s[[2]][k]
    conf.low <- s$conf.low[k]
    conf.high <- s$conf.high[k]
    term <- s$term[k]
  } else {
    if (is.null(type)) cli::cli_abort("Give {.arg type}: {.val HR}, {.val OR}, {.val RR}, {.val RD} or {.val MD}.")
    type <- toupper(type)
    diff_type <- type %in% c("RD", "MD")
    if (!is.numeric(x) || length(x) != 1L || is.na(x) || (!diff_type && x <= 0)) {
      cli::cli_abort("{.arg x} must be a model or a single {if (diff_type) 'number' else 'positive ratio'}.")
    }
    est <- x
    term <- NA_character_
  }
  type <- rlang::arg_match0(toupper(type), c("HR", "OR", "RR", "RD", "MD"), arg_nm = "type")
  if (type == "RD") {
    if (!is.numeric(p0) || length(p0) != 1L || is.na(p0) || p0 <= 0 || p0 >= 1) {
      cli::cli_abort("A risk difference needs {.arg p0}, the risk in the reference group (between 0 and 1).")
    }
    if (p0 + est <= 0 || p0 + est >= 1) {
      cli::cli_abort("{.arg p0} plus the risk difference must be between 0 and 1.")
    }
  }
  if (type == "MD" && (!is.numeric(sd) || length(sd) != 1L || is.na(sd) || sd <= 0)) {
    cli::cli_abort("A mean difference needs {.arg sd}, the outcome's standard deviation.")
  }
  evalue_row(term, type, rare, est, conf.low %||% NA_real_, conf.high %||% NA_real_,
             true, p0 = p0, sd = sd)
}

# Estimate and limits on the risk ratio scale, then E-values.
evalue_row <- function(term, type, rare, est, lo, hi, true, p0 = NULL, sd = NULL) {
  true <- true %||% if (type %in% c("RD", "MD")) 0 else 1
  to_rr <- function(v) {
    if (is.null(v) || is.na(v)) return(NA_real_)
    switch(type,
           RR = v,
           OR = if (rare) v else sqrt(v),
           HR = if (rare) v else (1 - 0.5^sqrt(v)) / (1 - 0.5^sqrt(1 / v)),
           # the reference risk is treated as known
           RD = max(p0 + v, 1e-12) / p0,
           # standardized mean difference to an approximate risk ratio
           MD = exp(0.91 * v / sd))
  }
  rr <- to_rr(est)
  rr_true <- to_rr(true)
  e_of <- function(r) {
    if (is.na(r)) return(NA_real_)
    r <- r / rr_true
    if (r < 1) r <- 1 / r
    r + sqrt(r * (r - 1))
  }
  e_ci <- if (is.na(lo) || is.na(hi)) {
    NA_real_
  } else if (lo <= true && true <= hi) {
    1
  } else if (est > true) {
    e_of(to_rr(lo))
  } else {
    e_of(to_rr(hi))
  }
  structure(
    data.frame(term = term, type = type, rare = rare, estimate = est,
               conf.low = lo, conf.high = hi, rr = rr,
               evalue_estimate = e_of(rr), evalue_ci = e_ci,
               stringsAsFactors = FALSE),
    class = c("mi_evalue", "data.frame")
  )
}

evalue_surv_contrast <- function(x, rare, true) {
  if (attr(x, "measure") != "difference") {
    if (attr(x, "type") == "cif") {
      rows <- lapply(seq_len(nrow(x)), function(i) {
        evalue_row(paste0(x$term[i], " at ", x$time[i]), "RR", rare, x$estimate[i],
                   x$conf.low[i], x$conf.high[i], true)
      })
      return(bind_evalues(rows))
    }
    cli::cli_abort("For a ratio of survival use {.code measure = \"difference\"}: \
                    E-values need the risk of the event.")
  }
  ref <- attr(x, "ref_risk")
  km <- attr(x, "type") == "km"
  # a difference in survival of `true` is a difference in risk of -true
  if (km && !is.null(true)) true <- -true
  rows <- lapply(seq_len(nrow(x)), function(i) {
    p0 <- ref$risk[match(x$time[i], ref$time)]
    # a difference in survival is minus the difference in risk
    est <- if (km) -x$estimate[i] else x$estimate[i]
    lims <- c(x$conf.low[i], x$conf.high[i])
    if (km) lims <- rev(-lims)
    if (!is.finite(p0) || p0 <= 0 || p0 >= 1) {
      cli::cli_abort("The reference risk at time {x$time[i]} is 0 or 1; no E-value.")
    }
    evalue_row(paste0(x$term[i], " at ", x$time[i]), "RD", FALSE, est, lims[1], lims[2],
               true, p0 = p0)
  })
  bind_evalues(rows)
}

evalue_rmst <- function(x, true, sd) {
  k <- grep(" vs ", x$term, fixed = TRUE)
  if (!length(k)) cli::cli_abort("{.arg x} has no difference between groups.")
  sds <- attr(x, "sd")
  if (is.null(sd)) {
    if (is.null(sds)) cli::cli_abort("Give {.arg sd}.")
    # pooled standard deviation of the restricted survival time
    sd <- sqrt(mean(sds^2))
  }
  rows <- lapply(k, function(i) {
    evalue_row(x$term[i], "MD", FALSE, x$estimate[i], x$conf.low[i], x$conf.high[i],
               true, sd = sd)
  })
  out <- bind_evalues(rows)
  attr(out, "sd") <- sd
  out
}

bind_evalues <- function(rows) {
  out <- do.call(rbind, lapply(rows, as.data.frame))
  rownames(out) <- NULL
  class(out) <- c("mi_evalue", "data.frame")
  out
}

# Find one model term by exact name, else by unique prefix (a factor or
# logical treatment `treated` gives the coefficient `treatedYes` or
# `treatedTRUE`). Never falls back to another term.
resolve_term <- function(term, terms, given = TRUE, call = rlang::caller_env()) {
  if (is.null(term) || length(term) != 1L || is.na(term)) {
    # no stored treatment: never fall back to the first term
    cli::cli_abort(c(
      "Give {.arg term}: the model has no stored treatment.",
      "i" = "Model terms: {.val {terms}}."
    ), call = call)
  }
  k <- which(terms == term)
  if (length(k) == 0L) k <- which(startsWith(terms, term))
  if (length(k) == 1L) return(k)
  what <- if (given) "{.arg term}" else "The treatment"
  if (length(k) == 0L) {
    cli::cli_abort(c(
      paste(what, "{.val {term}} matches no model term."),
      "i" = "Model terms: {.val {terms}}."
    ), call = call)
  }
  cli::cli_abort(c(
    paste(what, "{.val {term}} matches several model terms: {.val {terms[k]}}."),
    "i" = "Give the exact coefficient name in {.arg term}."
  ), call = call)
}

#' @export
print.mi_evalue <- function(x, ...) {
  if (!all(c("type", "estimate", "evalue_estimate", "evalue_ci") %in% names(x))) {
    return(NextMethod())
  }
  cli::cli_h1("E-value")
  for (i in seq_len(nrow(x))) {
    r <- x[i, ]
    conv <- switch(r$type,
                   RD = " (risk difference converted to a risk ratio with the reference risk)",
                   MD = " (mean difference standardized and converted to an approximate risk ratio)",
                   if (r$type != "RR" && !r$rare) paste0(" (", r$type, " converted to the risk ratio scale for a common outcome)") else "")
    lab <- if (is.na(r$term)) r$type else paste0(r$type, " ", r$term)
    cli::cli_bullets(c(
      "*" = "{lab}: {signif(r$estimate, 3)} ({signif(r$conf.low, 3)} to {signif(r$conf.high, 3)}){conv}.",
      "*" = "E-value for the estimate: {.strong {formatC(r$evalue_estimate, format = 'f', digits = 2)}}; for the confidence limit: {.strong {formatC(r$evalue_ci, format = 'f', digits = 2)}}.",
      "i" = "An unmeasured confounder associated with both treatment and outcome by a risk ratio of {formatC(r$evalue_estimate, format = 'f', digits = 2)} each could explain away the estimate; weaker confounding could not."
    ))
  }
  invisible(x)
}
