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
#' @param x An `mi_pooled` or `mi_single` model (Cox, Fine-Gray, logistic or
#'   Poisson), or a ratio estimate.
#' @param conf.low,conf.high For a numeric `x`: its confidence limits.
#' @param type `"HR"`, `"OR"` or `"RR"`. Taken from the model family when
#'   `x` is a model.
#' @param rare Is the outcome rare? Matters for hazard and odds ratios.
#' @param term For a model: the coefficient. Defaults to the treatment (of
#'   [mi_match()] or [mi_weight()], or declared in [mi_impute()]); for other
#'   models give it explicitly.
#' @param true The ratio to test against; 1 for no effect.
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
#' cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
#' w <- mi_weight(cc, treated ~ age + sex + diabetes + stage)
#' mi_evalue(mi_cox(w, survival::Surv(time, event) ~ treated))
mi_evalue <- function(x, conf.low = NULL, conf.high = NULL, type = NULL,
                      rare = FALSE, term = NULL, true = 1, ...) {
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
    if (!is.numeric(x) || length(x) != 1L || is.na(x) || x <= 0) {
      cli::cli_abort("{.arg x} must be a model or a single positive ratio.")
    }
    if (is.null(type)) cli::cli_abort("Give {.arg type}: {.val HR}, {.val OR} or {.val RR}.")
    est <- x
    term <- NA_character_
  }
  type <- rlang::arg_match0(toupper(type), c("HR", "OR", "RR"), arg_nm = "type")
  to_rr <- function(v) {
    if (is.null(v) || is.na(v)) return(NA_real_)
    if (rare || type == "RR") return(v)
    if (type == "OR") return(sqrt(v))
    (1 - 0.5^sqrt(v)) / (1 - 0.5^sqrt(1 / v))
  }
  rr <- to_rr(est)
  rr_true <- to_rr(true)
  e_of <- function(r) {
    if (is.na(r)) return(NA_real_)
    r <- r / rr_true
    if (r < 1) r <- 1 / r
    r + sqrt(r * (r - 1))
  }
  lo <- conf.low %||% NA_real_
  hi <- conf.high %||% NA_real_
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
  cli::cli_h1("E-value")
  for (i in seq_len(nrow(x))) {
    r <- x[i, ]
    conv <- if (r$type != "RR" && !r$rare) paste0(" (", r$type, " converted to the risk ratio scale for a common outcome)") else ""
    cli::cli_bullets(c(
      "*" = "{r$type} {signif(r$estimate, 3)} ({signif(r$conf.low, 3)} to {signif(r$conf.high, 3)}){conv}.",
      "*" = "E-value for the estimate: {.strong {formatC(r$evalue_estimate, format = 'f', digits = 2)}}; for the confidence limit: {.strong {formatC(r$evalue_ci, format = 'f', digits = 2)}}.",
      "i" = "An unmeasured confounder associated with both treatment and outcome by a risk ratio of {formatC(r$evalue_estimate, format = 'f', digits = 2)} each could explain away the estimate; weaker confounding could not."
    ))
  }
  invisible(x)
}
