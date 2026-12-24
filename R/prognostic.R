#' Balance on the prognostic score
#'
#' Covariates matter for confounding in proportion to how strongly they
#' predict the outcome. The prognostic score summarises them by that
#' strength: `mi_prognostic_balance()` fits an outcome model in the
#' controls only (so the treatment effect cannot enter it), predicts it for
#' every patient, and reports the standardized mean difference (SMD) of
#' that score before and after matching or weighting, next to the SMDs of
#' the covariates (Stuart, Lee and Leacy 2013). An imbalance in the
#' prognostic score points to residual confounding through the covariates
#' that matter most for the outcome, even when each covariate's SMD looks
#' acceptable.
#'
#' The score is the linear predictor of the model: log odds for a binary
#' outcome (logistic regression), the predicted mean for a continuous
#' outcome (linear regression) and the log relative hazard for a survival
#' outcome (Cox model). It is fitted in all controls before matching. On
#' imputed data the model is refitted in each imputation and the SMDs are
#' averaged over imputations.
#'
#' SMDs are differences in weighted means (treated minus control) divided
#' by the unweighted standard deviation: that of the treated for the ATT,
#' of the controls for the ATC, and the pooled \eqn{\sqrt{(s_1^2 +
#' s_0^2)/2}} otherwise; binary covariates use \eqn{\sqrt{p(1-p)}}. These
#' are the SMDs of [cobalt::bal.tab()] with `binary = "std"`.
#'
#' @param x A result of [mi_match()] or [mi_weight()] with a binary
#'   treatment.
#' @param formula Outcome model: `outcome ~ covariates`, such as
#'   `Surv(time, event) ~ age + sex + stage` or `death ~ age + sex`. The
#'   treatment must not be among the covariates.
#' @param family `"auto"` (Cox for a `Surv()` outcome, logistic for a 0/1
#'   or logical outcome, linear otherwise), `"cox"`, `"logistic"` or
#'   `"linear"`.
#' @return An object of class `"mi_prognostic_balance"`: a data frame with
#'   one row for the prognostic score and one per covariate (or factor
#'   level): `variable`, `smd_before`, `smd_after` (means over imputations)
#'   and `smd_after_max` (largest absolute value over imputations). It has
#'   a `print()` method.
#' @references Stuart EA, Lee BK, Leacy FP (2013). Prognostic score-based
#'   balance measures can be a useful diagnostic for propensity score
#'   methods in comparative effectiveness research. *Journal of Clinical
#'   Epidemiology* 66, S84-S90.
#' @export
#' @examples
#' cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
#' w <- mi_weight(cc, treated ~ age + sex + bmi + stage)
#' mi_prognostic_balance(w, survival::Surv(time, event) ~ age + sex + bmi + stage)
mi_prognostic_balance <- function(x, formula, family = c("auto", "cox", "logistic", "linear")) {
  family <- rlang::arg_match(family)
  check_causal(x)
  check_binary_design(x, "mi_prognostic_balance")
  if (!inherits(formula, "formula") || length(formula) != 3L) {
    cli::cli_abort("{.arg formula} must be a two-sided outcome formula.")
  }
  info <- causal_info(x)
  if (info$treatment %in% all.vars(formula[[3]])) {
    cli::cli_abort("The treatment {.field {info$treatment}} must not be in {.arg formula}: the prognostic score is fitted in the controls.")
  }
  m <- n_imputations(x)
  covs <- all.vars(formula[[3]])
  first <- causal_data(x, 1L, all = TRUE)
  check_columns(unique(c(all.vars(formula), covs)), first, "formula")
  if (family == "auto") {
    lhs <- formula[[2]]
    y <- if (is_surv_call(lhs)) NULL else first[[all.vars(lhs)[1]]]
    family <- if (is_surv_call(lhs)) "cox" else if (is.logical(y) ||
      (is.numeric(y) && all(y[!is.na(y)] %in% c(0, 1)))) "logistic" else "linear"
  }
  per <- lapply(seq_len(m), function(i) {
    d <- if (i == 1L) first else causal_data(x, i, all = TRUE)
    tr <- treated_flag(d, info)
    ctrl <- d[tr == 0L, , drop = FALSE]
    environment(formula) <- environment()
    fit <- switch(family,
      cox = survival::coxph(formula, data = ctrl),
      logistic = stats::glm(formula, family = stats::binomial(), data = ctrl),
      linear = stats::lm(formula, data = ctrl)
    )
    score <- if (family == "cox") {
      stats::predict(fit, newdata = d, type = "lp", reference = "zero")
    } else if (family == "logistic") {
      stats::predict(fit, newdata = d, type = "link")
    } else {
      stats::predict(fit, newdata = d)
    }
    X <- cbind(prognostic_score = as.numeric(score), dummy_columns(d, covs))
    one <- rep(1, nrow(d))
    rbind(before = vapply(X, w_smd, numeric(1), tr = tr, w = one, estimand = info$estimand),
          after = vapply(X, w_smd, numeric(1), tr = tr, w = d$weights, estimand = info$estimand))
  })
  vars <- colnames(per[[1]])
  get <- function(row) matrix(vapply(per, function(p) p[row, ], numeric(length(vars))),
                              ncol = m)
  out <- data.frame(variable = vars,
                    smd_before = rowMeans(get("before")),
                    smd_after = rowMeans(get("after")),
                    smd_after_max = apply(abs(get("after")), 1, max),
                    stringsAsFactors = FALSE)
  out$variable[1] <- "Prognostic score"
  rownames(out) <- NULL
  structure(out, class = c("mi_prognostic_balance", "data.frame"), family = family, m = m,
            type = info$type, estimand = info$estimand)
}

# Weighted standardized mean difference, standardized as cobalt does.
w_smd <- function(v, tr, w, estimand) {
  keep <- !is.na(v)
  v <- v[keep]
  tr <- tr[keep]
  w <- w[keep]
  binary <- all(v %in% c(0, 1))
  s2 <- function(a) {
    if (binary) {
      p <- mean(v[tr == a])
      p * (1 - p)
    } else {
      stats::var(v[tr == a])
    }
  }
  est <- toupper(estimand %||% "ATE")
  denom <- switch(est, ATT = sqrt(s2(1L)), ATC = sqrt(s2(0L)), sqrt((s2(1L) + s2(0L)) / 2))
  sel1 <- tr == 1L & w > 0
  sel0 <- tr == 0L & w > 0
  diff <- stats::weighted.mean(v[sel1], w[sel1]) - stats::weighted.mean(v[sel0], w[sel0])
  if (!is.finite(denom) || denom == 0) return(if (abs(diff) < 1e-12) 0 else NA_real_)
  diff / denom
}

#' @export
print.mi_prognostic_balance <- function(x, ...) {
  if (is.null(attr(x, "family"))) return(NextMethod())
  m <- attr(x, "m")
  model <- switch(attr(x, "family"), cox = "Cox model (log relative hazard)",
                  logistic = "logistic model (log odds)", linear = "linear model (predicted mean)")
  cli::cli_h1("Prognostic score balance")
  cli::cli_bullets(c(
    "*" = "Prognostic score from a {model} fitted in the controls.",
    "*" = "Standardized mean differences (treated minus control), {attr(x, 'estimand')}\\
           {if (m > 1L) paste0(', averaged over ', m, ' imputations') else ''}."
  ))
  show <- as.data.frame(unclass(x))
  attributes(show) <- attributes(show)[c("names", "row.names", "class")]
  show[] <- lapply(show, function(v) if (is.numeric(v)) round(v, 3) else v)
  print(show, row.names = FALSE)
  invisible(x)
}
