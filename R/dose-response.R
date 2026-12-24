#' Dose-response curve for a continuous treatment
#'
#' `mi_dose_response()` estimates the average dose-response curve after
#' [mi_weight()] with `continuous = TRUE`. It fits a weighted marginal
#' structural model of the outcome on a natural cubic spline of the
#' treatment, \eqn{g(E[Y(a)]) = \beta_0 + B(a)^\top \beta}, in each completed
#' data set, so that under the usual assumptions (no unmeasured
#' confounding, positivity, a correct propensity model) the curve is the
#' mean outcome had everyone received dose \eqn{a}. For a survival outcome
#' it fits a weighted Cox model and gives the hazard ratio at each dose
#' against a reference dose.
#'
#' The spline knots are placed once, at quantiles of the observed
#' treatment (which is fully observed, so they are the same in every
#' imputation); `df = 1` gives a model linear in the dose. At each dose the
#' estimate and its delta-method variance are computed on the link scale in
#' each imputation and pooled with Rubin's rules, then transformed back.
#' The variance is robust (sandwich) but treats the weights as fixed, as for
#' [mi_model()].
#'
#' @param x A result of [mi_weight()] with `continuous = TRUE`.
#' @param formula `outcome ~ treatment` or `Surv(time, event) ~ treatment`;
#'   only the treatment on the right side (the weights do the adjustment).
#' @param family `"linear"`, `"logistic"` or `"cox"`; by default `"cox"` for
#'   a `Surv()` outcome, `"logistic"` for a 0/1 outcome and `"linear"`
#'   otherwise.
#' @param dose Doses at which to estimate the curve. By default 25 values
#'   from the 5th to the 95th percentile of the treatment, where the data
#'   are dense enough.
#' @param df Degrees of freedom of the spline (1 for a linear term).
#' @param reference For `"cox"`: the reference dose of the hazard ratios
#'   (the median by default).
#' @param conf.level Confidence level.
#' @return An object of class `"mi_dose_response"`: a data frame with
#'   `dose`, `estimate` (mean outcome, risk, or hazard ratio against
#'   `reference`), `std.error` (on the link scale), `conf.low` and
#'   `conf.high`. It has `print()` and `plot()` methods.
#' @references Robins JM, Hernan MA, Brumback B (2000). Marginal structural
#'   models and causal inference in epidemiology. *Epidemiology* 11,
#'   550-560.
#' @export
#' @examples
#' set.seed(1)
#' n <- 400
#' d <- data.frame(age = stats::rnorm(n, 60, 10), sex = stats::rbinom(n, 1, 0.5))
#' d$dose <- 5 + 0.05 * (d$age - 60) + 0.5 * d$sex + stats::rnorm(n)
#' d$y <- 2 + 0.6 * d$dose + 0.03 * d$age + stats::rnorm(n)
#' w <- mi_weight(d, dose ~ age + sex, continuous = TRUE)
#' mi_dose_response(w, y ~ dose, df = 1)
mi_dose_response <- function(x, formula, family = NULL, dose = NULL, df = 3L,
                             reference = NULL, conf.level = 0.95) {
  check_causal(x, "mi_dose_response")
  info <- causal_info(x)
  if (!isTRUE(info$continuous)) {
    cli::cli_abort("{.fn mi_dose_response} needs {.code mi_weight(..., continuous = TRUE)}.")
  }
  trt <- info$treatment
  if (!inherits(formula, "formula") || length(formula) != 3L ||
      !identical(all.vars(formula[[3]]), trt)) {
    cli::cli_abort("{.arg formula} must be {.code outcome ~ {trt}}.")
  }
  check_count(df, "df", min = 1L)
  conf.level <- check_conf_level(conf.level)
  surv <- is_surv_call(formula[[2]])
  d1 <- causal_data(x, 1L)
  a <- d1[[trt]]
  if (is.null(family)) {
    y <- if (surv) NULL else eval(formula[[2]], d1, environment(formula))
    family <- if (surv) "cox" else if (all(y %in% c(0, 1, NA))) "logistic" else "linear"
  }
  family <- rlang::arg_match0(family, c("linear", "logistic", "cox"))
  if (surv != (family == "cox")) {
    cli::cli_abort("Use {.code family = \"cox\"} with a {.code Surv()} outcome, and only then.")
  }
  dose <- dose %||% seq(stats::quantile(a, 0.05), stats::quantile(a, 0.95), length.out = 25)
  if (!is.numeric(dose) || !length(dose) || anyNA(dose)) {
    cli::cli_abort("{.arg dose} must be numbers.")
  }
  if (any(dose < min(a) | dose > max(a))) {
    cli::cli_abort("{.arg dose} must lie within the observed range of {.field {trt}}.")
  }
  if (family == "cox") {
    reference <- reference %||% stats::median(a)
    if (!is.numeric(reference) || length(reference) != 1L) {
      cli::cli_abort("{.arg reference} must be a single dose.")
    }
  }
  # spline basis fixed from the observed doses
  bounds <- range(a)
  knots <- if (df > 1L) unname(stats::quantile(a, seq_len(df - 1L) / df)) else NULL
  basis <- function(v) {
    if (df == 1L) return(matrix(v, ncol = 1L))
    splines::ns(v, knots = knots, Boundary.knots = bounds)
  }
  rhs <- if (df == 1L) as.name(trt) else
    call("ns", as.name(trt), knots = knots, Boundary.knots = bounds)
  if (df > 1L) rhs[[1]] <- quote(splines::ns)
  f2 <- stats::as.formula(call("~", formula[[2]], rhs), env = environment(formula))
  fit <- suppressMessages(mi_model(x, f2, family = family))
  fits <- if (inherits(fit, "mi_pooled")) fit$fits$analyses else list(fit$fit)
  X <- basis(dose)
  if (family == "cox") {
    X <- sweep(X, 2, basis(reference)[1, ], "-")
  } else {
    X <- cbind(1, X)
  }
  q <- do.call(rbind, lapply(fits, function(f) drop(X %*% stats::coef(f))))
  u <- do.call(rbind, lapply(fits, function(f) rowSums((X %*% stats::vcov(f)) * X)))
  if (family == "cox") u[, abs(dose - reference) < 1e-12] <- NA
  pooled <- pool_scaled(q, pmax(u, 0), scale = rep("identity", length(dose)),
                        null = rep(NA, length(dose)),
                        dfcom = max(1, fit$n - ncol(X)), conf.level = conf.level)
  back <- switch(family, linear = identity, logistic = stats::plogis, cox = exp)
  out <- data.frame(dose = dose, estimate = back(pooled$estimate),
                    std.error = pooled$std.error,
                    conf.low = back(pooled$conf.low), conf.high = back(pooled$conf.high))
  if (family == "cox") {
    k <- abs(dose - reference) < 1e-12
    out$estimate[k] <- 1
    out$conf.low[k] <- out$conf.high[k] <- 1
  }
  structure(out, class = c("mi_dose_response", "data.frame"), family = family,
            treatment = trt, df = df, knots = knots, reference = reference,
            m = length(fits), conf.level = conf.level, variance = fit$variance)
}

#' @export
print.mi_dose_response <- function(x, ...) {
  if (is.null(attr(x, "family"))) return(NextMethod())
  fam <- attr(x, "family")
  what <- switch(fam, linear = "mean outcome", logistic = "risk",
                 cox = paste0("hazard ratio against dose ", signif(attr(x, "reference"), 3)))
  cli::cli_h1("Dose-response of {.field {attr(x, 'treatment')}}")
  m <- attr(x, "m")
  cli::cli_bullets(c(
    "*" = "Weighted marginal structural model; estimate: {what}.",
    "*" = "{if (attr(x, 'df') == 1L) 'Linear in the dose' else paste0('Natural spline with ', attr(x, 'df'), ' degrees of freedom')}{if (m > 1L) paste0('; pooled over ', m, ' imputations') else ''}.",
    "i" = "Standard errors are robust but treat the weights as fixed."
  ))
  tab <- x
  tab[] <- lapply(tab, function(v) signif(v, 3))
  print(as.data.frame(tab)[, c("dose", "estimate", "conf.low", "conf.high")], row.names = FALSE)
  invisible(x)
}

#' @export
plot.mi_dose_response <- function(x, ...) {
  rlang::check_installed("ggplot2", reason = "to plot a dose-response curve.")
  fam <- attr(x, "family")
  ylab <- switch(fam, linear = "Mean outcome", logistic = "Risk",
                 cox = paste0("Hazard ratio vs dose ", signif(attr(x, "reference"), 3)))
  p <- ggplot2::ggplot(as.data.frame(x), ggplot2::aes(x = .data$dose, y = .data$estimate)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$conf.low, ymax = .data$conf.high),
                         fill = "#0072B2", alpha = 0.2) +
    ggplot2::geom_line(colour = "#0072B2", linewidth = 0.8) +
    ggplot2::labs(x = attr(x, "treatment"), y = ylab) +
    ggplot2::theme_minimal()
  if (fam == "cox") p <- p + ggplot2::scale_y_log10() +
    ggplot2::geom_hline(yintercept = 1, linetype = "dashed", colour = "grey50")
  p
}
