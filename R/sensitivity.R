#' Delta-adjustment sensitivity analysis for data missing not at random
#'
#' `mi_sensitivity()` asks how the result would change if the patients with
#' a missing value of `variable` differed systematically from what the
#' imputation model (which assumes missing at random) predicts. For each
#' `delta` it shifts the imputed values of `variable`, refits the outcome
#' model in every imputed dataset and pools the estimates with Rubin's
#' rules (a pattern-mixture "delta adjustment").
#'
#' * Continuous variables: `delta` is added to every imputed value.
#' * Binary variables (a two-level factor or a 0/1 number): `delta` is a
#'   shift on the log-odds scale. In each imputed dataset a logistic model
#'   for `variable` is fitted to the observed values with the predictors of
#'   the imputation model (`predictorMatrix`), coefficients are drawn from
#'   their approximate posterior as in `mice`'s `logreg` method, and the
#'   missing values are drawn again with probability
#'   \eqn{\mathrm{logit}^{-1}(x\beta + \delta)}.
#'
#' `delta = 0` reproduces the original imputations. Only `variable` is
#' shifted: the other imputed variables are not imputed again given the
#' shifted values, so the analysis is a single-variable sensitivity
#' analysis. A `delta` at which the confidence interval starts to include
#' the null is a "tipping point".
#'
#' @param x A `mids` or `mi_mids` object.
#' @param variable Name of the imputed variable to shift.
#' @param delta Numeric vector of shifts; include 0 for the reference.
#' @param formula,family,cause Outcome model, as in [mi_model()] (complete
#'   data within each imputation, model-based variance).
#' @param term Coefficient to report. Defaults to the first term of the
#'   model.
#' @param seed Seed for drawing binary values; `NULL` leaves the random
#'   number generator as it is.
#' @param ... Passed to the model function.
#' @param object An `mi_sensitivity` object.
#' @return An object of class `"mi_sensitivity"`: a data frame with one row
#'   per `delta` and columns `delta`, `term`, `estimate`, `conf.low`,
#'   `conf.high` and `p.value` (ratios except for linear models). It has
#'   `print()`, `tidy()`, `plot()` and `autoplot()` methods.
#' @references van Buuren S (2018). *Flexible Imputation of Missing Data*,
#'   2nd edition, section 9.2. Chapman and Hall/CRC.
#' @export
#' @examples
#' \donttest{
#' imp <- mi_impute(miclin_cohort, treatment = "treated", time = "time",
#'                  event = "event", id = "id", m_rule = "fixed", m = 3,
#'                  seed = 1, check = FALSE)
#' s <- mi_sensitivity(imp, "egfr", delta = c(-20, -10, 0, 10),
#'                     formula = survival::Surv(time, event) ~ treated + egfr)
#' s
#' if (requireNamespace("ggplot2", quietly = TRUE)) plot(s)
#' }
mi_sensitivity <- function(x, variable, delta, formula, family = "cox",
                           term = NULL, cause = NULL, seed = NULL, ...) {
  if (!mice::is.mids(x)) {
    cli::cli_abort(c(
      "{.arg x} must be imputed data ({.cls mids}).",
      "i" = "Run the sensitivity analysis on the imputation, before matching or weighting."
    ))
  }
  if (!is.character(variable) || length(variable) != 1L || !variable %in% names(x$data)) {
    cli::cli_abort("{.arg variable} must be the name of one column of the imputed data.")
  }
  if (!is.numeric(delta) || length(delta) == 0L || anyNA(delta)) {
    cli::cli_abort("{.arg delta} must be a numeric vector.")
  }
  where <- x$where[, variable]
  if (!any(where)) cli::cli_abort("{.val {variable}} has no imputed values.")
  obs <- x$data[[variable]]
  kind <- if (is.factor(obs) && nlevels(obs) == 2L) {
    "binary"
  } else if (is.numeric(obs) && all(stats::na.omit(obs) %in% c(0, 1))) {
    "binary"
  } else if (is.numeric(obs)) {
    "continuous"
  } else {
    cli::cli_abort("{.val {variable}} must be numeric or binary to be shifted.")
  }
  if (!is.null(seed)) set.seed(seed)
  family <- rlang::arg_match(family, c("cox", "finegray", "logistic", "linear", "poisson"))
  preds <- names(which(x$predictorMatrix[variable, ] == 1))
  rows <- lapply(delta, function(dl) {
    fits <- lapply(seq_len(x$m), function(i) {
      d <- mice::complete(x, action = i)
      if (dl != 0) d[[variable]] <- shift_variable(d, variable, where, kind, dl, preds)
      d$.row <- seq_len(nrow(d))
      fit_model(d, formula, family = family, weighted = FALSE, cluster = NULL,
                robust = FALSE, ties = "efron", cause = cause, ...)
    })
    pooled <- mice::pool(mice::as.mira(fits))
    s <- summary(pooled, conf.int = TRUE, exponentiate = family != "linear")
    k <- if (is.null(term)) 1L else match(term, as.character(s$term))
    if (is.na(k)) cli::cli_abort("{.arg term} {.val {term}} is not a model term.")
    data.frame(delta = dl, term = as.character(s$term[k]), estimate = s$estimate[k],
               conf.low = s[["conf.low"]][k], conf.high = s[["conf.high"]][k],
               p.value = s$p.value[k], stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  structure(out, class = c("mi_sensitivity", "data.frame"), variable = variable,
            kind = kind, family = family, m = x$m)
}

shift_variable <- function(d, variable, where, kind, delta, preds) {
  v <- d[[variable]]
  if (kind == "continuous") {
    v[where] <- v[where] + delta
    return(v)
  }
  y <- if (is.factor(v)) as.integer(v == levels(v)[2]) else as.numeric(v)
  X <- stats::model.matrix(~ ., data = d[, preds, drop = FALSE])
  Xo <- X[!where, , drop = FALSE]
  yo <- y[!where]
  fit <- suppressWarnings(stats::glm(yo ~ 0 + Xo, family = stats::binomial()))
  beta <- stats::coef(fit)
  ok <- !is.na(beta)
  draw <- rep(0, length(beta))
  vc <- stats::vcov(fit)[ok, ok, drop = FALSE]
  draw[ok] <- beta[ok] + drop(t(chol(vc + diag(1e-10, nrow(vc)))) %*% stats::rnorm(sum(ok)))
  p <- stats::plogis(drop(X[where, , drop = FALSE] %*% draw) + delta)
  new <- stats::rbinom(sum(where), 1, p)
  if (is.factor(v)) {
    v[where] <- levels(v)[new + 1L]
  } else {
    v[where] <- new
  }
  v
}

#' @export
print.mi_sensitivity <- function(x, ...) {
  cli::cli_h1("Delta-adjustment sensitivity analysis")
  scale <- if (attr(x, "kind") == "continuous") "is added to the imputed values" else
    "shifts the log-odds of the imputed values"
  cli::cli_bullets(c(
    "*" = "Variable {.val {attr(x, 'variable')}}; delta {scale}.",
    "*" = "{attr(x, 'm')} imputation{?s}; estimates pooled by Rubin's rules."
  ))
  show <- as.data.frame(unclass(x))
  attr(show, "variable") <- attr(show, "kind") <- attr(show, "family") <- attr(show, "m") <- NULL
  show[] <- lapply(show, function(v) if (is.numeric(v)) signif(v, 3) else v)
  cli::cli_text("")
  print(show, row.names = FALSE)
  invisible(x)
}

#' @rdname mi_sensitivity
#' @export
tidy.mi_sensitivity <- function(x, ...) {
  out <- as.data.frame(unclass(x))
  attr(out, "variable") <- attr(out, "kind") <- attr(out, "family") <- attr(out, "m") <- NULL
  dplyr::as_tibble(out)
}

#' @rdname mi_sensitivity
#' @export
plot.mi_sensitivity <- function(x, ...) {
  rlang::check_installed("ggplot2", reason = "to plot the sensitivity analysis.")
  d <- tidy.mi_sensitivity(x)
  ratio <- attr(x, "family") != "linear"
  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$delta, y = .data$estimate)) +
    ggplot2::geom_hline(yintercept = if (ratio) 1 else 0, linetype = "dashed",
                        colour = "grey40") +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$conf.low, ymax = .data$conf.high),
                         alpha = 0.2) +
    ggplot2::geom_line() +
    ggplot2::geom_point() +
    ggplot2::labs(
      x = paste0("Delta for ", attr(x, "variable"),
                 if (attr(x, "kind") == "binary") " (log-odds)" else ""),
      y = paste0(effect_name(attr(x, "family")), " for ", d$term[1], " (95% CI)")
    ) +
    ggplot2::theme_minimal()
  if (ratio) p <- p + ggplot2::scale_y_log10()
  p
}

#' @rdname mi_sensitivity
#' @exportS3Method ggplot2::autoplot
autoplot.mi_sensitivity <- function(object, ...) {
  plot.mi_sensitivity(object, ...)
}
