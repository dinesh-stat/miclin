#' Delta-adjustment sensitivity analysis for data missing not at random
#'
#' `mi_sensitivity()` asks how the result would change if the patients with
#' a missing value of `variable` differed systematically from what the
#' imputation model (which assumes missing at random) predicts. For each
#' `delta` the data are imputed again with the same settings as `x`
#' (methods, predictor matrix, iterations, `m` and seed), with the imputed
#' values of `variable` shifted by `delta` inside the chained equations
#' (through the `post` argument of [mice::mice()]), so the other imputed
#' variables are imputed given the shifted values. The analysis is then run
#' on each set of imputations and pooled with Rubin's rules (a
#' pattern-mixture "delta adjustment"; van Buuren 2018, section 9.2).
#'
#' * Continuous variables: `delta` is added to every imputed value.
#' * Binary variables (a two-level factor or a 0/1 number): `delta` is a
#'   shift on the log-odds scale. After `variable` is imputed in each
#'   iteration, a logistic model for it is fitted to the observed values
#'   with the predictors of the imputation model, coefficients are drawn
#'   from their approximate posterior as in `mice`'s `logreg` method, and
#'   the missing values are drawn again with probability
#'   \eqn{\mathrm{logit}^{-1}(x\beta + \delta)}.
#'
#' `delta = 0` is exactly the standard analysis of `x`: its imputations are
#' used as they are. The other deltas reuse the seed of `x` (or `seed`), so
#' they share its random numbers and differ from it only by the shift when
#' `x` was made by [mi_impute()] or [mice::mice()] with a seed. A `delta`
#' at which the confidence interval starts to include the null is a
#' "tipping point".
#'
#' The random number stream of the session is saved and restored, so
#' calling `mi_sensitivity()` does not change later random numbers.
#'
#' @param x A `mids` or `mi_mids` object.
#' @param variable Name of the imputed variable to shift.
#' @param delta Numeric vector of shifts; include 0 for the reference.
#' @param formula,family,cause Outcome model for the default analysis,
#'   [mi_model()] on the imputed data (model-based variance).
#' @param analysis Optional function that takes the imputed data (a `mids`
#'   object with the class of `x`) and returns a pooled result that
#'   [generics::tidy()] understands, such as
#'   `function(imp) mi_cox(mi_weight(imp, ps), f)` to repeat the whole
#'   matching or weighting pipeline for every delta. When given, `formula`
#'   and `family` are not needed (give `family` to set the effect scale of
#'   the plot).
#' @param term Coefficient to report (matched by name or, for a factor, by
#'   prefix). Defaults to the treatment declared in [mi_impute()] when it is
#'   in `formula`, or the treatment of the analysis result; otherwise it must
#'   be given.
#' @param seed Seed for the shifted imputations. Defaults to the seed of
#'   `x`.
#' @param shift_where Optional logical vector with one value per row of the
#'   data: only the imputed values of these patients are shifted, for
#'   example `imp$data$treated == 1` to shift only the treated arm. `NULL`
#'   (the default) shifts every imputed value.
#' @param ... Passed to [mi_model()] in the default analysis.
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
mi_sensitivity <- function(x, variable, delta, formula = NULL, family = "cox",
                           term = NULL, cause = NULL, seed = NULL,
                           analysis = NULL, shift_where = NULL, ...) {
  if (!mice::is.mids(x)) {
    cli::cli_abort(c(
      "{.arg x} must be imputed data ({.cls mids}).",
      "i" = "Run the sensitivity analysis on the imputation, before matching or weighting."
    ))
  }
  if (identical(attr(x, "mi_engine"), "smcfcs")) {
    cli::cli_abort(c(
      "{.fn mi_sensitivity} re-runs mice, so it cannot be used on imputations made with smcfcs.",
      "i" = "Impute with {.code engine = \"mice\"} for the sensitivity analysis."
    ))
  }
  if (!is.character(variable) || length(variable) != 1L || !variable %in% names(x$data)) {
    cli::cli_abort("{.arg variable} must be the name of one column of the imputed data.")
  }
  if (!is.numeric(delta) || length(delta) == 0L || anyNA(delta) || any(!is.finite(delta))) {
    cli::cli_abort("{.arg delta} must be a numeric vector.")
  }
  where <- x$where[, variable] & is.na(x$data[[variable]])
  if (!any(where)) cli::cli_abort("{.val {variable}} has no imputed values.")
  mask <- NULL
  if (!is.null(shift_where)) {
    if (!is.logical(shift_where) || length(shift_where) != nrow(x$data) || anyNA(shift_where)) {
      cli::cli_abort("{.arg shift_where} must be a logical vector with one value per row of the data.")
    }
    if (!any(shift_where & where)) {
      cli::cli_abort("{.arg shift_where} selects none of the imputed values of {.val {variable}}.")
    }
    # One 0/1 value per imputed cell, in the order mice stores them.
    mask <- as.integer(shift_where[x$where[, variable]])
  }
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
  family <- rlang::arg_match(family, c("cox", "finegray", "logistic", "linear", "poisson"))
  if (is.null(analysis)) {
    if (is.null(formula)) cli::cli_abort("Give {.arg formula} or {.arg analysis}.")
    dots <- list(...)
    analysis <- function(imp) {
      do.call(mi_model, c(list(imp, formula, family = family, cause = cause), dots))
    }
    term <- term %||% declared_treatment(x, formula)
    if (is.na(term)) {
      cli::cli_abort(c(
        "Give {.arg term}, the coefficient to report.",
        "i" = "{.arg x} has no declared treatment in {.arg formula} \\
               (set {.arg treatment} in {.fn mi_impute})."
      ))
    }
  } else if (!is.function(analysis)) {
    cli::cli_abort("{.arg analysis} must be a function of the imputed data.")
  }
  seed <- seed %||% attr(x, "mi_seed") %||% x$seed
  if (is.null(seed) || is.na(seed)) {
    cli::cli_inform(c("i" = "{.arg x} has no stored seed, so the shifted imputations \\
                       do not share its random numbers; give {.arg seed} to make \\
                       them reproducible."))
    seed <- NA
  }

  # Keep the user's random number stream as it was.
  genv <- globalenv()
  old_seed <- if (exists(".Random.seed", genv, inherits = FALSE)) get(".Random.seed", genv) else NULL
  on.exit({
    if (is.null(old_seed)) {
      if (exists(".Random.seed", genv, inherits = FALSE)) rm(".Random.seed", envir = genv)
    } else {
      assign(".Random.seed", old_seed, envir = genv)
    }
  }, add = TRUE)

  rows <- lapply(delta, function(dl) {
    imp <- if (dl == 0) x else shifted_imputation(x, variable, kind, dl, seed, mask)
    res <- analysis(imp)
    pick_term(res, term, dl, family)
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  structure(out, class = c("mi_sensitivity", "data.frame"), variable = variable,
            kind = kind, family = family, m = x$m,
            shifted = if (is.null(mask)) "all" else "subset")
}

# Impute again with the settings of x, shifting `variable` by delta after
# each of its imputation steps.
shifted_imputation <- function(x, variable, kind, delta, seed, mask = NULL) {
  post <- x$post
  pred <- names(which(x$predictorMatrix[variable, ] != 0))
  # The values are written into the post command as literals, so no
  # `post.globals` (mice 3.20.0 and later) is needed. With a mask, the
  # shift is delta for the selected cells and 0 for the others.
  dl <- sprintf("%.17g", delta)
  if (!is.null(mask)) {
    dl <- paste0(dl, " * c(", paste(mask, collapse = ","), ")")
  }
  shift <- if (kind == "continuous") {
    paste0("imp[[j]][, i] <- imp[[j]][, i] + ", dl)
  } else {
    paste0("imp[[j]][, i] <- miclin:::shift_binary(data, j, r, where, ",
           paste(deparse(pred, width.cutoff = 500L), collapse = ""), ", ", dl, ")")
  }
  post[variable] <- if (nzchar(post[variable])) paste(post[variable], shift, sep = "; ") else shift
  args <- list(data = x$data, m = x$m, method = x$method,
               predictorMatrix = x$predictorMatrix, where = x$where,
               visitSequence = x$visitSequence,
               blots = x$blots, post = post, maxit = x$iteration,
               printFlag = FALSE, ignore = x$ignore)
  if (!is.na(seed)) args$seed <- seed
  # Keep the same random number streams as x when it was made with
  # mice(future = TRUE)
  # (mice 3.20.0 and later; the mids then stores the plan in `future`).
  if (!is.null(x$future) && !isFALSE(x$future) &&
      "future" %in% names(formals(mice::mice))) {
    args$future <- TRUE
  }
  imp <- suppressWarnings(do.call(mice::mice, args))
  attrs <- attributes(x)[setdiff(names(attributes(x)), names(attributes(imp)))]
  attributes(imp) <- c(attributes(imp), attrs)
  class(imp) <- class(x)
  imp
}

# Redraw the missing values of a binary variable with the log-odds shifted
# by delta. Used inside mice's sampler (post), where `data` holds the
# current completed data and `r` the observed-value indicators.
shift_binary <- function(data, j, r, where, pred, delta) {
  v <- data[[j]]
  miss <- where[, j]
  obs <- r[, j]
  y <- if (is.factor(v)) as.integer(v == levels(v)[2]) else as.numeric(v)
  X <- stats::model.matrix(~ ., data = data[, pred, drop = FALSE])
  fit <- suppressWarnings(stats::glm.fit(X[obs, , drop = FALSE], y[obs],
                                         family = stats::binomial()))
  beta <- fit$coefficients
  ok <- !is.na(beta)
  qr_ok <- fit$qr
  vc <- chol2inv(qr_ok$qr[seq_len(qr_ok$rank), seq_len(qr_ok$rank), drop = FALSE])
  draw <- rep(0, length(beta))
  piv <- qr_ok$pivot[seq_len(qr_ok$rank)]
  draw[piv] <- beta[piv] + drop(t(chol(vc + diag(1e-10, nrow(vc)))) %*%
                                  stats::rnorm(length(piv)))
  p <- stats::plogis(drop(X[miss, , drop = FALSE] %*% draw) + delta)
  new <- stats::rbinom(sum(miss), 1, p)
  if (is.factor(v)) factor(levels(v)[new + 1L], levels = levels(v)) else new
}

pick_term <- function(res, term, delta, family) {
  ratio <- if (!is.null(res$family)) res$family != "linear" else family != "linear"
  s <- generics::tidy(res, conf.int = TRUE, exponentiate = ratio)
  k <- resolve_term(term %||% res$treatment, as.character(s$term),
                    given = !is.null(term))
  data.frame(delta = delta, term = as.character(s$term[k]), estimate = s$estimate[k],
             conf.low = s$conf.low[k], conf.high = s$conf.high[k],
             p.value = s$p.value[k], stringsAsFactors = FALSE)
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
  attributes(show) <- attributes(show)[c("names", "row.names", "class")]
  show[] <- lapply(show, function(v) if (is.numeric(v)) signif(v, 3) else v)
  cli::cli_text("")
  print(show, row.names = FALSE)
  invisible(x)
}

#' @rdname mi_sensitivity
#' @export
tidy.mi_sensitivity <- function(x, ...) {
  out <- as.data.frame(unclass(x))
  attributes(out) <- attributes(out)[c("names", "row.names", "class")]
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
