#' @importFrom generics tidy
#' @export
generics::tidy

#' @importFrom generics glance
#' @export
generics::glance

#' Tidy and glance methods for miclin objects
#'
#' [generics::tidy()] and [generics::glance()] methods turn miclin results
#' into plain data frames, ready for ggplot2, gt, flextable, officer or
#' modelsummary.
#'
#' * Models from [mi_model()], [mi_cox()] and [mi_finegray()]: `tidy()` gives
#'   one row per term with `estimate`, `std.error`, `statistic`, `df`,
#'   `p.value`, `conf.low` and `conf.high` (pooled by Rubin's rules for
#'   imputed data), and `glance()` one row describing the fit.
#' * Balance from [mi_balance()]: `tidy()` gives one row per covariate and
#'   sample (`"Unadjusted"`, `"Adjusted"`) with the standardized mean
#'   difference summarised over imputations (mean, median, minimum and
#'   maximum) and the variance ratio and Kolmogorov-Smirnov statistic after
#'   adjustment (means over imputations).
#' * Curves from [mi_km()] and [mi_cif()]: `tidy()` gives the pooled curve
#'   with its confidence limits, by group; with `times`, the estimates at
#'   those times and the numbers at risk (averaged over imputations, and
#'   sums of weights for weighted curves).
#'
#' With `exponentiate = TRUE` the estimate and confidence limits are ratios
#' (hazard, subdistribution hazard, odds or rate ratios); `std.error` and
#' `statistic` stay on the model (log) scale, as in broom.
#'
#' @param x An `mi_pooled` or `mi_single` model, an `mi_balance` or an
#'   `mi_curve` object.
#' @param conf.int Include confidence limits?
#' @param conf.level Confidence level.
#' @param exponentiate Report ratios? Defaults to `TRUE` for every family but
#'   `"linear"`.
#' @param times For curves: times at which to report the estimates and
#'   numbers at risk; `NULL` gives the whole curve. Times beyond the last
#'   follow-up of a group give `NA` estimates, with a warning.
#' @param threshold For `glance()` of a balance: the absolute SMD below which
#'   a covariate counts as balanced.
#' @param ... Not used.
#' @return A data frame (tibble).
#' @name miclin_tidiers
#' @examples
#' cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
#' w <- mi_weight(cc, treated ~ age + sex + diabetes + stage)
#' fit <- mi_cox(w, survival::Surv(time, event) ~ treated)
#' tidy(fit)
#' glance(fit)
#' tidy(mi_balance(w))
#' head(tidy(mi_km(w, survival::Surv(time, event) ~ treated)))
NULL

#' @rdname miclin_tidiers
#' @export
tidy.mi_pooled <- function(x, conf.int = TRUE, conf.level = 0.95,
                           exponentiate = x$family != "linear", ...) {
  s <- summary(x$pooled, conf.int = TRUE, conf.level = conf.level,
               exponentiate = exponentiate)
  term <- as.character(s$term)
  k <- match(term, as.character(x$pooled$pooled$term))
  out <- data.frame(term = term, estimate = s$estimate, std.error = s$std.error,
                    statistic = s$statistic, df = s$df, p.value = s$p.value,
                    conf.low = s[["conf.low"]], conf.high = s[["conf.high"]],
                    fmi = x$pooled$pooled$fmi[k], stringsAsFactors = FALSE)
  out <- blank_not_estimable(out, x)
  if (!conf.int) out$conf.low <- out$conf.high <- NULL
  dplyr::as_tibble(out)
}

#' @rdname miclin_tidiers
#' @export
tidy.mi_single <- function(x, conf.int = TRUE, conf.level = 0.95,
                           exponentiate = x$family != "linear", ...) {
  fit <- x$fit
  b <- stats::coef(fit)
  if (x$family %in% c("cox", "finegray")) b <- b[!is.na(b)]
  se <- sqrt(diag(stats::vcov(fit)))[names(b)]
  df <- if (x$family == "linear" || inherits(fit, "svyglm")) fit$df.residual else Inf
  crit <- stats::qt(1 - (1 - conf.level) / 2, df)
  tr <- if (exponentiate) exp else identity
  out <- data.frame(term = names(b), estimate = tr(b), std.error = unname(se),
                    statistic = unname(b / se), df = df,
                    p.value = unname(2 * stats::pt(-abs(b / se), df)),
                    conf.low = unname(tr(b - crit * se)),
                    conf.high = unname(tr(b + crit * se)),
                    stringsAsFactors = FALSE)
  out$estimate <- unname(out$estimate)
  rownames(out) <- NULL
  out <- blank_not_estimable(out, x)
  if (!conf.int) out$conf.low <- out$conf.high <- NULL
  dplyr::as_tibble(out)
}

#' @rdname miclin_tidiers
#' @export
glance.mi_pooled <- function(x, ...) {
  fits <- if (inherits(x, "mi_pooled")) x$fits$analyses else list(x$fit)
  nevent <- if (x$family %in% c("cox", "finegray")) {
    mean(vapply(fits, function(f) as.numeric(f$nevent), numeric(1)))
  } else {
    NA_real_
  }
  dplyr::tibble(
    family = x$family, m = x$m, n = x$n %||% NA_real_, nevent = nevent,
    design = x$design, estimand = x$estimand, method = x$method %||% NA_character_,
    approach = x$approach, variance = x$variance
  )
}

#' @rdname miclin_tidiers
#' @export
glance.mi_single <- glance.mi_pooled

# Per-imputation balance tables (without the distance rows).
balance_tables <- function(x) {
  tabs <- if (!is.null(x$Imputation.Balance)) {
    lapply(x$Imputation.Balance, function(b) b$Balance)
  } else {
    list(x$Balance)
  }
  lapply(tabs, function(b) b[b$Type != "Distance", , drop = FALSE])
}

# Matrix (covariates x imputations) of one balance column; NA when absent.
balance_matrix <- function(tabs, col) {
  out <- vapply(tabs, function(b) {
    if (col %in% names(b)) as.numeric(b[[col]]) else rep(NA_real_, nrow(b))
  }, numeric(nrow(tabs[[1]])))
  matrix(out, nrow = nrow(tabs[[1]]), dimnames = list(rownames(tabs[[1]]), NULL))
}

balance_long <- function(x, abs = FALSE) {
  tabs <- balance_tables(x)
  vars <- rownames(tabs[[1]])
  one <- function(col, sample) {
    v <- balance_matrix(tabs, col)
    if (abs) v <- base::abs(v)
    na_stat <- function(f) apply(v, 1, function(r) if (all(is.na(r))) NA_real_ else f(r, na.rm = TRUE))
    data.frame(variable = vars, type = tabs[[1]]$Type, sample = sample,
               smd_mean = na_stat(mean), smd_median = na_stat(stats::median),
               smd_min = na_stat(min), smd_max = na_stat(max),
               stringsAsFactors = FALSE, row.names = NULL)
  }
  out <- rbind(one("Diff.Un", "Unadjusted"), one("Diff.Adj", "Adjusted"))
  mean_of <- function(col) {
    v <- balance_matrix(tabs, col)
    r <- rowMeans(v, na.rm = TRUE)
    r[is.nan(r)] <- NA_real_
    unname(r)
  }
  out$var_ratio <- c(mean_of("V.Ratio.Un"), mean_of("V.Ratio.Adj"))
  out$ks <- c(mean_of("KS.Un"), mean_of("KS.Adj"))
  out$sample <- factor(out$sample, levels = c("Unadjusted", "Adjusted"))
  out <- out[order(match(out$variable, vars), out$sample), ]
  rownames(out) <- NULL
  out
}

#' @rdname miclin_tidiers
#' @export
tidy.mi_balance <- function(x, ...) {
  dplyr::as_tibble(balance_long(x))
}

#' @rdname miclin_tidiers
#' @export
glance.mi_balance <- function(x, threshold = 0.1, ...) {
  tabs <- balance_tables(x)
  adj <- base::abs(balance_matrix(tabs, "Diff.Adj"))
  un <- base::abs(balance_matrix(tabs, "Diff.Un"))
  info <- attr(x, "mi_causal_info")
  worst <- apply(adj, 1, max, na.rm = TRUE)
  dplyr::tibble(
    m = length(tabs), type = info$type %||% NA_character_,
    estimand = info$estimand %||% NA_character_, n_covariates = nrow(adj),
    max_abs_smd_unadjusted = max(un, na.rm = TRUE),
    max_abs_smd_adjusted = max(adj, na.rm = TRUE),
    n_unbalanced = sum(worst >= threshold), threshold = threshold
  )
}

#' @rdname miclin_tidiers
#' @export
tidy.mi_curve <- function(x, times = NULL, ...) {
  if (is.null(times)) {
    cv <- x$curves
    cv$strata <- strata_label(cv$strata)
    return(dplyr::as_tibble(cv))
  }
  cv <- pool_curves(x$fits, times, x$type, x$cause, x$conf.level)
  if (any(attr(cv, "beyond"))) {
    cli::cli_warn(c(
      "Some {.arg times} are beyond the last follow-up of a group.",
      "i" = "Their estimates are {.code NA}: the curve is not estimable there."
    ))
  }
  attr(cv, "beyond") <- NULL
  cv$strata <- strata_label(cv$strata)
  rt <- risk_table(x, times)
  cv$n.risk <- rt$n.risk[match(paste(cv$strata, cv$time), paste(rt$strata, rt$time))]
  dplyr::as_tibble(cv)
}

#' @rdname miclin_tidiers
#' @export
glance.mi_curve <- function(x, ...) {
  dplyr::tibble(type = x$type, m = x$m, design = x$design,
                estimand = x$estimand, weighted = x$weighted,
                groups = length(unique(x$curves$strata)),
                conf.level = x$conf.level)
}
