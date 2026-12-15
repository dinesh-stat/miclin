#' Gray's test for cumulative incidence, pooled over imputations
#'
#' `mi_gray_test()` compares the cumulative incidence of a cause of
#' interest between groups in the presence of competing risks, with the
#' k-sample test of Gray (1988) from [cmprsk::cuminc()]. On complete data
#' it is that test. On imputed data the test is run in each imputation and
#' the chi-square statistics are combined with the \eqn{D_2} rule of Li,
#' Meng, Raghunathan and Rubin (1991), which needs only the statistics and
#' their degrees of freedom.
#'
#' Gray's test has no weighted version, so it is refused after matching or
#' weighting and with weights; compare the groups there with a weighted
#' Fine-Gray model ([mi_finegray()]), whose robust test accounts for the
#' weights.
#'
#' @param x A data frame, a `mids` or `mi_mids`, or an unweighted `mi_curve`
#'   from [mi_cif()] (whose data, formula and cause are then used).
#' @param formula `Surv(time, status) ~ group`, with `status` a factor whose
#'   first level is censoring, as in [mi_cif()]. Several variables on the
#'   right are combined into one grouping.
#' @param cause The event of interest, a level of `status`. Defaults to the
#'   first level after censoring.
#' @return An object of class `"mi_gray_test"`: a data frame with one row
#'   per cause and columns `cause`, `statistic` (the chi-square statistic,
#'   or for imputed data the \eqn{D_2} F statistic), `df`, `df2` (denominator
#'   degrees of freedom of \eqn{D_2}; `Inf` for one data set) and `p.value`,
#'   with the row for `cause` first. The per-imputation chi-square
#'   statistics are in the attribute `"statistics"`.
#' @references Gray RJ (1988). A class of K-sample tests for comparing the
#'   cumulative incidence of a competing risk. *Annals of Statistics* 16,
#'   1141-1154.
#'
#'   Li KH, Meng XL, Raghunathan TE, Rubin DB (1991). Significance levels
#'   from repeated p-values with multiply-imputed data. *Statistica Sinica*
#'   1, 65-92.
#' @export
#' @examples
#' cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
#' set.seed(1)
#' cc$status <- factor(ifelse(cc$event == 1,
#'                            ifelse(runif(nrow(cc)) < 0.3, "death", "relapse"),
#'                            "censor"),
#'                     levels = c("censor", "relapse", "death"))
#' if (requireNamespace("cmprsk", quietly = TRUE)) {
#'   mi_gray_test(cc, survival::Surv(time, status) ~ treated, cause = "relapse")
#' }
mi_gray_test <- function(x, formula = NULL, cause = NULL) {
  rlang::check_installed("cmprsk", reason = "for Gray's test.")
  if (inherits(x, "mi_curve")) {
    if (x$type != "cif") cli::cli_abort("{.arg x} must be a cumulative incidence curve from {.fn mi_cif}.")
    if (x$weighted) gray_weighted_abort()
    formula <- formula %||% x$formula
    cause <- cause %||% x$cause
    x <- x$x
  }
  if (is_causal(x)) gray_weighted_abort()
  if (!is.data.frame(x) && !mice::is.mids(x)) {
    cli::cli_abort("{.arg x} must be a data frame, a {.cls mids} object or an {.cls mi_curve}.")
  }
  if (!inherits(formula, "formula") || length(formula) != 3L) {
    cli::cli_abort("{.arg formula} must be a formula such as {.code Surv(time, status) ~ group}.")
  }
  lhs <- all.vars(formula[[2]])
  groups <- all.vars(formula[[3]])
  if (length(lhs) != 2L) {
    cli::cli_abort("The left side of {.arg formula} must be {.code Surv(time, status)}.")
  }
  if (length(groups) == 0L) {
    cli::cli_abort("Give a grouping variable on the right of {.arg formula}.")
  }
  m <- n_imputations(x)
  first <- causal_data(x, 1L)
  check_columns(c(lhs, groups), first, "formula")
  status <- first[[lhs[2]]]
  if (!is.factor(status)) {
    cli::cli_abort("The status {.val {lhs[2]}} must be a factor whose first level is censoring.")
  }
  check_censor_first(status, lhs[2])
  causes <- levels(status)[-1]
  cause <- cause %||% causes[1]
  if (length(cause) != 1L || !cause %in% causes) {
    cli::cli_abort("{.arg cause} must be one of {.val {causes}}.")
  }

  stats <- lapply(seq_len(m), function(i) {
    d <- causal_data(x, i)
    g <- interaction(d[groups], drop = TRUE, sep = ", ")
    st <- d[[lhs[2]]]
    keep <- !is.na(g) & !is.na(st) & !is.na(d[[lhs[1]]])
    if (nlevels(droplevels(g[keep])) < 2L) {
      cli::cli_abort("Gray's test needs at least two groups.", call = rlang::caller_env(4))
    }
    tests <- cmprsk::cuminc(d[[lhs[1]]][keep], as.character(st[keep]), group = g[keep],
                            cencode = levels(st)[1])$Tests
    tests[match(causes, rownames(tests)), , drop = FALSE]
  })
  chisq <- vapply(stats, function(t) t[, "stat"], numeric(length(causes)))
  chisq <- matrix(chisq, nrow = length(causes), dimnames = list(causes, NULL))
  df <- stats[[1]][, "df"]

  rows <- lapply(seq_along(causes), function(k) {
    res <- if (m == 1L) {
      list(statistic = chisq[k, 1], df2 = Inf,
           p.value = stats::pchisq(chisq[k, 1], df[k], lower.tail = FALSE))
    } else {
      pool_d2(unname(chisq[k, ]), unname(df[k]))
    }
    data.frame(cause = causes[k], statistic = unname(res$statistic), df = unname(df[k]),
               df2 = unname(res$df2), p.value = unname(res$p.value),
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  out <- out[order(out$cause != cause), , drop = FALSE]
  rownames(out) <- NULL
  structure(out, class = c("mi_gray_test", "data.frame"), cause = cause, m = m,
            groups = groups, statistics = chisq)
}

gray_weighted_abort <- function(call = rlang::caller_env()) {
  cli::cli_abort(c(
    "Gray's test has no weighted version, so it cannot be used after matching or weighting.",
    "i" = "Compare the groups with a weighted Fine-Gray model, {.fn mi_finegray}."
  ), call = call)
}

#' @export
print.mi_gray_test <- function(x, ...) {
  cli::cli_h1("Gray's test for cumulative incidence")
  m <- attr(x, "m")
  cli::cli_bullets(c(
    "*" = "Groups: {.field {attr(x, 'groups')}}; cause of interest {.val {attr(x, 'cause')}}.",
    "*" = if (m > 1L) "{m} imputations; chi-square statistics combined with the D2 rule (F statistic)." else
      "Complete data; chi-square statistic."
  ))
  show <- as.data.frame(unclass(x))
  attr(show, "cause") <- attr(show, "m") <- attr(show, "groups") <- attr(show, "statistics") <- NULL
  show[] <- lapply(show, function(v) if (is.numeric(v)) signif(v, 3) else v)
  cli::cli_text("")
  print(show, row.names = FALSE)
  invisible(x)
}

#' @export
tidy.mi_gray_test <- function(x, ...) {
  out <- as.data.frame(unclass(x))
  attr(out, "cause") <- attr(out, "m") <- attr(out, "groups") <- attr(out, "statistics") <- NULL
  dplyr::as_tibble(out)
}
