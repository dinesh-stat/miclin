#' Test proportional hazards across imputations
#'
#' `mi_ph_test()` checks the proportional hazards assumption of a Cox (or
#' Fine-Gray) model from [mi_cox()], [mi_finegray()] or [mi_model()]. In
#' each imputation it runs [survival::cox.zph()] (scaled Schoenfeld
#' residuals against a transform of time) and pools the per-term and global
#' chi-square statistics over the imputations with the D2 rule of Li, Meng,
#' Raghunathan and Rubin (1991). It also reports the share of imputations in
#' which each test had p < 0.05. For complete data it is the `cox.zph()`
#' test itself.
#'
#' The D2 statistic, for \eqn{m} chi-square statistics \eqn{d_l} on \eqn{k}
#' degrees of freedom, is
#' \deqn{D_2 = \frac{\bar d / k - \frac{m + 1}{m - 1} r}{1 + r}, \qquad
#'   r = \left(1 + \frac{1}{m}\right) \mathrm{var}(\sqrt{d_l}),}
#' referred to an F distribution with \eqn{k} and
#' \eqn{k^{-3/m} (m - 1) (1 + 1/r)^2} degrees of freedom (a chi-square on
#' \eqn{k} degrees of freedom divided by \eqn{k} when \eqn{r = 0}). D2 is
#' known to be somewhat conservative or anti-conservative depending on the
#' fraction of missing information; read it together with the per-imputation
#' share.
#'
#' @param fit An `mi_pooled` or `mi_single` object with family `"cox"` or
#'   `"finegray"`.
#' @param transform Time transform for [survival::cox.zph()]: `"km"`,
#'   `"rank"`, `"identity"` or `"log"`.
#' @param terms Test each model term (`TRUE`) or each coefficient (`FALSE`)?
#'   Passed to [survival::cox.zph()].
#' @param x An `mi_ph_test` object.
#' @param ... Not used.
#' @return An object of class `"mi_ph_test"`: a data frame with one row per
#'   term and a final `"GLOBAL"` row, with columns `term`, `statistic` (the
#'   pooled D2 statistic, or the chi-square for complete data), `df1`, `df2`,
#'   `p.value` and `share_p_below_05`. The per-imputation results are in the
#'   attribute `"per_imputation"`. `tidy()` returns the table.
#' @references Li KH, Meng XL, Raghunathan TE, Rubin DB (1991). Significance
#'   levels from repeated p-values with multiply-imputed data. *Statistica
#'   Sinica* 1, 65-92.
#' @export
#' @examples
#' cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
#' mi_ph_test(mi_cox(cc, survival::Surv(time, event) ~ treated + age))
#' \donttest{
#' imp <- mi_impute(miclin_cohort, treatment = "treated", time = "time",
#'                  event = "event", id = "id", m_rule = "fixed", m = 3,
#'                  seed = 1, check = FALSE)
#' fit <- mi_cox(imp, survival::Surv(time, event) ~ treated + age + bmi)
#' mi_ph_test(fit)
#' }
mi_ph_test <- function(fit, transform = "km", terms = TRUE) {
  if (!inherits(fit, c("mi_pooled", "mi_single")) ||
      !fit$family %in% c("cox", "finegray")) {
    cli::cli_abort("{.arg fit} must be a Cox or Fine-Gray model from {.fn mi_cox}, {.fn mi_finegray} or {.fn mi_model}.")
  }
  fits <- if (inherits(fit, "mi_pooled")) fit$fits$analyses else list(fit$fit)
  per <- lapply(seq_along(fits), function(i) {
    tab <- survival::cox.zph(fits[[i]], transform = transform, terms = terms)$table
    data.frame(imputation = i, term = rownames(tab), chisq = tab[, "chisq"],
               df = tab[, "df"], p = tab[, "p"], stringsAsFactors = FALSE,
               row.names = NULL)
  })
  per <- do.call(rbind, per)
  m <- length(fits)
  term_names <- unique(per$term)
  rows <- lapply(term_names, function(tm) {
    r <- per[per$term == tm, , drop = FALSE]
    k <- r$df[1]
    pooled <- if (m == 1L) {
      list(statistic = r$chisq, df1 = k, df2 = Inf, p.value = r$p)
    } else {
      pool_d2(r$chisq, k)
    }
    data.frame(term = tm, statistic = pooled$statistic, df1 = pooled$df1,
               df2 = pooled$df2, p.value = pooled$p.value,
               share_p_below_05 = mean(r$p < 0.05), stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  structure(out, class = c("mi_ph_test", "data.frame"), per_imputation = per,
            m = m, transform = transform)
}

# Pool chi-square statistics on k degrees of freedom (D2; Li, Meng,
# Raghunathan and Rubin 1991). Returns the F statistic and its p-value.
pool_d2 <- function(d, k) {
  m <- length(d)
  d <- pmax(d, 0)
  r <- (1 + 1 / m) * stats::var(sqrt(d))
  stat <- (mean(d) / k - (m + 1) / (m - 1) * r) / (1 + r)
  stat <- max(stat, 0)
  if (r <= 0) {
    return(list(statistic = stat, df1 = k, df2 = Inf,
                p.value = stats::pchisq(stat * k, k, lower.tail = FALSE)))
  }
  df2 <- k^(-3 / m) * (m - 1) * (1 + 1 / r)^2
  list(statistic = stat, df1 = k, df2 = df2,
       p.value = stats::pf(stat, k, df2, lower.tail = FALSE))
}

#' @rdname mi_ph_test
#' @export
print.mi_ph_test <- function(x, ...) {
  m <- attr(x, "m")
  cli::cli_h1("Proportional hazards test (scaled Schoenfeld residuals)")
  cli::cli_bullets(c(
    "*" = if (m > 1L) "Pooled over {m} imputations with the D2 rule; statistic is F on (df1, df2)." else
      "Complete data; statistic is chi-square on df1.",
    "*" = "Time transform: {attr(x, 'transform')}."
  ))
  show <- as.data.frame(unclass(x))
  attr(show, "per_imputation") <- NULL
  attr(show, "m") <- NULL
  attr(show, "transform") <- NULL
  show[] <- lapply(show, function(v) if (is.numeric(v)) signif(v, 3) else v)
  if (m == 1L) show$df2 <- show$share_p_below_05 <- NULL
  cli::cli_text("")
  print(show, row.names = FALSE)
  invisible(x)
}

#' @rdname mi_ph_test
#' @export
tidy.mi_ph_test <- function(x, ...) {
  out <- as.data.frame(unclass(x))
  attr(out, "per_imputation") <- NULL
  attr(out, "m") <- NULL
  attr(out, "transform") <- NULL
  dplyr::as_tibble(out)
}
