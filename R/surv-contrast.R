#' Differences and ratios of survival or cumulative incidence at fixed times
#'
#' `mi_surv_contrast()` compares each group with the first at the given
#' times: the difference (or ratio) of Kaplan-Meier survival, or of
#' Aalen-Johansen cumulative incidence for `type = "cif"`. In each imputation
#' the contrast and its standard error come from the (weighted) curves, as
#' in [mi_km()] and [mi_cif()], treating the groups as independent; the
#' estimates are pooled over imputations with Rubin's rules (Barnard-Rubin
#' degrees of freedom), ratios on the log scale. Absolute contrasts at
#' clinically relevant times complement hazard ratios, especially when
#' hazards are not proportional.
#'
#' After matching or weighting the standard errors treat the weights as
#' fixed, as for [mi_km()].
#'
#' @inheritParams mi_rmst
#' @param formula `Surv(time, event) ~ group` for `type = "km"`, or
#'   `Surv(time, status) ~ group` with a factor status for `type = "cif"`.
#' @param times Times at which to compare the groups. They must not exceed
#'   the last follow-up of any group (in any imputation): beyond it the
#'   curves would be extrapolated, so `mi_surv_contrast()` stops with an
#'   error.
#' @param type `"km"` (survival) or `"cif"` (cumulative incidence of
#'   `cause`).
#' @param cause For `type = "cif"`: the event of interest.
#' @param measure `"difference"` or `"ratio"`.
#' @return An object of class `"mi_surv_contrast"`: a data frame with
#'   `time`, `term` (`"<group> vs <reference>"`), `estimate`, `std.error`
#'   (of the difference, or of the log ratio), `conf.low`, `conf.high` and
#'   `p.value`. `tidy()` returns it as a tibble.
#' @export
#' @examples
#' cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
#' mi_surv_contrast(cc, survival::Surv(time, event) ~ treated, times = c(1, 3, 5))
#' w <- mi_weight(cc, treated ~ age + sex + diabetes + stage)
#' mi_surv_contrast(w, survival::Surv(time, event) ~ treated, times = 3,
#'                  measure = "ratio")
mi_surv_contrast <- function(x, formula, times, type = c("km", "cif"), cause = NULL,
                             measure = c("difference", "ratio"), weights = NULL,
                             conf.level = 0.95) {
  if (is_causal(x)) check_binary_design(x, "mi_surv_contrast")
  type <- rlang::arg_match(type)
  measure <- rlang::arg_match(measure)
  if (missing(times) || !is.numeric(times) || length(times) == 0L ||
      anyNA(times) || any(times < 0)) {
    cli::cli_abort("{.arg times} must be non-negative numbers.")
  }
  cv <- curve_fit(x, formula, type = type, weights = weights, cause = cause,
                  conf.level = conf.level)
  check_within_followup(cv$fits, times)
  per <- lapply(cv$fits, curve_at, times = times, type = type, cause = cause)
  groups <- unique(per[[1]]$strata)
  if (length(groups) < 2L) {
    cli::cli_abort("{.arg formula} must have a grouping variable with at least 2 groups.")
  }
  get <- function(p, g, t, col) p[[col]][p$strata == g & p$time == t][1]
  rows <- list()
  for (t in sort(unique(times))) {
    for (g in groups[-1]) {
      prob <- function(p, grp) {
        s <- get(p, grp, t, "s")
        if (type == "km") s else 1 - s
      }
      p1 <- vapply(per, prob, numeric(1), grp = g)
      p0 <- vapply(per, prob, numeric(1), grp = groups[1])
      se1 <- vapply(per, get, numeric(1), g = g, t = t, col = "se")
      se0 <- vapply(per, get, numeric(1), g = groups[1], t = t, col = "se")
      n <- mean(vapply(per, get, numeric(1), g = g, t = t, col = "n") +
                  vapply(per, get, numeric(1), g = groups[1], t = t, col = "n"))
      term <- paste(strata_label(g), "vs", strata_label(groups[1]))
      if (measure == "difference") {
        r <- pool_rmst(p1 - p0, se1^2 + se0^2, conf.level, term, p = TRUE, n = n)
      } else {
        if (any(p1 <= 0 | p0 <= 0)) {
          cli::cli_abort("A ratio needs probabilities above 0 at time {t}; use {.code measure = \"difference\"}.")
        }
        r <- pool_rmst(log(p1 / p0), se1^2 / p1^2 + se0^2 / p0^2, conf.level, term,
                       p = TRUE, n = n)
        r$estimate <- exp(r$estimate)
        r$conf.low <- exp(r$conf.low)
        r$conf.high <- exp(r$conf.high)
      }
      rows[[length(rows) + 1L]] <- cbind(time = t, r)
    }
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  # probability of the event in the reference group, averaged over
  # imputations (for E-values of differences)
  ref_risk <- vapply(sort(unique(times)), function(t) {
    s0 <- vapply(per, get, numeric(1), g = groups[1], t = t, col = "s")
    mean(1 - s0)
  }, numeric(1))
  structure(out, class = c("mi_surv_contrast", "data.frame"), type = type,
            ref_risk = data.frame(time = sort(unique(times)), risk = ref_risk),
            cause = cause, measure = measure, m = cv$m, design = cv$design,
            estimand = cv$estimand, conf.level = conf.level)
}

#' @export
print.mi_surv_contrast <- function(x, ...) {
  if (is.null(attr(x, "type"))) return(NextMethod())
  what <- if (attr(x, "type") == "km") "survival" else
    paste0("cumulative incidence of ", attr(x, "cause"))
  head <- if (attr(x, "measure") == "difference") "Difference" else "Ratio"
  cli::cli_h1("{head} in {what}")
  cli::cli_bullets(c(
    "*" = if (attr(x, "m") > 1L) "{attr(x, 'm')} imputations pooled by Rubin's rules." else
      "One dataset (no pooling).",
    "*" = "Each group is compared with the first.",
    "i" = if (attr(x, "design") %in% c("matching", "weighting"))
      trimws(fixed_weights_note(attr(x, "design"), model = FALSE))
  ))
  show <- tidy.mi_surv_contrast(x)
  show[] <- lapply(show, function(v) if (is.numeric(v)) signif(v, 3) else v)
  cli::cli_text("")
  print(as.data.frame(show), row.names = FALSE)
  invisible(x)
}

#' @rdname mi_surv_contrast
#' @param ... Not used.
#' @export
tidy.mi_surv_contrast <- function(x, ...) {
  out <- as.data.frame(unclass(x))
  for (a in c("type", "cause", "measure", "m", "design", "estimand", "conf.level")) {
    attr(out, a) <- NULL
  }
  dplyr::as_tibble(out)
}
