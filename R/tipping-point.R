#' Tipping-point analysis for data missing not at random
#'
#' `mi_tipping_point()` runs a delta-adjustment sensitivity analysis with
#' [mi_sensitivity()] over a grid of shifts and finds the **tipping
#' points**: the smallest shifts, below and above 0, at which the
#' conclusion of the analysis changes. The conclusion is whether the
#' confidence interval of the effect excludes the null value (1 for ratios,
#' 0 for differences); a second tipping point is where the estimate itself
#' crosses the null. Between grid values the confidence limit (or
#' estimate) is interpolated linearly, on the log scale for ratios, so a
#' finer grid gives a more precise tipping point.
#'
#' A common design shifts the imputed values in one arm only, asking how
#' much worse (or better) the patients with missing data in that arm would
#' have to be for the conclusion to change; set `arm` for this. A tipping
#' point far outside the range of plausible departures from missing at
#' random supports the robustness of the primary result.
#'
#' @inheritParams mi_sensitivity
#' @param delta Grid of shifts, in the units of `variable` (log-odds for a
#'   binary variable). 0 is added if missing.
#' @param treatment,arm Shift only the imputed values of patients with
#'   `treatment == arm`. `treatment` defaults to the treatment of the
#'   imputation plan.
#' @param ... Passed to [mi_sensitivity()]: `formula`, `family`, `term`,
#'   `cause`, `analysis`, `seed` and arguments of [mi_model()].
#' @return An object of class `"mi_tipping_point"`: a list with `results`
#'   (the [mi_sensitivity()] result, with a column `significant`),
#'   `tipping` (a data frame with columns `direction` (`"below"`,
#'   `"above"`), `criterion` (`"significance"`, `"estimate"`) and `delta`,
#'   `NA` when the conclusion does not change within the grid), `null`, the
#'   reference conclusion and the settings. It has `print()`, `tidy()`,
#'   `plot()` and `autoplot()` methods; the plot marks the tipping points.
#' @references Ratitch B, O'Kelly M, Tosiello R (2013). Missing data in
#'   clinical trials: from clinical assumptions to statistical analysis
#'   using pattern mixture models. *Pharmaceutical Statistics* 12, 337-347.
#' @export
#' @examples
#' \donttest{
#' imp <- mi_impute(miclin_cohort, treatment = "treated", time = "time",
#'                  event = "event", id = "id", m_rule = "fixed", m = 3,
#'                  seed = 1, check = FALSE)
#' tp <- mi_tipping_point(imp, "egfr", delta = seq(-40, 40, by = 20),
#'                        formula = survival::Surv(time, event) ~ treated + egfr,
#'                        arm = 1)
#' tp
#' if (requireNamespace("ggplot2", quietly = TRUE)) plot(tp)
#' }
mi_tipping_point <- function(x, variable, delta, ..., treatment = NULL,
                             arm = NULL) {
  if (!mice::is.mids(x)) {
    cli::cli_abort("{.arg x} must be imputed data ({.cls mids}).")
  }
  if (!is.numeric(delta) || length(delta) < 2L || anyNA(delta) || any(!is.finite(delta))) {
    cli::cli_abort("{.arg delta} must be a grid of at least two finite shifts.")
  }
  delta <- sort(unique(c(0, delta)))
  shift_where <- NULL
  if (!is.null(arm)) {
    treatment <- treatment %||% attr(x, "mi_plan")$roles$treatment
    if (is.null(treatment) || !treatment %in% names(x$data)) {
      cli::cli_abort("Give {.arg treatment}, the column that {.arg arm} refers to.")
    }
    tr <- x$data[[treatment]]
    if (length(arm) != 1L || !as.character(arm) %in% as.character(unique(tr))) {
      cli::cli_abort("{.arg arm} must be one value of {.field {treatment}}.")
    }
    shift_where <- !is.na(tr) & as.character(tr) == as.character(arm)
  }
  res <- mi_sensitivity(x, variable, delta, shift_where = shift_where, ...)
  ratio <- attr(res, "family") != "linear"
  tp <- find_tipping(res, ratio)
  res$significant <- tp$significant
  ref <- which(res$delta == 0)
  null <- tp$null
  tipping <- tp$tipping
  sig <- tp$significant
  structure(
    list(results = res, tipping = tipping, null = null, ratio = ratio,
         reference_significant = sig[ref], variable = variable,
         kind = attr(res, "kind"), family = attr(res, "family"),
         treatment = if (!is.null(arm)) treatment, arm = arm, m = x$m,
         term = res$term[ref]),
    class = "mi_tipping_point"
  )
}

# Tipping points of a sensitivity analysis: the shifts, below and above 0,
# where the 95% CI starts or stops excluding the null, and where the
# estimate crosses it, by linear interpolation (log scale for ratios).
find_tipping <- function(res, ratio) {
  null <- if (ratio) 1 else 0
  tr_scale <- if (ratio) log else identity
  lo <- tr_scale(res$conf.low) - tr_scale(null)
  hi <- tr_scale(res$conf.high) - tr_scale(null)
  est <- tr_scale(res$estimate) - tr_scale(null)
  sig <- lo > 0 | hi < 0
  ref <- which(res$delta == 0)
  find <- function(direction) {
    idx <- if (direction == "above") seq(ref, nrow(res)) else rev(seq_len(ref))
    sig_delta <- NA_real_
    est_delta <- NA_real_
    for (k in seq_along(idx)[-1]) {
      a <- idx[k - 1]
      b <- idx[k]
      if (is.na(sig_delta) && !is.na(sig[b]) && sig[b] != sig[ref]) {
        f <- if (sig[ref]) {
          if (hi[ref] < 0) hi else lo
        } else if (hi[b] < 0) hi else lo
        sig_delta <- root_between(res$delta[a], res$delta[b], f[a], f[b])
      }
      if (is.na(est_delta) && !is.na(est[b]) && est[ref] != 0 &&
          sign(est[b]) != sign(est[ref])) {
        est_delta <- root_between(res$delta[a], res$delta[b], est[a], est[b])
      }
    }
    data.frame(direction = direction, criterion = c("significance", "estimate"),
               delta = c(sig_delta, est_delta), stringsAsFactors = FALSE)
  }
  list(tipping = rbind(find("below"), find("above")), significant = sig, null = null)
}

# Where the line through (d1, f1) and (d2, f2) crosses zero.
root_between <- function(d1, d2, f1, f2) {
  if (!is.finite(f1) || !is.finite(f2) || f1 == f2) return(d2)
  d1 - f1 * (d2 - d1) / (f2 - f1)
}

#' @export
print.mi_tipping_point <- function(x, ...) {
  cli::cli_h1("Tipping-point analysis")
  who <- if (is.null(x$arm)) "all patients" else
    paste0("patients with ", x$treatment, " = ", x$arm)
  unit <- if (x$kind == "binary") " (log-odds)" else ""
  ref <- if (x$reference_significant) "excludes" else "includes"
  cli::cli_bullets(c(
    "*" = "Shifting the imputed values of {.field {x$variable}}{unit} for {who}; {x$m} imputations.",
    "*" = "Under MAR (delta = 0) the 95% CI for {.field {x$term}} {ref} the null value {x$null}."
  ))
  tp <- x$tipping
  for (dirn in c("below", "above")) {
    s <- tp$delta[tp$direction == dirn & tp$criterion == "significance"]
    e <- tp$delta[tp$direction == dirn & tp$criterion == "estimate"]
    side <- if (dirn == "below") "negative" else "positive"
    txt <- if (is.na(s)) paste0("the conclusion does not change over the ", side, " shifts of the grid") else
      paste0("the conclusion changes at delta = ", signif(s, 3))
    if (!is.na(e)) txt <- paste0(txt, "; the estimate crosses the null at delta = ", signif(e, 3))
    cli::cli_bullets(c("*" = paste0(tools_capitalize(side), " shifts: ", txt, ".")))
  }
  show <- x$results
  attributes(show) <- attributes(show)[c("names", "row.names", "class")]
  class(show) <- "data.frame"
  show[] <- lapply(show, function(v) if (is.numeric(v)) signif(v, 3) else v)
  cli::cli_text("")
  print(show, row.names = FALSE)
  invisible(x)
}

tools_capitalize <- function(s) paste0(toupper(substr(s, 1, 1)), substr(s, 2, nchar(s)))

#' @rdname mi_tipping_point
#' @export
tidy.mi_tipping_point <- function(x, ...) {
  out <- x$results
  attributes(out) <- attributes(out)[c("names", "row.names", "class")]
  class(out) <- "data.frame"
  dplyr::as_tibble(out)
}

#' @rdname mi_tipping_point
#' @export
plot.mi_tipping_point <- function(x, ...) {
  rlang::check_installed("ggplot2", reason = "to plot the tipping-point analysis.")
  p <- plot.mi_sensitivity(x$results)
  tp <- x$tipping[x$tipping$criterion == "significance" & !is.na(x$tipping$delta), ]
  if (nrow(tp)) {
    p <- p + ggplot2::geom_vline(xintercept = tp$delta, linetype = "dotted",
                                 colour = "firebrick")
  }
  p + ggplot2::labs(caption = "Dotted lines: tipping points (95% CI reaches the null).")
}

#' @rdname mi_tipping_point
#' @param object An `mi_tipping_point` object.
#' @exportS3Method ggplot2::autoplot
autoplot.mi_tipping_point <- function(object, ...) {
  plot.mi_tipping_point(object, ...)
}
