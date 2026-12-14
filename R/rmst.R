#' Restricted mean survival time
#'
#' `mi_rmst()` estimates the restricted mean survival time (RMST) up to
#' `tau` in each group, the area under the (weighted) Kaplan-Meier curve
#' from 0 to `tau`, and the difference between each group and the first.
#' The RMST does not need proportional hazards and is a useful summary when
#' survival curves cross.
#'
#' In each imputation the RMST and its standard error come from
#' [survival::survfit()] (`rmean = tau`), after matching or weighting when
#' `x` comes from [mi_match()] or [mi_weight()]. Estimates are pooled over
#' imputations with Rubin's rules. The difference between groups has
#' standard error \eqn{\sqrt{se_1^2 + se_2^2}}, which treats the groups as
#' independent.
#'
#' Variance: for weighted curves `survfit()` uses a robust (infinitesimal
#' jackknife) variance that treats the weights as fixed; it ignores the
#' estimation of the propensity score and, after matching, the pairing of
#' the matched sets. The standard errors and intervals are therefore
#' approximate; a bootstrap of the whole analysis is the exact alternative.
#'
#' @param x A data frame, `mids`, or a result of [mi_match()] or
#'   [mi_weight()].
#' @param formula `Surv(time, event) ~ group` (or `~ 1`).
#' @param tau Restriction time. It must not exceed the largest follow-up
#'   time of any group in any imputation: beyond that the Kaplan-Meier curve
#'   is undefined and the RMST would be extrapolated, so `mi_rmst()` stops
#'   with an error. If `NULL` (the default), `tau` is set to that limit and
#'   a message says which value was used.
#' @param weights For a data frame or `mids`: optional name of a weight
#'   column.
#' @param conf.level Confidence level.
#' @return An object of class `"mi_rmst"`: a data frame with one row per
#'   group (`term` = `"RMST <group>"`) and per difference (`"<group> vs
#'   <reference>"`), and columns `estimate`, `std.error`, `conf.low`,
#'   `conf.high` and `p.value` (for differences). `tidy()` returns it.
#' @export
#' @examples
#' cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
#' mi_rmst(cc, survival::Surv(time, event) ~ treated, tau = 5)
#' w <- mi_weight(cc, treated ~ age + sex + diabetes + stage)
#' mi_rmst(w, survival::Surv(time, event) ~ treated, tau = 5)
mi_rmst <- function(x, formula, tau = NULL, weights = NULL, conf.level = 0.95) {
  if (is_causal(x)) check_binary_design(x, "mi_rmst")
  if (!is.null(tau) &&
      (!is.numeric(tau) || length(tau) != 1L || is.na(tau) || tau <= 0)) {
    cli::cli_abort("{.arg tau} must be a single positive time.")
  }
  cv <- curve_fit(x, formula, type = "km", weights = weights, cause = NULL,
                  conf.level = conf.level)
  last <- min(vapply(cv$fits, arm_max_time, numeric(1)))
  if (is.null(tau)) {
    tau <- last
    cli::cli_inform(c("i" = "Using {.code tau = {signif(tau, 4)}}, the shortest \\
                       follow-up among the groups (smallest over imputations)."))
  } else if (tau > last) {
    cli::cli_abort(c(
      "{.arg tau} = {tau} is beyond the follow-up of at least one group.",
      "x" = "The shortest per-group follow-up is {signif(last, 4)}; the curves \\
             would be extrapolated past it.",
      "i" = "Choose {.arg tau} <= {signif(last, 4)}, or leave it out to use that value."
    ))
  }
  per <- lapply(cv$fits, function(f) {
    tab <- summary(f, rmean = tau)$table
    if (is.null(dim(tab))) tab <- matrix(tab, nrow = 1L, dimnames = list("Overall", names(tab)))
    list(est = tab[, "rmean"], se = tab[, "se(rmean)"], groups = rownames(tab),
         n = tab[, "n.max"])
  })
  groups <- strata_label(per[[1]]$groups)
  est <- matrix(vapply(per, function(p) unname(p$est), numeric(length(groups))),
                nrow = length(groups))
  se <- matrix(vapply(per, function(p) unname(p$se), numeric(length(groups))),
               nrow = length(groups))
  n <- matrix(vapply(per, function(p) unname(p$n), numeric(length(groups))),
              nrow = length(groups))
  n <- rowMeans(n)
  rows <- lapply(seq_along(groups), function(g) {
    pool_rmst(est[g, ], se[g, ]^2, conf.level, paste("RMST", groups[g]), p = FALSE,
              n = n[g])
  })
  if (length(groups) > 1L) {
    rows <- c(rows, lapply(seq_along(groups)[-1], function(g) {
      pool_rmst(est[g, ] - est[1, ], se[g, ]^2 + se[1, ]^2, conf.level,
                paste(groups[g], "vs", groups[1]), p = TRUE, n = n[g] + n[1])
    }))
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  structure(out, class = c("mi_rmst", "data.frame"), tau = tau, m = cv$m,
            design = cv$design, estimand = cv$estimand, conf.level = conf.level)
}

# Largest follow-up time in each stratum of a survfit; returns the smallest.
arm_max_time <- function(f) {
  if (is.null(f$strata)) return(max(f$time))
  arm <- rep(seq_along(f$strata), f$strata)
  min(vapply(split(f$time, arm), max, numeric(1)))
}

# Rubin's rules for one RMST or difference; n (patients in the groups) is
# the complete-data sample size for the Barnard-Rubin degrees of freedom.
pool_rmst <- function(q, u, conf.level, term, p, n = Inf) {
  m <- length(q)
  if (m == 1L) {
    qbar <- q
    se <- sqrt(u)
    crit <- stats::qnorm(1 - (1 - conf.level) / 2)
    df <- Inf
  } else {
    pl <- mice::pool.scalar(q, u, n = n, k = 1)
    qbar <- pl$qbar
    se <- sqrt(pl$t)
    df <- pl$df
    crit <- stats::qt(1 - (1 - conf.level) / 2, df)
  }
  data.frame(term = term, estimate = qbar, std.error = se,
             conf.low = qbar - crit * se, conf.high = qbar + crit * se,
             p.value = if (p) 2 * stats::pt(-abs(qbar / se), df) else NA_real_,
             stringsAsFactors = FALSE)
}

#' @export
print.mi_rmst <- function(x, ...) {
  cli::cli_h1("Restricted mean survival time up to {attr(x, 'tau')}")
  design <- switch(attr(x, "design"),
                   matching = paste0("matching (", attr(x, "estimand"), ")"),
                   weighting = paste0("weighting (", attr(x, "estimand"), ")"),
                   weights = "user-supplied weights", "no matching or weighting")
  cli::cli_bullets(c(
    "*" = if (attr(x, "m") > 1L) "{attr(x, 'm')} imputations pooled by Rubin's rules \\
          (Barnard-Rubin degrees of freedom); {design}." else
      "Complete data; {design}.",
    "*" = "Differences are against the first group.",
    "i" = if (attr(x, "design") %in% c("matching", "weighting")) trimws(fixed_weights_note(attr(x, "design"), 2L))
  ))
  show <- tidy.mi_rmst(x)
  show[] <- lapply(show, function(v) if (is.numeric(v)) signif(v, 3) else v)
  cli::cli_text("")
  print(as.data.frame(show), row.names = FALSE)
  invisible(x)
}

#' @rdname mi_rmst
#' @param ... Not used.
#' @export
tidy.mi_rmst <- function(x, ...) {
  out <- as.data.frame(unclass(x))
  for (a in c("tau", "m", "design", "estimand", "conf.level")) attr(out, a) <- NULL
  dplyr::as_tibble(out)
}
