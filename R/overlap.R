#' Overlap and weight diagnostics
#'
#' `mi_overlap()` summarises how well the propensity score separates the
#' treatment arms and how extreme the weights are, in each imputation and
#' pooled over imputations:
#'
#' * the c-statistic (area under the ROC curve) of the propensity score,
#'   with its DeLong standard error, pooled with Rubin's rules on the logit
#'   scale. Values near 0.5 mean the arms look alike; values near 1 mean
#'   little overlap and extreme weights.
#' * the weighted c-statistic: the same area under the ROC curve with each
#'   patient weighted by the matching or weighting weight. After good
#'   adjustment the propensity score no longer separates the weighted arms,
#'   so it is near 0.5 (Austin and Stuart 2015); averaged over imputations.
#'   [mi_roc_plot()] draws both curves.
#' * the share of patients outside the region of common support, the range
#'   of propensity scores shared by both arms (from the larger of the two
#'   arm minima to the smaller of the two arm maxima).
#' * the largest weight and the 50th, 90th and 99th percentiles of the
#'   non-zero weights in each arm, and the effective sample size (Kish) of
#'   each arm.
#'
#' The propensity scores are those of the matching or weighting model, or a
#' logistic model of `formula` when the method has none (for example
#' entropy balancing).
#'
#' @param x A result of [mi_match()] or [mi_weight()].
#' @param conf.level Confidence level for the pooled c-statistic.
#' @return An object of class `"mi_overlap"`: a list with `cstat` (pooled
#'   estimate, `conf.low`, `conf.high`, `m`), `cstat_weighted` (mean over
#'   imputations), `per_imputation` (one row per imputation: `cstat`, `se`,
#'   `cstat_weighted`, `support_lo`, `support_hi`, `pct_outside`), `weights` (one row per imputation and arm: `n`,
#'   `n_kept`, `ess`, `max`, `p50`, `p90`, `p99`) and `weights_mean` (the
#'   same averaged over imputations). It has `print()` and `tidy()` methods.
#' @references DeLong ER, DeLong DM, Clarke-Pearson DL (1988). Comparing the
#'   areas under two or more correlated receiver operating characteristic
#'   curves: a nonparametric approach. *Biometrics* 44, 837-845.
#'
#'   Austin PC, Stuart EA (2015). Moving towards best practice when using
#'   inverse probability of treatment weighting (IPTW) using the propensity
#'   score to estimate causal treatment effects in observational studies.
#'   *Statistics in Medicine* 34, 3661-3679.
#' @export
#' @examples
#' cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
#' w <- mi_weight(cc, treated ~ age + sex + diabetes + stage)
#' mi_overlap(w)
mi_overlap <- function(x, conf.level = 0.95) {
  check_causal(x)
  check_binary_design(x, "mi_overlap")
  info <- causal_info(x)
  m <- n_imputations(x)
  per <- lapply(seq_len(m), function(i) {
    d <- ps_plot_data(x, i, info, causal = FALSE)
    treated <- as.integer(as.character(d$group) == max(as.character(d$group)))
    tw <- treat_weights(x, i)
    list(ps = d$ps, treated = treated, weights = tw$weights, treat = tw$treat)
  })
  rows <- lapply(seq_len(m), function(i) {
    p <- per[[i]]
    auc <- delong_auc(p$ps[p$treated == 1], p$ps[p$treated == 0])
    lo <- max(tapply(p$ps, p$treated, min))
    hi <- min(tapply(p$ps, p$treated, max))
    data.frame(imputation = i, cstat = auc$auc, se = auc$se,
               cstat_weighted = weighted_auc(p$ps, p$treated, p$weights),
               support_lo = lo, support_hi = hi,
               pct_outside = mean(p$ps < lo | p$ps > hi),
               stringsAsFactors = FALSE)
  })
  per_imp <- do.call(rbind, rows)
  cstat <- pool_cstat(per_imp$cstat, per_imp$se, conf.level)

  wrows <- lapply(seq_len(m), function(i) {
    p <- per[[i]]
    arms <- sort(unique(p$treat))
    do.call(rbind, lapply(arms, function(a) {
      w <- p$weights[p$treat == a]
      pos <- w[w > 0]
      q <- if (length(pos)) stats::quantile(pos, c(0.5, 0.9, 0.99), names = FALSE) else rep(NA_real_, 3)
      data.frame(imputation = i, arm = as.character(a), n = length(w),
                 n_kept = length(pos),
                 ess = if (length(pos)) sum(pos)^2 / sum(pos^2) else 0,
                 max = if (length(pos)) max(pos) else NA_real_,
                 p50 = q[1], p90 = q[2], p99 = q[3], stringsAsFactors = FALSE)
    }))
  })
  wts <- do.call(rbind, wrows)
  wmean <- stats::aggregate(cbind(n, n_kept, ess, max, p50, p90, p99) ~ arm,
                            data = wts, FUN = mean)
  rownames(per_imp) <- rownames(wts) <- NULL
  structure(
    list(cstat = cstat, cstat_weighted = mean(per_imp$cstat_weighted),
         per_imputation = per_imp, weights = wts,
         weights_mean = wmean, m = m, type = info$type,
         estimand = info$estimand),
    class = "mi_overlap"
  )
}

# AUC of scores x (cases) against y (controls) with the DeLong variance.
delong_auc <- function(x, y) {
  nx <- length(x)
  ny <- length(y)
  if (nx < 2L || ny < 2L) {
    cli::cli_abort("Each arm needs at least 2 patients for the c-statistic.",
                   call = rlang::caller_env(2))
  }
  # psi(a, b) = 1 if a > b, 1/2 if tied, via ranks.
  all_r <- rank(c(x, y))
  rx <- rank(x)
  ry <- rank(y)
  auc <- (sum(all_r[seq_len(nx)]) - nx * (nx + 1) / 2) / (nx * ny)
  v10 <- (all_r[seq_len(nx)] - rx) / ny
  v01 <- 1 - (all_r[nx + seq_len(ny)] - ry) / nx
  var_auc <- stats::var(v10) / nx + stats::var(v01) / ny
  list(auc = auc, se = sqrt(var_auc))
}

# Rubin's rules for c-statistics on the logit scale.
pool_cstat <- function(auc, se, conf.level) {
  m <- length(auc)
  z <- stats::qnorm(1 - (1 - conf.level) / 2)
  ok <- auc > 0 & auc < 1 & se > 0
  if (!all(ok)) {
    est <- mean(auc)
    return(data.frame(estimate = est, conf.low = NA_real_, conf.high = NA_real_,
                      m = m))
  }
  q <- stats::qlogis(auc)
  u <- (se / (auc * (1 - auc)))^2
  if (m == 1L) {
    qbar <- q
    half <- z * sqrt(u)
  } else {
    p <- mice::pool.scalar(q, u, n = Inf)
    qbar <- p$qbar
    half <- stats::qt(1 - (1 - conf.level) / 2, p$df) * sqrt(p$t)
  }
  data.frame(estimate = stats::plogis(qbar), conf.low = stats::plogis(qbar - half),
             conf.high = stats::plogis(qbar + half), m = m)
}

#' @export
print.mi_overlap <- function(x, ...) {
  cli::cli_h1("Overlap and weight diagnostics")
  cs <- x$cstat
  f <- function(v, d = 3) formatC(v, format = "f", digits = d)
  pi <- x$per_imputation
  cli::cli_bullets(c(
    "*" = paste0("Propensity score c-statistic: ", f(cs$estimate),
                 if (!is.na(cs$conf.low)) paste0(" (", f(cs$conf.low), " to ", f(cs$conf.high), ")"),
                 if (x$m > 1L) paste0(", pooled over ", x$m, " imputations on the logit scale") else "",
                 "."),
    "*" = paste0("Weighted c-statistic after ", if (identical(x$type, "matching")) "matching" else "weighting",
                 ": ", f(x$cstat_weighted), " (near 0.5 when the weighted arms are alike)",
                 if (x$m > 1L) ", mean over imputations" else "", "."),
    "*" = paste0("Outside common support: ", fmt_pct(mean(pi$pct_outside)),
                 " of patients", if (x$m > 1L) " (mean over imputations)" else "", ".")
  ))
  cli::cli_text("")
  wm <- x$weights_mean
  wm[] <- lapply(wm, function(v) if (is.numeric(v)) signif(v, 3) else v)
  cli::cli_text("Weights by arm (non-zero weights{if (x$m > 1L) ', mean over imputations' else ''}):")
  print(wm, row.names = FALSE)
  invisible(x)
}

#' @rdname mi_overlap
#' @param ... Not used.
#' @export
tidy.mi_overlap <- function(x, ...) {
  dplyr::as_tibble(x$weights)
}
