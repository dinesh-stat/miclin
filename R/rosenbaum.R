#' Rosenbaum sensitivity bounds for matched pairs
#'
#' `mi_rosenbaum()` asks how strong hidden bias would have to be to change
#' the conclusion of a 1:1 matched comparison. Within a matched pair, an
#' unmeasured confounder may make one patient up to \eqn{\Gamma} times as
#' likely as the other to be treated. For each \eqn{\Gamma} the upper bound
#' of the one-sided p-value of the test of no treatment effect is given; the
#' critical \eqn{\Gamma} is the largest at which the bound stays below
#' `alpha`. Unlike the E-value ([mi_evalue()]), which bounds the confounding
#' needed to explain away an estimate, \eqn{\Gamma} bounds the treatment
#' assignment odds within pairs; the two are complementary.
#'
#' The test follows the outcome:
#'
#' * **binary**: the McNemar-type sign test on discordant pairs. Under
#'   \eqn{\Gamma} the number of discordant pairs in which the treated
#'   patient has the event is at most Binomial(\eqn{D},
#'   \eqn{\Gamma/(1+\Gamma)}), and the bound is its exact upper tail
#'   \eqn{P(X \ge T)} (Rosenbaum 2002, section 4.3).
#' * **continuous**: the Wilcoxon signed-rank test on the paired differences
#'   (treated minus control), with the normal approximation of Rosenbaum
#'   (2002, section 4.3.3); zero differences are dropped and ties get
#'   average ranks, as in `rbounds::psens()`.
#' * **survival** (`Surv(time, event)`): the sign test on the pairs whose
#'   order of failure is known (the shorter time is an event and the times
#'   differ), counting the pairs in which the treated patient failed first.
#'   This is the paired test for censored outcomes of Rosenbaum (2002,
#'   section 4.4.3) in its simplest form; pairs censored before either fails
#'   carry no information and are dropped.
#'
#' The test is one-sided in the direction of the observed effect. Because
#' the direction is chosen from the data, a one-sided `alpha` of 0.05
#' corresponds to a two-sided test at 0.10; use `alpha = 0.025` for the
#' two-sided 0.05 convention. With multiple imputations the direction is
#' that of the effect over all imputations (the sign of the summed
#' statistics), the bound is computed in that direction in each completed
#' data set, and the median over imputations is reported (the median
#' p-value rule of Eekhout et al. 2017); the critical \eqn{\Gamma} is
#' likewise the median.
#'
#' @param x A result of [mi_match()] with 1:1 matching without replacement.
#' @param formula `outcome ~ treatment`, or `Surv(time, event) ~ treatment`.
#' @param gamma Values of \eqn{\Gamma} (at least 1).
#' @param alpha Significance level for the critical \eqn{\Gamma}.
#' @param evalue Optional result of [mi_evalue()] to print beside the
#'   bounds.
#' @return An object of class `"mi_rosenbaum"`: a data frame with `gamma`
#'   and `p_upper` (median over imputations), with attributes `type`,
#'   `critical_gamma`, `per_imputation` (the bounds in each imputation),
#'   `pairs` (informative pairs and those favouring control, per
#'   imputation) and `evalue`.
#' @references Rosenbaum PR (2002). *Observational Studies*, 2nd edition.
#'   Springer.
#'
#'   Eekhout I, van de Wiel MA, Heymans MW (2017). Methods for significance
#'   testing of categorical covariates in logistic regression models after
#'   multiple imputation. *BMC Medical Research Methodology* 17, 129.
#' @export
#' @examples
#' cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
#' mt <- mi_match(cc, treated ~ age + sex + diabetes + stage)
#' mi_rosenbaum(mt, survival::Surv(time, event) ~ treated)
#' mi_rosenbaum(mt, event ~ treated, gamma = c(1, 1.5, 2))
mi_rosenbaum <- function(x, formula, gamma = c(1, 1.1, 1.25, 1.5, 1.75, 2, 2.5, 3),
                         alpha = 0.05, evalue = NULL) {
  check_causal(x, "mi_rosenbaum")
  info <- causal_info(x)
  if (info$type != "matching" || isTRUE(info$replace) || !identical(as.numeric(info$ratio %||% 1), 1)) {
    cli::cli_abort("{.fn mi_rosenbaum} needs 1:1 matching without replacement.")
  }
  check_binary_design(x, "mi_rosenbaum")
  if (!inherits(formula, "formula") || length(formula) != 3L ||
      !identical(all.vars(formula[[3]]), info$treatment)) {
    cli::cli_abort("{.arg formula} must be {.code outcome ~ {info$treatment}}.")
  }
  if (!is.numeric(gamma) || !length(gamma) || anyNA(gamma) || any(gamma < 1)) {
    cli::cli_abort("{.arg gamma} must be numbers of at least 1.")
  }
  gamma <- sort(unique(gamma))
  if (!is.numeric(alpha) || length(alpha) != 1L || is.na(alpha) || alpha <= 0 || alpha >= 0.5) {
    cli::cli_abort("{.arg alpha} must be a number between 0 and 0.5.")
  }
  if (!is.null(evalue) && !inherits(evalue, "mi_evalue")) {
    cli::cli_abort("{.arg evalue} must come from {.fn mi_evalue}.")
  }
  surv <- is_surv_call(formula[[2]])
  m <- n_imputations(x)
  prs <- lapply(seq_len(m), function(i) {
    d <- causal_data(x, i)
    matched_pairs(d[d$weights > 0, , drop = FALSE], formula, info, surv)
  })
  # one direction for all imputations: that of the effect on average
  direction <- sign(sum(vapply(prs, pair_direction, numeric(1))))
  if (direction == 0) direction <- 1
  per <- lapply(prs, function(pr) {
    stat <- rosenbaum_stat(pr, direction)
    list(type = pr$type, p = vapply(gamma, stat$p, numeric(1)),
         critical = critical_gamma(stat$p, alpha), pairs = stat$pairs)
  })
  type <- per[[1]]$type
  pmat <- do.call(rbind, lapply(per, `[[`, "p"))
  out <- data.frame(gamma = gamma, p_upper = apply(pmat, 2, stats::median))
  colnames(pmat) <- format(gamma)
  structure(out, class = c("mi_rosenbaum", "data.frame"), type = type,
            critical_gamma = stats::median(vapply(per, `[[`, numeric(1), "critical")),
            per_imputation = pmat, alpha = alpha, m = m,
            pairs = do.call(rbind, lapply(per, `[[`, "pairs")), evalue = evalue,
            direction = direction)
}

# Treated and control outcome of each matched pair.
matched_pairs <- function(d, formula, info, surv, call = rlang::caller_env(2)) {
  tr <- d[[info$treatment]]
  sc <- as.character(d$subclass)
  ok <- !is.na(sc)
  d <- d[ok, , drop = FALSE]
  tr <- tr[ok]
  sc <- sc[ok]
  if (any(table(sc) != 2L)) {
    cli::cli_abort("Every matched set must be a pair.", call = call)
  }
  i1 <- which(tr == 1)
  i0 <- which(tr == 0)
  i0 <- i0[match(sc[i1], sc[i0])]
  if (surv) {
    y <- eval(formula[[2]], d, environment(formula))
    if (ncol(y) != 2L) {
      cli::cli_abort("A survival outcome must be {.code Surv(time, event)}.", call = call)
    }
    return(list(type = "survival", t1 = y[i1, 1], e1 = y[i1, 2], t0 = y[i0, 1], e0 = y[i0, 2]))
  }
  y <- eval(formula[[2]], d, environment(formula))
  if (anyNA(y)) cli::cli_abort("The outcome has missing values.", call = call)
  binary <- is.logical(y) || (is.factor(y) && nlevels(droplevels(y)) == 2L) ||
    (is.numeric(y) && all(y %in% c(0, 1)))
  if (binary) {
    y <- if (is.factor(y)) as.integer(y == levels(droplevels(y))[2]) else as.integer(y)
    return(list(type = "binary", y1 = y[i1], y0 = y[i0]))
  }
  if (!is.numeric(y)) cli::cli_abort("The outcome must be binary, numeric or {.code Surv()}.", call = call)
  list(type = "continuous", y1 = y[i1], y0 = y[i0])
}

# Discordant counts: pairs in which the treated patient has the higher
# outcome (the event, or the earlier failure) and those in which the
# control has.
pair_counts <- function(pr) {
  if (pr$type == "binary") {
    return(c(sum(pr$y1 == 1 & pr$y0 == 0), sum(pr$y1 == 0 & pr$y0 == 1)))
  }
  c(sum(pr$t1 < pr$t0 & pr$e1 > 0), sum(pr$t0 < pr$t1 & pr$e0 > 0))
}

# Direction of the observed effect in one imputation: +1 when the treated
# have the higher outcome (or the event, or fail first).
pair_direction <- function(pr) {
  if (pr$type == "continuous") {
    dif <- pr$y1 - pr$y0
    dif <- dif[dif != 0]
    r <- rank(abs(dif), ties.method = "average")
    return(sign(sum(r[dif > 0]) - sum(r) / 2))
  }
  k <- pair_counts(pr)
  sign(k[1] - k[2])
}

# p(gamma): upper bound of the one-sided p-value in the given direction.
rosenbaum_stat <- function(pr, direction = pair_direction(pr)) {
  if (direction == 0) direction <- 1
  if (pr$type == "continuous") {
    dif <- pr$y1 - pr$y0
    dif <- dif[dif != 0]
    r <- rank(abs(dif), ties.method = "average")
    t_plus <- if (direction > 0) sum(r[dif > 0]) else sum(r[dif < 0])
    p <- function(g) {
      q <- g / (1 + g)
      stats::pnorm((t_plus - q * sum(r)) / sqrt(q * (1 - q) * sum(r^2)), lower.tail = FALSE)
    }
    return(list(p = p, pairs = data.frame(informative = length(dif), statistic = t_plus)))
  }
  ab <- pair_counts(pr)
  n <- sum(ab)
  k <- if (direction > 0) ab[1] else ab[2]
  p <- function(g) {
    if (n == 0L) return(1)
    stats::pbinom(k - 1, n, g / (1 + g), lower.tail = FALSE)
  }
  list(p = p, pairs = data.frame(informative = n, statistic = k))
}

critical_gamma <- function(p, alpha) {
  if (p(1) >= alpha) return(1)
  f <- function(lg) p(exp(lg)) - alpha
  if (f(log(1000)) < 0) return(Inf)
  exp(stats::uniroot(f, c(0, log(1000)), tol = 1e-8)$root)
}

#' @export
print.mi_rosenbaum <- function(x, ...) {
  if (is.null(attr(x, "type"))) return(NextMethod())
  test <- switch(attr(x, "type"), binary = "McNemar-type sign test on discordant pairs",
                 continuous = "Wilcoxon signed-rank test on paired differences",
                 survival = "sign test on pairs with a known order of failure")
  m <- attr(x, "m")
  pairs <- attr(x, "pairs")
  cg <- attr(x, "critical_gamma")
  cli::cli_h1("Rosenbaum sensitivity bounds")
  cli::cli_bullets(c(
    "*" = "Test: {test}; {round(stats::median(pairs$informative))} informative pair{?s}{if (m > 1L) ' (median over imputations)' else ''}.",
    "*" = "Upper bound of the one-sided p-value at each Gamma{if (m > 1L) paste0(', median over ', m, ' imputations') else ''}.",
    "i" = if (cg <= 1) "Not significant at alpha = {attr(x, 'alpha')} even without hidden bias." else
      "Critical Gamma {.strong {formatC(cg, format = 'f', digits = 2)}}: hidden bias that changes the odds of treatment within pairs by this factor could make the result non-significant at alpha = {attr(x, 'alpha')}."
  ))
  tab <- data.frame(Gamma = x$gamma, p_upper = signif(x$p_upper, 3))
  print(tab, row.names = FALSE)
  ev <- attr(x, "evalue")
  if (!is.null(ev)) {
    cli::cli_text("")
    cli::cli_bullets(c(
      "*" = "E-value: {formatC(ev$evalue_estimate[1], format = 'f', digits = 2)} for the estimate, {formatC(ev$evalue_ci[1], format = 'f', digits = 2)} for the confidence limit ({ev$type[1]} {signif(ev$estimate[1], 3)})."
    ))
  }
  invisible(x)
}
