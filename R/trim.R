#' Truncate extreme weights
#'
#' `mi_trim_weights()` truncates (winsorizes) weights: weights below the
#' lower bound are raised to it and weights above the upper bound lowered to
#' it. By default the bounds are the 1st and 99th percentiles of the
#' non-zero weights, computed separately in each imputation; with
#' `type = "fixed"` they are the values in `at`. Zero weights (patients
#' outside a restricted range) stay zero.
#'
#' The result records, per imputation and treatment group, the effective
#' sample size (Kish), the largest weight and the number of weights changed,
#' before and after truncation, in the attribute `"mi_trim"`; [mi_ess()] on
#' the result gives the new effective sample sizes.
#'
#' Related helpers: the `trim` argument of [mi_weight()] caps only the
#' largest weights at one quantile (with [WeightIt::trim()]) when the
#' weights are estimated; [combine_weights()] can cap a product of weights;
#' [crump_alpha()] and the `restrict` argument of [mi_weight()] drop
#' patients with extreme propensity scores instead of capping their weights.
#' Truncation lowers the variance at the price of some bias, and changes the
#' target population slightly; report it.
#'
#' @param x A result of [mi_weight()] (on imputed or complete data), or a
#'   numeric vector of weights.
#' @param at Two bounds: quantiles between 0 and 1 for `type = "quantile"`
#'   (`NA` for no lower or no upper bound), or weight values for
#'   `type = "fixed"`.
#' @param type `"quantile"` or `"fixed"`.
#' @return An object of the same class as `x` with truncated weights and the
#'   attribute `"mi_trim"`: a data frame with columns `imputation`, `arm`,
#'   `lower`, `upper`, `n_trimmed`, `max_before`, `max_after`, `ess_before`
#'   and `ess_after`.
#' @export
#' @examples
#' w <- c(0.5, 1, 1.2, 2, 30)
#' mi_trim_weights(w, at = c(NA, 0.75))
#' cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
#' wt <- mi_weight(cc, treated ~ age + sex + diabetes + stage, estimand = "ATT")
#' wt2 <- mi_trim_weights(wt, at = c(0.01, 0.99))
#' attr(wt2, "mi_trim")
mi_trim_weights <- function(x, at = c(0.01, 0.99), type = c("quantile", "fixed")) {
  type <- rlang::arg_match(type)
  if (!is.numeric(at) || length(at) != 2L || all(is.na(at))) {
    cli::cli_abort("{.arg at} must give two bounds (use {.code NA} for none).")
  }
  if (type == "quantile" && any(at[!is.na(at)] < 0 | at[!is.na(at)] > 1)) {
    cli::cli_abort("For {.code type = \"quantile\"}, {.arg at} must lie between 0 and 1.")
  }
  if (!anyNA(at) && at[1] > at[2]) cli::cli_abort("The lower bound must not exceed the upper bound.")
  if (is.numeric(x) && !is.object(x)) {
    if (anyNA(x) || any(x < 0)) cli::cli_abort("Weights must be non-negative and not missing.")
    res <- trim_one(x, rep("all", length(x)), at, type)
    out <- res$w
    attr(out, "mi_trim") <- cbind(imputation = "1", res$summary, stringsAsFactors = FALSE)
    return(out)
  }
  if (!inherits(x, c("weightit", "wimids"))) {
    cli::cli_abort("{.arg x} must come from {.fn mi_weight} or be a numeric vector of weights.")
  }
  models <- if (inherits(x, "wimids")) x$models else list(x)
  summ <- vector("list", length(models))
  for (i in seq_along(models)) {
    res <- trim_one(models[[i]]$weights, as.character(models[[i]]$treat), at, type)
    models[[i]]$weights <- res$w
    summ[[i]] <- cbind(imputation = as.character(i), res$summary, stringsAsFactors = FALSE)
  }
  if (inherits(x, "wimids")) x$models <- models else x$weights <- models[[1]]$weights
  info <- attr(x, "mi_causal_info")
  if (!is.null(info)) {
    info$truncate <- list(at = at, type = type)
    attr(x, "mi_causal_info") <- info
  }
  summary <- do.call(rbind, summ)
  rownames(summary) <- NULL
  attr(x, "mi_trim") <- summary
  x
}

trim_one <- function(w, arm, at, type) {
  pos <- w > 0
  bounds <- if (type == "quantile") {
    vapply(at, function(a) if (is.na(a)) NA_real_ else
      stats::quantile(w[pos], a, names = FALSE), numeric(1))
  } else {
    at
  }
  lo <- if (is.na(bounds[1])) -Inf else bounds[1]
  hi <- if (is.na(bounds[2])) Inf else bounds[2]
  new <- w
  new[pos] <- pmin(pmax(w[pos], lo), hi)
  kish <- function(v) if (any(v > 0)) sum(v)^2 / sum(v^2) else 0
  arms <- sort(unique(arm))
  summary <- do.call(rbind, lapply(arms, function(a) {
    k <- arm == a
    data.frame(arm = a, lower = bounds[1], upper = bounds[2],
               n_trimmed = sum(new[k] != w[k]), max_before = max(w[k]),
               max_after = max(new[k]), ess_before = kish(w[k]),
               ess_after = kish(new[k]), stringsAsFactors = FALSE)
  }))
  list(w = new, summary = summary)
}
