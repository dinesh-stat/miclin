#' Truncate extreme weights
#'
#' `mi_trim_weights()` truncates (winsorizes) weights. By default only the
#' largest weights are lowered: weights above the 99th percentile of the
#' non-zero weights of their treatment arm are set to that percentile,
#' separately in each imputation. A lower bound is applied only when `lower`
#' is given. With `type = "fixed"`, `upper` and `lower` are weight values
#' instead of quantiles. Zero weights (patients outside a restricted range)
#' stay zero.
#'
#' The `trim` argument of [mi_weight()] uses this same rule (`trim = 0.99`
#' is `mi_trim_weights(x, upper = 0.99)`), so both give the same weights.
#' [combine_weights()] caps a product of weights at one overall quantile,
#' since it does not know the treatment arms.
#'
#' The result records, per imputation and treatment arm, the effective
#' sample size (Kish), the largest weight and the number of weights changed,
#' before and after truncation, in the attribute `"mi_trim"`; [mi_ess()] on
#' the result gives the new effective sample sizes.
#'
#' [crump_alpha()] and the `restrict` argument of [mi_weight()] drop
#' patients with extreme propensity scores instead of capping their weights.
#' Truncation lowers the variance at the price of some bias, and changes the
#' target population slightly; report it.
#'
#' @param x A result of [mi_weight()] (on imputed or complete data), or a
#'   numeric vector of weights.
#' @param upper Upper bound: a quantile between 0 and 1 for
#'   `type = "quantile"` (default 0.99), or a weight value for
#'   `type = "fixed"`. `NULL` for none.
#' @param lower Optional lower bound, on the same scale as `upper`. `NULL`
#'   (the default) leaves small weights unchanged.
#' @param type `"quantile"` or `"fixed"`.
#' @param by_arm Compute quantile bounds separately in each treatment arm
#'   (the default)? Ignored for fixed bounds.
#' @param arm For a numeric `x`: optional treatment vector of the same
#'   length, for bounds within arm. Without it the bounds are computed over
#'   all weights.
#' @return An object of the same class as `x` with truncated weights and the
#'   attribute `"mi_trim"`: a data frame with columns `imputation`, `arm`,
#'   `lower`, `upper`, `n_trimmed`, `max_before`, `max_after`, `ess_before`
#'   and `ess_after`.
#' @export
#' @examples
#' w <- c(0.5, 1, 1.2, 2, 30)
#' mi_trim_weights(w, upper = 0.75)
#' cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
#' wt <- mi_weight(cc, treated ~ age + sex + diabetes + stage, estimand = "ATT")
#' wt2 <- mi_trim_weights(wt)
#' attr(wt2, "mi_trim")
mi_trim_weights <- function(x, upper = 0.99, lower = NULL,
                            type = c("quantile", "fixed"), by_arm = TRUE,
                            arm = NULL) {
  type <- rlang::arg_match(type)
  spec <- trim_spec(upper, lower, type, by_arm)
  if (is.numeric(x) && !is.object(x)) {
    check_weights(x)
    if (!is.null(arm) && length(arm) != length(x)) {
      cli::cli_abort("{.arg arm} must have the same length as the weights.")
    }
    if (is.null(arm)) {
      arm <- rep("all", length(x))
      spec$by_arm <- FALSE
    }
    res <- trim_one(x, as.character(arm), spec)
    out <- res$w
    attr(out, "mi_trim") <- cbind(imputation = "1", res$summary, stringsAsFactors = FALSE)
    return(out)
  }
  if (!inherits(x, c("weightit", "wimids"))) {
    cli::cli_abort("{.arg x} must come from {.fn mi_weight} or be a numeric vector of weights.")
  }
  # a continuous treatment has no arms: truncate over all patients
  if (isTRUE(attr(x, "mi_causal_info")$continuous)) spec$by_arm <- FALSE
  apply_trim(x, spec)
}

# Validate truncation bounds and return them as one specification.
trim_spec <- function(upper, lower, type, by_arm, call = rlang::caller_env()) {
  for (nm in c("upper", "lower")) {
    v <- get(nm)
    if (!is.null(v) && (!is.numeric(v) || length(v) != 1L || is.na(v))) {
      cli::cli_abort("{.arg {nm}} must be a single number or {.code NULL}.", call = call)
    }
    if (!is.null(v) && type == "quantile" && (v <= 0 || v >= 1)) {
      cli::cli_abort("For {.code type = \"quantile\"}, {.arg {nm}} must be between 0 and 1.",
                     call = call)
    }
    if (!is.null(v) && type == "fixed" && v <= 0) {
      cli::cli_abort("{.arg {nm}} must be a positive weight.", call = call)
    }
  }
  if (is.null(upper) && is.null(lower)) {
    cli::cli_abort("Give {.arg upper}, {.arg lower} or both.", call = call)
  }
  if (!is.null(upper) && !is.null(lower) && lower >= upper) {
    cli::cli_abort("{.arg lower} must be below {.arg upper}.", call = call)
  }
  if (!is.logical(by_arm) || length(by_arm) != 1L || is.na(by_arm)) {
    cli::cli_abort("{.arg by_arm} must be {.code TRUE} or {.code FALSE}.", call = call)
  }
  list(upper = upper, lower = lower, type = type,
       by_arm = by_arm && type == "quantile")
}

# Truncate the weights of a weightit or wimids object in every imputation.
apply_trim <- function(x, spec) {
  models <- if (inherits(x, "wimids")) x$models else list(x)
  summ <- vector("list", length(models))
  for (i in seq_along(models)) {
    w <- models[[i]]$weights
    check_weights(w, if (length(models) > 1L) paste0("weights in imputation ", i) else "weights")
    res <- trim_one(w, as.character(models[[i]]$treat), spec)
    models[[i]]$weights <- res$w
    summ[[i]] <- cbind(imputation = as.character(i), res$summary, stringsAsFactors = FALSE)
  }
  if (inherits(x, "wimids")) x$models <- models else x$weights <- models[[1]]$weights
  info <- attr(x, "mi_causal_info")
  if (!is.null(info)) {
    info$truncate <- spec
    attr(x, "mi_causal_info") <- info
  }
  summary <- do.call(rbind, summ)
  rownames(summary) <- NULL
  attr(x, "mi_trim") <- summary
  x
}

trim_one <- function(w, arm, spec) {
  arms <- sort(unique(arm))
  groups <- if (spec$by_arm) lapply(arms, function(a) arm == a) else list(rep(TRUE, length(w)))
  new <- w
  bounds <- matrix(NA_real_, length(groups), 2L)
  for (g in seq_along(groups)) {
    k <- groups[[g]] & w > 0
    if (!any(k)) next
    b <- vapply(list(spec$lower, spec$upper), function(a) {
      if (is.null(a)) NA_real_ else if (spec$type == "quantile")
        stats::quantile(w[k], a, names = FALSE) else a
    }, numeric(1))
    lo <- if (is.na(b[1])) -Inf else b[1]
    hi <- if (is.na(b[2])) Inf else b[2]
    new[k] <- pmin(pmax(w[k], lo), hi)
    bounds[g, ] <- b
  }
  kish <- function(v) if (any(v > 0)) sum(v)^2 / sum(v^2) else 0
  summary <- do.call(rbind, lapply(seq_along(arms), function(j) {
    k <- arm == arms[j]
    b <- bounds[if (spec$by_arm) j else 1L, ]
    data.frame(arm = arms[j], lower = b[1], upper = b[2],
               n_trimmed = sum(new[k] != w[k]), max_before = max(w[k]),
               max_after = max(new[k]), ess_before = kish(w[k]),
               ess_after = kish(new[k]), stringsAsFactors = FALSE)
  }))
  list(w = new, summary = summary)
}
