#' Check convergence and plausibility of imputations
#'
#' `mi_check()` reports two things for each imputed variable:
#'
#' * **Convergence**: the Gelman-Rubin potential scale reduction factor
#'   (R-hat) of the chain means and chain variances over the second half of
#'   the iterations. Values above `rhat_threshold` suggest more iterations
#'   are needed. Needs at least 2 imputations and 4 iterations; otherwise
#'   convergence is reported as *not assessable*, never as a pass.
#' * **Plausibility**: for numeric variables, the share of imputed values
#'   outside the observed range and the standardized difference between
#'   imputed and observed means; for categorical variables, the largest
#'   difference in level proportions. Differences are expected when data are
#'   missing at random, so a flag means "look at the plot", not "wrong".
#'
#' @param imp A `mids` or `mi_mids` object.
#' @param rhat_threshold R-hat above which a variable is flagged.
#' @param smd_threshold Absolute standardized mean difference (or difference
#'   in proportions) above which a variable is flagged.
#'
#' @return An object of class `mi_check`: a list with data frames
#'   `convergence` (`variable`, `rhat_mean`, `rhat_var`, `flag`),
#'   `assessable` (`TRUE` when R-hat could be computed for every imputed
#'   variable) and
#'   `plausibility` (`variable`, `n_imputed`, `out_of_range`, `difference`,
#'   `flag`), and the thresholds used.
#' @export
#' @examples
#' \donttest{
#' imp <- mi_impute(miclin_cohort, treatment = "treated", time = "time",
#'                  event = "event", id = "id", m_rule = "fixed", m = 5,
#'                  seed = 1, check = FALSE)
#' mi_check(imp)
#' }
mi_check <- function(imp, rhat_threshold = 1.1, smd_threshold = 0.5) {
  if (!mice::is.mids(imp)) {
    cli::cli_abort("{.arg imp} must be a {.cls mids} object.")
  }
  imputed <- names(imp$method)[imp$method != "" & colSums(is.na(imp$data)) > 0]

  conv <- lapply(imputed, function(v) {
    data.frame(variable = v,
               rhat_mean = rhat(imp$chainMean, v),
               rhat_var = rhat(imp$chainVar, v),
               stringsAsFactors = FALSE)
  })
  conv <- if (length(conv)) do.call(rbind, conv) else
    data.frame(variable = character(), rhat_mean = numeric(),
               rhat_var = numeric(), stringsAsFactors = FALSE)
  conv$flag <- !is.na(conv$rhat_mean) &
    (conv$rhat_mean > rhat_threshold |
       (!is.na(conv$rhat_var) & conv$rhat_var > rhat_threshold))

  plaus <- lapply(imputed, function(v) plausibility(imp, v))
  plaus <- if (length(plaus)) do.call(rbind, plaus) else
    data.frame(variable = character(), n_imputed = integer(),
               out_of_range = numeric(), difference = numeric(),
               stringsAsFactors = FALSE)
  plaus$flag <- (!is.na(plaus$difference) & abs(plaus$difference) > smd_threshold) |
    (!is.na(plaus$out_of_range) & plaus$out_of_range > 0)

  rownames(conv) <- rownames(plaus) <- NULL
  assessable <- nrow(conv) == 0L || all(!is.na(conv$rhat_mean))
  structure(
    list(convergence = conv, assessable = assessable, plausibility = plaus,
         rhat_threshold = rhat_threshold, smd_threshold = smd_threshold,
         m = imp$m, maxit = imp$iteration, chains = !is.null(imp$chainMean)),
    class = "mi_check"
  )
}

# Gelman-Rubin R-hat for one variable from a [var, iteration, chain] array.
rhat <- function(chains, v) {
  if (is.null(chains) || !v %in% dimnames(chains)[[1]]) return(NA_real_)
  x <- chains[v, , , drop = TRUE]
  if (is.null(dim(x)) || ncol(x) < 2L || nrow(x) < 4L) return(NA_real_)
  x <- x[(floor(nrow(x) / 2) + 1):nrow(x), , drop = FALSE]
  if (anyNA(x)) return(NA_real_)
  n <- nrow(x)
  w <- mean(apply(x, 2, var))
  b <- n * var(colMeans(x))
  if (!is.finite(w) || w == 0) return(NA_real_)
  sqrt(((n - 1) / n * w + b / n) / w)
}

plausibility <- function(imp, v) {
  obs <- imp$data[[v]][!is.na(imp$data[[v]])]
  imps <- imp$imp[[v]]
  vals <- unlist(imps, use.names = FALSE)
  n_imp <- nrow(imps)
  if (is.numeric(obs)) {
    rng <- range(obs)
    out <- mean(vals < rng[1] | vals > rng[2])
    s <- sd(obs)
    diff <- if (is.finite(s) && s > 0) (mean(vals) - mean(obs)) / s else NA_real_
  } else {
    lv <- levels(imp$data[[v]]) %||% unique(as.character(obs))
    p_obs <- table(factor(obs, levels = lv)) / length(obs)
    p_imp <- table(factor(as.character(vals), levels = lv)) / length(vals)
    out <- NA_real_
    diff <- max(abs(p_imp - p_obs))
  }
  data.frame(variable = v, n_imputed = n_imp, out_of_range = out,
             difference = diff, stringsAsFactors = FALSE)
}

warn_check <- function(chk) {
  bad_c <- chk$convergence$variable[chk$convergence$flag]
  bad_p <- chk$plausibility$variable[chk$plausibility$flag]
  if (!isTRUE(chk$assessable)) {
    cli::cli_inform(c("i" = not_assessable_text(chk)))
  }
  if (length(bad_c)) {
    cli::cli_warn(c(
      "Possible non-convergence (R-hat > {chk$rhat_threshold}) for {.val {bad_c}}.",
      "i" = "Consider a larger {.arg maxit} and look at {.code plot(imp)}."
    ))
  }
  if (length(bad_p)) {
    cli::cli_warn(c(
      "Imputed values differ notably from observed for {.val {bad_p}}.",
      "i" = "This can be expected under MAR; check {.code mice::densityplot(imp)}."
    ))
  }
  invisible(chk)
}

not_assessable_text <- function(chk) {
  if (isFALSE(chk$chains)) {
    return("Convergence not assessable: these imputations have no chain statistics \\
            (for example, made with smcfcs).")
  }
  paste0("Convergence not assessable: R-hat needs at least 2 imputations and ",
         "4 iterations (m = ", chk$m, ", maxit = ", chk$maxit, ").")
}

#' @export
print.mi_check <- function(x, ...) {
  cli::cli_h1("Imputation checks")
  cli::cli_text("m = {x$m}, maxit = {x$maxit}.")
  cli::cli_h2("Convergence (R-hat, second half of iterations)")
  conv <- x$convergence
  if (!isTRUE(x$assessable)) {
    cli::cli_alert_warning(not_assessable_text(x))
  }
  conv$rhat_mean <- round(conv$rhat_mean, 3)
  conv$rhat_var <- round(conv$rhat_var, 3)
  print(conv, row.names = FALSE)
  cli::cli_h2("Plausibility (imputed vs observed)")
  pl <- x$plausibility
  pl$out_of_range <- round(pl$out_of_range, 3)
  pl$difference <- round(pl$difference, 3)
  print(pl, row.names = FALSE)
  invisible(x)
}
