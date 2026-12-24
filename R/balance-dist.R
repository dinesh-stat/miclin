# Distribution balance, weighted ROC, calibration and ESS plots ---------------

# Covariates of the propensity score model and, per imputation, the full
# data (all patients) with their weights.
dist_parts <- function(x, covariates = NULL, fn = "mi_dist_balance",
                       call = rlang::caller_env()) {
  check_causal(x, call = call)
  check_binary_design(x, fn, call = call)
  info <- causal_info(x)
  m <- n_imputations(x)
  first <- causal_data(x, 1L, all = TRUE)
  covs <- covariates %||% setdiff(all.vars(info$formula[[3]]), ".")
  check_columns(covs, first, "covariates", call = call)
  list(info = info, m = m, covariates = covs,
       data = function(i) if (i == 1L) first else causal_data(x, i, all = TRUE))
}

# Arm indicator (1 = treated) from the coded 0/1 treatment.
treated_flag <- function(d, info) {
  v <- d[[info$treatment]]
  if (is.factor(v)) v <- as.character(v)
  as.integer(as.character(v) == as.character(max(as.numeric(as.character(v)))))
}

# Numeric columns for each covariate: the variable itself, or one 0/1
# column per level of a factor, character or logical.
dummy_columns <- function(d, covs) {
  out <- list()
  for (v in covs) {
    x <- d[[v]]
    if (is.logical(x)) x <- as.integer(x)
    if (is.numeric(x)) {
      out[[v]] <- as.numeric(x)
    } else {
      x <- as.factor(x)
      lev <- levels(droplevels(x))
      if (length(lev) == 2L) {
        out[[paste0(v, "_", lev[2])]] <- as.numeric(x == lev[2])
      } else {
        for (l in lev) out[[paste0(v, "_", l)]] <- as.numeric(x == l)
      }
    }
  }
  as.data.frame(out, optional = TRUE, check.names = FALSE)
}

# Largest difference between the weighted empirical distribution functions
# of x in the two arms (the weighted Kolmogorov-Smirnov statistic).
weighted_ks <- function(x, treat, w) {
  keep <- w > 0 & !is.na(x)
  x <- x[keep]
  treat <- treat[keep]
  w <- w[keep]
  o <- order(x)
  x <- x[o]
  w1 <- ifelse(treat[o] == 1L, w[o], 0) / sum(w[treat == 1L])
  w0 <- ifelse(treat[o] == 0L, w[o], 0) / sum(w[treat == 0L])
  d <- cumsum(w1) - cumsum(w0)
  # evaluate only at the last of tied values
  last <- c(x[-1] != x[-length(x)], TRUE)
  max(abs(d[last]))
}

# Weighted quantiles (inverse of the weighted empirical distribution).
weighted_quantile <- function(x, w, probs) {
  keep <- w > 0 & !is.na(x)
  x <- x[keep]
  w <- w[keep]
  o <- order(x)
  x <- x[o]
  cw <- cumsum(w[o]) / sum(w)
  vapply(probs, function(p) x[min(which(cw >= p - 1e-12))], numeric(1))
}

#' Distributional balance of covariates
#'
#' Standardized mean differences compare only means: two arms can have the
#' same mean and different spreads or tails. `mi_dist_balance()` gives, for
#' each covariate before and after matching or weighting, the largest
#' difference between the (weighted) empirical distribution functions of
#' the two arms (the Kolmogorov-Smirnov statistic) and the mean absolute
#' difference between them over the observed values. For a binary
#' covariate or a level of a factor both equal the difference in
#' proportions. On imputed data the statistics are computed in each
#' imputation and averaged; the largest value over imputations is also
#' given. [mi_plot_dist()] draws the distributions.
#'
#' The weights are those of the matching or weighting (matching weights for
#' matched data, so unmatched patients have weight 0); "before" uses equal
#' weights. The statistics agree with the `ks.statistics` of
#' [cobalt::bal.tab()].
#'
#' @param x A result of [mi_match()] or [mi_weight()] with a binary
#'   treatment.
#' @param covariates Covariates to show; by default those of the propensity
#'   score formula.
#' @return A data frame with one row per covariate (or factor level):
#'   `covariate`, `ks_before`, `ks_after` (means over imputations),
#'   `ks_after_max` (the largest over imputations), `ecdf_mean_before` and
#'   `ecdf_mean_after`.
#' @export
#' @examples
#' cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
#' w <- mi_weight(cc, treated ~ age + sex + bmi + stage)
#' mi_dist_balance(w)
mi_dist_balance <- function(x, covariates = NULL) {
  pp <- dist_parts(x, covariates)
  per <- lapply(seq_len(pp$m), function(i) {
    d <- pp$data(i)
    tr <- treated_flag(d, pp$info)
    X <- dummy_columns(d, pp$covariates)
    w <- d$weights
    one <- rep(1, nrow(d))
    stat <- function(v, ww) {
      c(ks = weighted_ks(v, tr, ww), mean = ecdf_mean_diff(v, tr, ww))
    }
    b <- vapply(X, stat, numeric(2), ww = one)
    a <- vapply(X, stat, numeric(2), ww = w)
    list(b = b, a = a)
  })
  avg <- function(part, row) {
    rowMeans(matrix(vapply(per, function(p) p[[part]][row, ], numeric(ncol(per[[1]]$a))),
                    ncol = pp$m))
  }
  mx <- apply(matrix(vapply(per, function(p) p$a["ks", ], numeric(ncol(per[[1]]$a))),
                     ncol = pp$m), 1, max)
  out <- data.frame(covariate = colnames(per[[1]]$a),
                    ks_before = avg("b", "ks"), ks_after = avg("a", "ks"),
                    ks_after_max = mx,
                    ecdf_mean_before = avg("b", "mean"),
                    ecdf_mean_after = avg("a", "mean"),
                    stringsAsFactors = FALSE)
  rownames(out) <- NULL
  structure(out, class = c("mi_dist_balance", "data.frame"), m = pp$m,
            type = pp$info$type)
}

# Mean absolute difference of the weighted ECDFs over the pooled values.
ecdf_mean_diff <- function(x, treat, w) {
  keep <- w > 0 & !is.na(x)
  x <- x[keep]
  treat <- treat[keep]
  w <- w[keep]
  u <- sort(unique(x))
  f <- function(a) {
    s <- tapply(w[treat == a], factor(x[treat == a], levels = u), sum)
    s[is.na(s)] <- 0
    cumsum(s) / sum(s)
  }
  mean(abs(f(1L) - f(0L)))
}

#' @export
print.mi_dist_balance <- function(x, ...) {
  if (is.null(attr(x, "m"))) return(NextMethod())
  m <- attr(x, "m")
  cli::cli_h1("Distributional balance (Kolmogorov-Smirnov)")
  cli::cli_text("Largest difference between the arms' empirical distribution functions, \\
                 before and after {if (identical(attr(x, 'type'), 'matching')) 'matching' else 'weighting'}\\
                 {if (m > 1L) paste0(', averaged over ', m, ' imputations') else ''}.")
  show <- as.data.frame(unclass(x))
  attributes(show) <- attributes(show)[c("names", "row.names", "class")]
  show[] <- lapply(show, function(v) if (is.numeric(v)) round(v, 3) else v)
  print(show, row.names = FALSE)
  invisible(x)
}

#' Plot covariate distributions by arm before and after adjustment
#'
#' `mi_plot_dist()` compares the distribution of each continuous covariate
#' in the two arms, before and after matching or weighting:
#' * `type = "ecdf"`: the weighted empirical distribution functions;
#' * `type = "qq"`: weighted quantiles of the treated against those of the
#'   controls at percentiles 1 to 99 (points on the diagonal mean equal
#'   distributions);
#' * `type = "mirror"`: weighted histograms, treated above and controls
#'   below the axis.
#'
#' On imputed data the curves and quantiles are averaged over imputations
#' (the histograms show the counts averaged over imputations). Categorical
#' covariates are left out: their balance is the difference in proportions,
#' see [mi_balance()] or [mi_dist_balance()].
#'
#' @inheritParams mi_dist_balance
#' @param type `"ecdf"`, `"qq"` or `"mirror"`.
#' @param bins Number of histogram bins for `type = "mirror"`.
#' @return A ggplot object.
#' @export
#' @examples
#' \donttest{
#' cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
#' w <- mi_weight(cc, treated ~ age + sex + bmi + stage)
#' mi_plot_dist(w, type = "ecdf")
#' mi_plot_dist(w, covariates = "age", type = "qq")
#' mi_plot_dist(w, covariates = "bmi", type = "mirror")
#' }
mi_plot_dist <- function(x, covariates = NULL, type = c("ecdf", "qq", "mirror"),
                         bins = 30) {
  type <- rlang::arg_match(type)
  rlang::check_installed("ggplot2", reason = "to plot distributions.")
  check_count(bins, "bins", min = 2L)
  pp <- dist_parts(x, covariates, "mi_plot_dist")
  d1 <- pp$data(1L)
  cont <- pp$covariates[vapply(pp$covariates, function(v) {
    is.numeric(d1[[v]]) && length(unique(d1[[v]])) > 2L
  }, logical(1))]
  if (!length(cont)) {
    cli::cli_abort(c("No continuous covariates to plot.",
                     "i" = "Use {.fn mi_dist_balance} or {.fn mi_balance} for categorical ones."))
  }
  after <- if (pp$info$type == "matching") "After matching" else "After weighting"
  stages <- c("Before", after)
  lev <- c(pp$info$control, pp$info$treated)
  lev <- if (length(lev) == 2L) as.character(lev) else c("0", "1")
  datas <- lapply(seq_len(pp$m), pp$data)
  long <- do.call(rbind, lapply(cont, function(v) {
    do.call(rbind, lapply(stages, function(st) {
      parts <- lapply(datas, function(d) {
        tr <- treated_flag(d, pp$info)
        w <- if (st == "Before") rep(1, nrow(d)) else d$weights
        list(x = d[[v]], tr = tr, w = w)
      })
      dist_long(parts, v, st, type, bins, range(unlist(lapply(parts, `[[`, "x")), na.rm = TRUE))
    }))
  }))
  long$stage <- factor(long$stage, levels = stages)
  long$covariate <- factor(long$covariate, levels = cont)
  sub <- paste0(ps_plot_subtitle(pp$info, pp$m, "pooled"))
  if (type == "qq") {
    p <- ggplot2::ggplot(long, ggplot2::aes(x = .data$control, y = .data$treated)) +
      ggplot2::geom_abline(slope = 1, intercept = 0, colour = "grey50", linetype = 2) +
      ggplot2::geom_point(size = 0.8) +
      ggplot2::facet_wrap(ggplot2::vars(.data$covariate, .data$stage), scales = "free",
                          ncol = 2) +
      ggplot2::labs(x = paste("Control quantiles", paste0("(", lev[1], ")")),
                    y = paste("Treated quantiles", paste0("(", lev[2], ")")),
                    subtitle = sub)
  } else if (type == "ecdf") {
    long$arm <- factor(ifelse(long$arm == 1L, lev[2], lev[1]), levels = lev)
    p <- ggplot2::ggplot(long, ggplot2::aes(x = .data$value, y = .data$ecdf,
                                            colour = .data$arm)) +
      ggplot2::geom_step() +
      ggplot2::facet_wrap(ggplot2::vars(.data$covariate, .data$stage), scales = "free_x",
                          ncol = 2) +
      ggplot2::labs(x = NULL, y = "Cumulative proportion", colour = pp$info$treatment,
                    subtitle = sub)
  } else {
    long$arm <- factor(ifelse(long$arm == 1L, lev[2], lev[1]), levels = lev)
    long$y <- ifelse(long$arm == lev[2], long$count, -long$count)
    long$xmin <- long$mid - long$width / 2
    long$xmax <- long$mid + long$width / 2
    p <- ggplot2::ggplot(long, ggplot2::aes(xmin = .data$xmin, xmax = .data$xmax,
                                            ymin = 0, ymax = .data$y, fill = .data$arm)) +
      ggplot2::geom_rect(alpha = 0.7) +
      ggplot2::geom_hline(yintercept = 0, colour = "grey40") +
      ggplot2::scale_y_continuous(labels = abs) +
      ggplot2::facet_wrap(ggplot2::vars(.data$covariate, .data$stage), scales = "free",
                          ncol = 2) +
      ggplot2::labs(x = NULL, fill = pp$info$treatment, subtitle = sub,
                    y = paste0("Weighted count (", lev[2], " above, ", lev[1], " below)"))
  }
  p + ggplot2::theme_minimal()
}

# Long data of one covariate and stage, averaged over imputations.
dist_long <- function(parts, v, st, type, bins, rng) {
  if (type == "qq") {
    probs <- seq(0.01, 0.99, by = 0.01)
    q <- function(a) rowMeans(vapply(parts, function(p) {
      sel <- p$tr == a
      weighted_quantile(p$x[sel], p$w[sel], probs)
    }, numeric(length(probs))))
    return(data.frame(covariate = v, stage = st, p = probs, treated = q(1L),
                      control = q(0L), stringsAsFactors = FALSE))
  }
  if (type == "ecdf") {
    grid <- sort(unique(unlist(lapply(parts, `[[`, "x"))))
    if (length(grid) > 400L) grid <- unique(stats::quantile(grid, seq(0, 1, length.out = 400), names = FALSE))
    one <- function(a) rowMeans(vapply(parts, function(p) {
      sel <- p$tr == a & p$w > 0 & !is.na(p$x)
      xs <- p$x[sel]
      ws <- p$w[sel]
      o <- order(xs)
      cw <- cumsum(ws[o]) / sum(ws)
      idx <- findInterval(grid, xs[o])
      c(0, cw)[idx + 1L]
    }, numeric(length(grid))))
    return(rbind(
      data.frame(covariate = v, stage = st, arm = 1L, value = grid, ecdf = one(1L)),
      data.frame(covariate = v, stage = st, arm = 0L, value = grid, ecdf = one(0L))
    ))
  }
  br <- seq(rng[1], rng[2], length.out = bins + 1L)
  cnt <- function(a) rowMeans(vapply(parts, function(p) {
    sel <- p$tr == a & !is.na(p$x)
    k <- findInterval(p$x[sel], br, rightmost.closed = TRUE, all.inside = TRUE)
    s <- tapply(p$w[sel], factor(k, levels = seq_len(bins)), sum)
    s[is.na(s)] <- 0
    as.numeric(s)
  }, numeric(bins)))
  mid <- (br[-1] + br[-length(br)]) / 2
  rbind(
    data.frame(covariate = v, stage = st, arm = 1L, mid = mid, count = cnt(1L),
               width = diff(br)[1]),
    data.frame(covariate = v, stage = st, arm = 0L, mid = mid, count = cnt(0L),
               width = diff(br)[1])
  )
}

# Weighted area under the ROC curve: the weighted probability that a
# treated patient has a higher score than a control (ties count 1/2).
weighted_auc <- function(score, treat, w) {
  keep <- w > 0
  score <- score[keep]
  treat <- treat[keep]
  w <- w[keep]
  w1 <- w[treat == 1L]
  s1 <- score[treat == 1L]
  w0 <- w[treat == 0L]
  s0 <- score[treat == 0L]
  o <- order(s0)
  s0 <- s0[o]
  cw0 <- c(0, cumsum(w0[o]))
  below <- cw0[findInterval(s1, s0, left.open = TRUE) + 1L]
  at_or_below <- cw0[findInterval(s1, s0) + 1L]
  tied <- at_or_below - below
  sum(w1 * (below + tied / 2)) / (sum(w1) * sum(w0))
}

# Weighted ROC curve: true and false positive rates over thresholds.
weighted_roc <- function(score, treat, w, fpr = seq(0, 1, by = 0.01)) {
  keep <- w > 0
  score <- score[keep]
  treat <- treat[keep]
  w <- w[keep]
  th <- sort(unique(score), decreasing = TRUE)
  tp <- vapply(th, function(t) sum(w[treat == 1L & score >= t]), numeric(1)) / sum(w[treat == 1L])
  fp <- vapply(th, function(t) sum(w[treat == 0L & score >= t]), numeric(1)) / sum(w[treat == 0L])
  tp <- c(0, tp)
  fp <- c(0, fp)
  # highest TPR reached at each false positive rate (step interpolation)
  vapply(fpr, function(f) max(tp[fp <= f + 1e-12]), numeric(1))
}

ps_parts <- function(x) {
  check_causal(x)
  check_binary_design(x, "mi_overlap")
  info <- causal_info(x)
  m <- n_imputations(x)
  lapply(seq_len(m), function(i) {
    d <- ps_plot_data(x, i, info, causal = FALSE)
    treated <- as.integer(as.character(d$group) == max(as.character(d$group)))
    tw <- treat_weights(x, i)
    list(ps = d$ps, treated = treated, weights = tw$weights)
  })
}

#' ROC curves of the propensity score before and after adjustment
#'
#' Plots the receiver operating characteristic curve of the propensity score
#' for telling the treated from the controls: unweighted (how well the
#' covariates predict treatment) and weighted by the matching or weighting
#' weights (after adjustment the arms should be hard to tell apart, a
#' curve near the diagonal and a weighted c-statistic near 0.5). The
#' c-statistics are those of [mi_overlap()]. On imputed data the curves are
#' averaged over imputations at each false positive rate.
#'
#' @param x A result of [mi_match()] or [mi_weight()] with a binary
#'   treatment.
#' @return A ggplot object.
#' @export
#' @examples
#' \donttest{
#' cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
#' mi_roc_plot(mi_weight(cc, treated ~ age + sex + bmi + stage))
#' }
mi_roc_plot <- function(x) {
  rlang::check_installed("ggplot2", reason = "to plot ROC curves.")
  per <- ps_parts(x)
  info <- causal_info(x)
  fpr <- seq(0, 1, by = 0.01)
  curve <- function(weighted) rowMeans(vapply(per, function(p) {
    weighted_roc(p$ps, p$treated, if (weighted) p$weights else rep(1, length(p$ps)), fpr)
  }, numeric(length(fpr))))
  auc <- function(weighted) mean(vapply(per, function(p) {
    weighted_auc(p$ps, p$treated, if (weighted) p$weights else rep(1, length(p$ps)))
  }, numeric(1)))
  after <- if (info$type == "matching") "After matching" else "After weighting"
  lab <- c(sprintf("Before (c = %.3f)", auc(FALSE)), sprintf("%s (c = %.3f)", after, auc(TRUE)))
  d <- rbind(data.frame(fpr = fpr, tpr = curve(FALSE), stage = lab[1]),
             data.frame(fpr = fpr, tpr = curve(TRUE), stage = lab[2]))
  d$stage <- factor(d$stage, levels = lab)
  ggplot2::ggplot(d, ggplot2::aes(x = .data$fpr, y = .data$tpr, colour = .data$stage)) +
    ggplot2::geom_abline(slope = 1, intercept = 0, colour = "grey60", linetype = 2) +
    ggplot2::geom_step() +
    ggplot2::coord_equal() +
    ggplot2::labs(x = "False positive rate (controls)", y = "True positive rate (treated)",
                  colour = NULL, subtitle = ps_plot_subtitle(info, length(per), "pooled")) +
    ggplot2::theme_minimal()
}

#' Calibration of the propensity score
#'
#' `mi_ps_calibration()` groups patients by their propensity score (in
#' `bins` groups of equal size) and compares the mean predicted probability
#' of treatment with the observed proportion treated in each group. A
#' well-calibrated model has points on the diagonal; a model that is
#' miscalibrated (for example a machine-learning model, or a logistic
#' model missing a non-linear term) gives weights that do not balance the
#' arms. On imputed data the groups are formed in each imputation and the
#' results averaged. The calibration intercept and slope are those of a
#' logistic regression of treatment on the logit of the propensity score
#' (ideal values 0 and 1), averaged over imputations.
#'
#' @param x A result of [mi_match()] or [mi_weight()] with a binary
#'   treatment.
#' @param bins Number of groups.
#' @return An object of class `"mi_ps_calibration"`: a list with `bins`
#'   (one row per group: `bin`, `n`, `predicted`, `observed`, `conf.low`,
#'   `conf.high`, a Wilson interval from the average count) and
#'   `calibration` (`intercept`, `slope`). It has `print()` and `plot()`
#'   methods.
#' @export
#' @examples
#' cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
#' cal <- mi_ps_calibration(mi_weight(cc, treated ~ age + sex + bmi + stage))
#' cal
#' \donttest{
#' plot(cal)
#' }
mi_ps_calibration <- function(x, bins = 10L) {
  check_count(bins, "bins", min = 2L)
  per <- ps_parts(x)
  info <- causal_info(x)
  rows <- lapply(per, function(p) {
    br <- unique(stats::quantile(p$ps, seq(0, 1, length.out = bins + 1L), names = FALSE))
    g <- findInterval(p$ps, br, rightmost.closed = TRUE, all.inside = TRUE)
    g <- factor(g, levels = seq_len(bins))
    data.frame(bin = seq_len(bins),
               n = as.numeric(table(g)),
               predicted = as.numeric(tapply(p$ps, g, mean)),
               observed = as.numeric(tapply(p$treated, g, mean)))
  })
  b <- Reduce(`+`, lapply(rows, function(r) {
    r[is.na(r)] <- 0
    as.matrix(r)
  })) / length(rows)
  b <- as.data.frame(b)
  b <- b[b$n > 0, , drop = FALSE]
  z <- stats::qnorm(0.975)
  k <- b$observed * b$n
  ctr <- (k + z^2 / 2) / (b$n + z^2)
  half <- z * sqrt(b$n) / (b$n + z^2) * sqrt(b$observed * (1 - b$observed) + z^2 / (4 * b$n))
  b$conf.low <- pmax(0, ctr - half)
  b$conf.high <- pmin(1, ctr + half)
  cal <- rowMeans(vapply(per, function(p) {
    lp <- stats::qlogis(pmin(pmax(p$ps, 1e-6), 1 - 1e-6))
    slope <- unname(stats::coef(stats::glm(p$treated ~ lp, family = stats::binomial()))[2])
    int <- unname(stats::coef(stats::glm(p$treated ~ 1, offset = lp,
                                         family = stats::binomial()))[1])
    c(intercept = int, slope = slope)
  }, numeric(2)))
  rownames(b) <- NULL
  structure(list(bins = b, calibration = data.frame(intercept = cal[[1]], slope = cal[[2]]),
                 m = length(per), method = info$method),
            class = "mi_ps_calibration")
}

#' @export
print.mi_ps_calibration <- function(x, ...) {
  cli::cli_h1("Propensity score calibration")
  cal <- x$calibration
  cli::cli_bullets(c(
    "*" = "Calibration intercept {sprintf('%.3f', cal$intercept)} (ideal 0), slope \\
           {sprintf('%.3f', cal$slope)} (ideal 1){if (x$m > 1L) paste0(', averaged over ', x$m, ' imputations') else ''}."
  ))
  b <- x$bins
  b[] <- lapply(b, function(v) if (is.numeric(v)) signif(v, 3) else v)
  print(b, row.names = FALSE)
  invisible(x)
}

#' @export
plot.mi_ps_calibration <- function(x, ...) {
  rlang::check_installed("ggplot2", reason = "to plot calibration.")
  ggplot2::ggplot(x$bins, ggplot2::aes(x = .data$predicted, y = .data$observed)) +
    ggplot2::geom_abline(slope = 1, intercept = 0, colour = "grey60", linetype = 2) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = .data$conf.low, ymax = .data$conf.high),
                           width = 0.01, colour = "grey40") +
    ggplot2::geom_point(size = 2) +
    ggplot2::coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
    ggplot2::labs(x = "Mean predicted propensity score", y = "Observed proportion treated",
                  subtitle = sprintf("Calibration intercept %.2f, slope %.2f",
                                     x$calibration$intercept, x$calibration$slope)) +
    ggplot2::theme_minimal()
}

#' Bar chart of the effective sample size per arm
#'
#' Shows, for each arm, the number of patients before adjustment and the
#' effective sample size (Kish) after matching or weighting, from
#' [mi_ess()]. On imputed data the bars are the means over imputations and
#' the lines the range over imputations.
#'
#' @param x A result of [mi_match()] or [mi_weight()].
#' @return A ggplot object.
#' @export
#' @examples
#' \donttest{
#' cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
#' mi_ess_plot(mi_weight(cc, treated ~ age + sex + bmi + stage))
#' }
mi_ess_plot <- function(x) {
  rlang::check_installed("ggplot2", reason = "to plot effective sample sizes.")
  e <- mi_ess(x)
  per <- e[e$imputation != "mean", , drop = FALSE]
  info <- causal_info(x)
  arms <- sort(unique(per$arm))
  lab <- function(a) {
    if (!isTRUE(info$multi) && length(arms) == 2L && length(c(info$control, info$treated)) == 2L) {
      c(info$control, info$treated)[match(a, arms)]
    } else {
      a
    }
  }
  s <- do.call(rbind, lapply(arms, function(a) {
    r <- per[per$arm == a, ]
    data.frame(arm = as.character(lab(a)),
               what = c("Patients", "Effective sample size"),
               value = c(mean(r$n), mean(r$ess)),
               lo = c(min(r$n), min(r$ess)), hi = c(max(r$n), max(r$ess)))
  }))
  s$what <- factor(s$what, levels = c("Patients", "Effective sample size"))
  ggplot2::ggplot(s, ggplot2::aes(x = .data$arm, y = .data$value, fill = .data$what)) +
    ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.8), width = 0.7) +
    ggplot2::geom_linerange(ggplot2::aes(ymin = .data$lo, ymax = .data$hi),
                            position = ggplot2::position_dodge(width = 0.8)) +
    ggplot2::geom_text(ggplot2::aes(label = round(.data$value)), vjust = -0.4,
                       position = ggplot2::position_dodge(width = 0.8), size = 3) +
    ggplot2::labs(x = info$treatment, y = NULL, fill = NULL,
                  subtitle = ps_plot_subtitle(info, n_imputations(x), "pooled")) +
    ggplot2::theme_minimal()
}
