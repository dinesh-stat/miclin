#' Covariate balance across imputations
#'
#' `mi_balance()` runs [cobalt::bal.tab()] on a matched or weighted object
#' and reports balance in each imputation and summarised across them.
#' Binary covariates are summarised by the standardized difference in
#' proportions by default (`binary = "std"`), so one threshold applies to
#' every covariate.
#'
#' `tbl_balance()` turns the result into a gtsummary table with one row per
#' covariate: the standardized mean difference (SMD) before and after
#' adjustment (averaged over imputations), the largest absolute SMD after
#' adjustment in any imputation, the variance ratio after adjustment and
#' whether the covariate is balanced (absolute SMD below the threshold in
#' every imputation).
#'
#' For a multi-arm treatment cobalt compares every pair of arms; each
#' covariate is summarised by its largest absolute SMD over the pairs and by
#' the variance ratio farthest from 1 in either direction (a ratio of 0.7 is
#' further from balance than 1.05), shown as it is, not inverted.
#'
#' [mi_love_plot()] draws a love plot.
#'
#' @param x A result of [mi_match()] or [mi_weight()]. `tbl_balance()` also
#'   accepts the result of `mi_balance()`.
#' @param stats Balance statistics, see [cobalt::bal.tab()].
#' @param thresholds Balance thresholds for the mean difference (`m`) and
#'   variance ratio (`v`).
#' @param un Also show balance before adjustment?
#' @param binary How to summarise binary covariates, `"std"` or `"raw"`.
#' @param ... Passed to [cobalt::bal.tab()].
#'
#' @return `mi_balance()`: the `bal.tab` object with the extra class
#'   `"mi_balance"`. `tbl_balance()`: a gtsummary object of class
#'   `c("tbl_balance", "gtsummary")`.
#' @export
#' @examples
#' \donttest{
#' imp <- mi_impute(miclin_cohort, treatment = "treated", time = "time",
#'                  event = "event", id = "id", m_rule = "fixed", m = 2,
#'                  seed = 1, check = FALSE)
#' w <- mi_weight(imp, treated ~ age + sex + bmi + stage + smoking + crp)
#' bal <- mi_balance(w)
#' tbl_balance(bal)
#' mi_love_plot(w)
#' }
mi_balance <- function(x, stats = c("mean.diffs", "variance.ratios", "ks.statistics"),
                       thresholds = c(m = 0.1, v = 2), un = TRUE,
                       binary = "std", ...) {
  check_causal(x)
  if (is_continuous_treatment(x)) {
    # treatment-covariate correlations; stored where the SMDs would be
    b <- cobalt::bal.tab(strip_mi_causal(x), stats = "correlations",
                         thresholds = c(r = 0.1), un = un, ...)
    b <- correlations_as_diffs(b)
    thresholds <- c(m = 0.1)
  } else {
    b <- cobalt::bal.tab(strip_mi_causal(x), stats = stats, thresholds = thresholds,
                         un = un, binary = binary, ...)
  }
  if (is_multi_arm(x)) b <- flatten_pair_balance(b)
  attr(b, "mi_causal_info") <- causal_info(x)
  attr(b, "mi_thresholds") <- thresholds
  class(b) <- unique(c("mi_balance", class(b)))
  b
}

# For a multi-arm treatment cobalt gives one balance table per pair of arms.
# Summarise each covariate by its largest absolute statistic over the pairs,
# in each imputation, and store the result where the binary-treatment code
# reads it (`Balance`, or `Imputation.Balance` and
# `Balance.Across.Imputations`). The pairwise tables stay in `Pair.Balance`.
# The worst value over pairs of arms: the largest absolute difference, or
# the variance ratio farthest from 1 in either direction (0.7 is further
# than 1.05), reported as it is.
pair_worst <- function(r, ratio = FALSE) {
  if (all(is.na(r))) return(NA_real_)
  if (ratio) r[which.max(pmax(r, 1 / r))] else max(r, na.rm = TRUE)
}

flatten_pair_balance <- function(b) {
  pairs <- b$Pair.Balance
  if (is.null(pairs)) return(b)
  imputed <- !is.null(pairs[[1]]$Imputation.Balance)
  m <- if (imputed) length(pairs[[1]]$Imputation.Balance) else 1L
  stat_cols <- c("Diff.Un", "Diff.Adj", "V.Ratio.Un", "V.Ratio.Adj", "KS.Un", "KS.Adj")
  worst <- function(i) {
    tabs <- lapply(pairs, function(p) if (imputed) p$Imputation.Balance[[i]]$Balance else p$Balance)
    base <- tabs[[1]]
    keep <- intersect(c("Type", stat_cols), names(base))
    out <- base[, keep, drop = FALSE]
    for (cl in intersect(stat_cols, names(base))) {
      vals <- vapply(tabs, function(t) base::abs(as.numeric(t[rownames(base), cl])),
                     numeric(nrow(base)))
      vals <- matrix(vals, nrow = nrow(base))
      out[[cl]] <- apply(vals, 1, pair_worst, ratio = startsWith(cl, "V.Ratio"))
    }
    out
  }
  tabs <- lapply(seq_len(m), worst)
  if (!imputed) {
    b$Balance <- tabs[[1]]
  } else {
    b$Imputation.Balance <- lapply(tabs, function(t) list(Balance = t))
    across <- tabs[[1]][, "Type", drop = FALSE]
    mat <- function(cl) {
      if (!cl %in% names(tabs[[1]])) return(NULL)
      matrix(vapply(tabs, function(t) t[[cl]], numeric(nrow(across))), nrow = nrow(across))
    }
    for (cl in c("Diff.Un", "Diff.Adj", "V.Ratio.Adj")) {
      v <- mat(cl)
      if (is.null(v)) next
      # The mean is taken per pair of arms over imputations first, and the
      # worst pair chosen from those means: a ratio of 0.70 in one
      # imputation and 1.40 in another (different pairs) is not 1.05.
      pm <- vapply(pairs, function(p) {
        vals <- vapply(p$Imputation.Balance, function(ib) {
          base::abs(as.numeric(ib$Balance[rownames(across), cl]))
        }, numeric(nrow(across)))
        rowMeans(matrix(vals, nrow = nrow(across)))
      }, numeric(nrow(across)))
      pm <- matrix(pm, nrow = nrow(across))
      across[[paste0("Mean.", cl)]] <- apply(pm, 1, pair_worst, ratio = startsWith(cl, "V.Ratio"))
      across[[paste0("Min.", cl)]] <- apply(v, 1, min)
      across[[paste0("Max.", cl)]] <- apply(v, 1, max)
    }
    b$Balance.Across.Imputations <- across
  }
  attr(b, "mi_pairwise_max") <- TRUE
  b
}

#' @rdname mi_balance
#' @param threshold Absolute SMD below which a covariate counts as balanced.
#'   Defaults to the `m` threshold used in `mi_balance()`, or 0.1.
#' @export
tbl_balance <- function(x, threshold = NULL, ...) {
  if (!inherits(x, "mi_balance")) x <- mi_balance(x, ...)
  threshold <- threshold %||% attr(x, "mi_thresholds")[["m"]] %||% 0.1
  multi <- !is.null(x$Balance.Across.Imputations)
  bal <- if (multi) x$Balance.Across.Imputations else x$Balance
  bal <- bal[bal$Type != "Distance", , drop = FALSE]
  if (nrow(bal) == 0L) {
    cli::cli_abort("No covariates found in the balance table.")
  }
  col <- function(name) if (name %in% names(bal)) bal[[name]] else rep(NA_real_, nrow(bal))
  if (multi) {
    max_abs <- pmax(abs(col("Min.Diff.Adj")), abs(col("Max.Diff.Adj")))
    smd_un <- col("Mean.Diff.Un")
    smd_adj <- col("Mean.Diff.Adj")
    vr_adj <- col("Mean.V.Ratio.Adj")
  } else {
    max_abs <- abs(col("Diff.Adj"))
    smd_un <- col("Diff.Un")
    smd_adj <- col("Diff.Adj")
    vr_adj <- col("V.Ratio.Adj")
  }
  body <- data.frame(
    variable = rownames(bal),
    label = rownames(bal),
    smd_un = smd_un,
    smd_adj = smd_adj,
    smd_max = max_abs,
    vr_adj = vr_adj,
    balanced = ifelse(max_abs < threshold, "Yes", "No"),
    stringsAsFactors = FALSE
  )
  body <- dplyr::as_tibble(body)
  info <- attr(x, "mi_causal_info")
  m <- info$m %||% length(x$Imputation.Balance) %||% 1L

  tbl <- gtsummary::as_gtsummary(body)
  tbl <- gtsummary::modify_column_hide(tbl, "variable")
  corr <- identical(attr(x, "mi_statistic"), "correlation")
  stat <- if (corr) "r" else "SMD"
  tbl <- gtsummary::modify_header(
    tbl,
    label = "**Covariate**",
    smd_un = paste0("**", if (corr) "Correlation" else "SMD", " before**"),
    smd_adj = paste0("**", if (corr) "Correlation" else "SMD", " after**"),
    smd_max = paste0("**Max |", stat, "| after**"),
    vr_adj = "**Variance ratio after**",
    balanced = "**Balanced**"
  )
  num <- gtsummary::label_style_number(digits = 3)
  tbl <- gtsummary::modify_fmt_fun(tbl, smd_un = num, smd_adj = num,
                                   smd_max = num,
                                   vr_adj = gtsummary::label_style_number(digits = 2))
  if (multi) {
    tbl <- gtsummary::modify_footnote_header(
      tbl, footnote = paste0("Mean over m = ", m, " imputations"),
      columns = c("smd_un", "smd_adj", "vr_adj")
    )
    tbl <- gtsummary::modify_footnote_header(
      tbl, footnote = "Largest absolute value in any imputation",
      columns = "smd_max"
    )
    tbl <- gtsummary::modify_footnote_header(
      tbl, footnote = paste0("|", stat, "| < ", threshold, " in every imputation"),
      columns = "balanced"
    )
  } else {
    tbl <- gtsummary::modify_column_hide(tbl, "smd_max")
    tbl <- gtsummary::modify_footnote_header(
      tbl, footnote = paste0("|", stat, "| < ", threshold), columns = "balanced"
    )
  }
  if (all(is.na(body$vr_adj))) tbl <- gtsummary::modify_column_hide(tbl, "vr_adj")
  if (all(is.na(body$smd_un))) tbl <- gtsummary::modify_column_hide(tbl, "smd_un")
  design <- if (!is.null(info)) paste0(info$type, " (", info$estimand, ")") else "adjustment"
  tbl <- gtsummary::modify_source_note(
    tbl, if (corr) paste0("r = weighted correlation between the treatment and the covariate. ",
                          "Balance after weighting for a continuous treatment.") else
      paste0("SMD = standardized mean difference; binary covariates use the ",
                "standardized difference in proportions. Balance after ", design, ".",
                if (isTRUE(attr(x, "mi_pairwise_max")))
                  " Multi-arm treatment: each SMD is the largest absolute value over all pairs of arms, and each variance ratio the one farthest from 1 (above or below) over the pairs." else "")
  )
  class(tbl) <- c("tbl_balance", "gtsummary")
  tbl
}

#' Love plot of covariate balance across imputations
#'
#' `mi_love_plot()` plots the standardized mean difference (SMD) of each
#' covariate before and after matching or weighting. For imputed data the
#' point is the median over the imputations and the bar runs from the
#' smallest to the largest value, so the spread due to imputation is visible;
#' for complete data there is one value per covariate. A dashed line marks
#' the balance threshold. `autoplot()` on an [mi_balance()] result draws the
#' same plot.
#'
#' Binary covariates use the standardized difference in proportions (as in
#' [mi_balance()]). For other statistics or layouts, use
#' [cobalt::love.plot()] on the object directly.
#'
#' @param x A result of [mi_match()], [mi_weight()] or [mi_balance()].
#'   For `autoplot()`, an `mi_balance` object.
#' @param object An `mi_balance` object.
#' @param threshold Balance threshold drawn as a dashed line; `NULL` for none.
#' @param abs Plot absolute SMDs?
#' @param order Order of the covariates: by the unadjusted SMD (largest at
#'   the top), by the adjusted SMD, or alphabetical.
#' @param ... Passed to [mi_balance()] when `x` is not already a balance.
#' @return A ggplot.
#' @export
#' @examples
#' cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
#' w <- mi_weight(cc, treated ~ age + sex + diabetes + stage)
#' if (requireNamespace("ggplot2", quietly = TRUE)) mi_love_plot(w)
mi_love_plot <- function(x, threshold = 0.1, abs = TRUE,
                         order = c("unadjusted", "adjusted", "alphabetical"), ...) {
  order <- rlang::arg_match(order)
  rlang::check_installed("ggplot2", reason = "to draw a love plot.")
  if (!inherits(x, "mi_balance")) {
    check_causal(x)
    x <- mi_balance(x, stats = "mean.diffs", ...)
  }
  d <- balance_long(x, abs = abs)
  key <- switch(order,
                unadjusted = d$smd_median[d$sample == "Unadjusted"],
                adjusted = d$smd_median[d$sample == "Adjusted"],
                alphabetical = NULL)
  vars <- d$variable[d$sample == "Unadjusted"]
  levs <- if (is.null(key)) rev(sort(vars)) else vars[order(base::abs(key))]
  d$variable <- factor(d$variable, levels = levs)
  m <- length(balance_tables(x))
  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$smd_median, y = .data$variable,
                                       colour = .data$sample))
  if (m > 1L) {
    p <- p + ggplot2::geom_linerange(
      ggplot2::aes(xmin = .data$smd_min, xmax = .data$smd_max),
      position = ggplot2::position_dodge(width = 0.5), na.rm = TRUE
    )
  }
  if (!is.null(threshold)) {
    lines <- if (abs) threshold else c(-threshold, threshold)
    p <- p + ggplot2::geom_vline(xintercept = lines, linetype = "dashed",
                                 colour = "grey40")
  }
  p + ggplot2::geom_vline(xintercept = 0, colour = "grey70") +
    ggplot2::geom_point(position = ggplot2::position_dodge(width = 0.5),
                        size = 2, na.rm = TRUE) +
    ggplot2::scale_colour_manual(values = c(Unadjusted = "#D55E00", Adjusted = "#0072B2")) +
    ggplot2::labs(
      x = if (identical(attr(x, "mi_statistic"), "correlation")) {
      if (abs) "Absolute treatment-covariate correlation" else "Treatment-covariate correlation"
    } else if (abs) "Absolute standardized mean difference" else "Standardized mean difference",
      y = NULL, colour = NULL,
      caption = if (m > 1L) paste0("Median (point) and range (bar) over m = ", m, " imputations") else NULL
    ) +
    ggplot2::theme_minimal() +
    ggplot2::theme(legend.position = "top")
}

#' @rdname mi_love_plot
#' @exportS3Method ggplot2::autoplot
autoplot.mi_balance <- function(object, ...) {
  mi_love_plot(object, ...)
}

strip_mi_causal <- function(x) {
  class(x) <- setdiff(class(x), "mi_causal")
  x
}

# For a continuous treatment cobalt reports weighted treatment-covariate
# correlations (Corr.Un, Corr.Adj and their summaries over imputations).
# They are copied to the Diff.* columns that tbl_balance(), mi_love_plot()
# and mi_report() read, and the balance is marked as correlations.
correlations_as_diffs <- function(b) {
  ren <- function(t) {
    if (is.null(t)) return(t)
    cc <- grep("Corr\\.", names(t), value = TRUE)
    for (cl in cc) t[[sub("Corr.", "Diff.", cl, fixed = TRUE)]] <- t[[cl]]
    t
  }
  b$Balance <- ren(b$Balance)
  b$Balance.Across.Imputations <- ren(b$Balance.Across.Imputations)
  if (!is.null(b$Imputation.Balance)) {
    b$Imputation.Balance <- lapply(b$Imputation.Balance, function(ib) {
      ib$Balance <- ren(ib$Balance)
      ib
    })
  }
  attr(b, "mi_statistic") <- "correlation"
  b
}
