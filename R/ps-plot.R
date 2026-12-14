#' Plot propensity score overlap
#'
#' `mi_ps_plot()` shows the distribution of the propensity score in each
#' treatment group, before adjustment (unweighted) and after matching or
#' weighting (weighted by the matching or weighting weights). Good overlap
#' and similar weighted distributions are a check that the adjusted groups
#' are comparable.
#'
#' For imputed data, `imputations = "pooled"` stacks all imputations, with
#' each patient's weight divided by `m` so that the total weight is the
#' number of patients; `imputations = "facet"` draws one row of panels per
#' imputation (at most the first 6).
#'
#' For the ATT the treated group is the target population: weighting or
#' matching moves the control distribution towards the treated one, which
#' itself stays unchanged. For the ATE both groups move towards the whole
#' sample, and for overlap weights (ATO) both towards the region of overlap.
#'
#' The propensity score is taken from the object (`ps` for weighting,
#' `distance` for matching). Methods that do not estimate one, such as
#' entropy balancing, get a logistic regression propensity score from the
#' same formula, for display only.
#'
#' @param x A result of [mi_weight()] or [mi_match()] (imputed or complete
#'   data). Alternatively a data frame or `mids` object together with
#'   `formula`, to show the overlap before any adjustment.
#' @param type `"density"` (overlaid weighted densities), `"mirror"`
#'   (back-to-back histograms, treated above and control below the axis) or
#'   `"histogram"` (overlaid histograms).
#' @param which Show the distributions `"both"` before and after adjustment,
#'   only `"unadjusted"` or only `"adjusted"`.
#' @param imputations For imputed data: `"pooled"` or `"facet"`.
#' @param restrict If the weights were restricted to a propensity score
#'   range (`restrict` in [mi_weight()]), shade the excluded regions and
#'   draw dashed lines at the bounds.
#' @param bins Number of histogram bins.
#' @param formula For a data frame or `mids` object: `treatment ~
#'   covariates` for a logistic propensity score model.
#' @param ... Not used.
#' @return A ggplot object; add layers or themes as usual.
#' @export
#' @examples
#' cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
#' w <- mi_weight(cc, treated ~ age + sex + diabetes + stage)
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   mi_ps_plot(w)
#'   mi_ps_plot(w, type = "mirror")
#'   mi_ps_plot(cc, formula = treated ~ age + sex + diabetes + stage)
#' }
mi_ps_plot <- function(x, type = c("density", "mirror", "histogram"),
                       which = c("both", "unadjusted", "adjusted"),
                       imputations = c("pooled", "facet"),
                       restrict = TRUE, bins = 30, formula = NULL, ...) {
  type <- rlang::arg_match(type)
  which <- rlang::arg_match(which)
  imputations <- rlang::arg_match(imputations)
  rlang::check_installed("ggplot2", reason = "to plot propensity scores.")
  if (!is.numeric(bins) || length(bins) != 1L || bins < 2) {
    cli::cli_abort("{.arg bins} must be a single number of at least 2.")
  }

  causal <- is_causal(x)
  if (causal) check_binary_design(x, "mi_ps_plot")
  if (!causal) {
    if (!is.data.frame(x) && !mice::is.mids(x)) {
      cli::cli_abort(
        "{.arg x} must come from {.fn mi_match} or {.fn mi_weight}, or be a data frame or {.cls mids} object."
      )
    }
    if (is.null(formula)) {
      cli::cli_abort("Give {.arg formula} to estimate the propensity score.")
    }
    obs <- if (mice::is.mids(x)) x$data else x
    check_treatment(obs, formula)
    if (which == "adjusted") {
      cli::cli_abort("{.arg x} has no adjustment; use {.code which = \"unadjusted\"}.")
    }
    which <- "unadjusted"
    info <- list(formula = formula, treatment = all.vars(formula[[2]]),
                 type = "none", estimand = NA_character_, method = NA_character_)
  } else {
    info <- causal_info(x)
  }

  m <- n_imputations(x)
  shown <- seq_len(m)
  if (imputations == "facet" && m > 6L) {
    cli::cli_inform("Showing the first 6 of {m} imputations.")
    shown <- 1:6
  }
  parts <- lapply(shown, function(i) ps_plot_data(x, i, info, causal))
  d <- do.call(rbind, parts)
  bounds <- do.call(rbind, lapply(seq_along(parts), function(k) attr(parts[[k]], "bounds")))
  if (imputations == "pooled") {
    d$w <- d$w / length(shown)
    d$imputation <- "Pooled"
    if (!is.null(bounds)) {
      bounds <- data.frame(imputation = "Pooled", lo = mean(bounds$lo),
                           hi = mean(bounds$hi))
    }
  }

  adjusted <- if (info$type == "matching") "After matching" else "After weighting"
  keep <- switch(which, both = c("Before", adjusted), unadjusted = "Before",
                 adjusted = adjusted)
  d <- d[d$stage %in% keep, , drop = FALSE]
  d$stage <- factor(d$stage, levels = keep)
  d$imputation <- factor(d$imputation, levels = unique(d$imputation))

  p <- ps_plot_layers(d, type, bins)
  if (isTRUE(restrict) && !is.null(bounds) && adjusted %in% keep) {
    bounds$stage <- factor(adjusted, levels = keep)
    bounds$imputation <- factor(bounds$imputation, levels = levels(d$imputation))
    p <- p +
      ggplot2::geom_rect(
        data = bounds, inherit.aes = FALSE, fill = "grey50", alpha = 0.15,
        ggplot2::aes(xmin = -Inf, xmax = .data$lo, ymin = -Inf, ymax = Inf)
      ) +
      ggplot2::geom_rect(
        data = bounds, inherit.aes = FALSE, fill = "grey50", alpha = 0.15,
        ggplot2::aes(xmin = .data$hi, xmax = Inf, ymin = -Inf, ymax = Inf)
      ) +
      ggplot2::geom_vline(data = bounds, ggplot2::aes(xintercept = .data$lo),
                          linetype = "dashed") +
      ggplot2::geom_vline(data = bounds, ggplot2::aes(xintercept = .data$hi),
                          linetype = "dashed")
  }
  facet <- if (imputations == "facet" && length(shown) > 1L) {
    ggplot2::facet_grid(rows = ggplot2::vars(.data$imputation),
                        cols = ggplot2::vars(.data$stage))
  } else {
    ggplot2::facet_wrap(ggplot2::vars(.data$stage))
  }
  labels <- list(x = "Propensity score", subtitle = ps_plot_subtitle(info, m, imputations),
                 fill = info$treatment)
  if (type != "mirror") labels$colour <- info$treatment
  p + facet + do.call(ggplot2::labs, labels) + ggplot2::theme_minimal()
}

# Long data for one imputation: ps, group, weight w, stage, imputation.
ps_plot_data <- function(x, i, info, causal) {
  model <- if (is_mi_causal(x)) x$models[[i]] else if (causal) x else NULL
  d <- causal_data(x, i, all = TRUE)
  ps <- if (is.null(model)) NULL else if (inherits(model, "matchit")) model$distance else model$ps
  if (is.null(ps) || length(ps) != nrow(d) || any(ps < 0 | ps > 1, na.rm = TRUE)) {
    fit <- stats::glm(info$formula, family = stats::binomial(), data = d)
    ps <- unname(stats::fitted(fit))
  }
  group <- factor(d[[info$treatment]])
  before <- data.frame(ps = unname(ps), group = group, w = 1, stage = "Before",
                       imputation = paste("Imputation", i), stringsAsFactors = FALSE)
  out <- before
  if (causal) {
    after <- before
    after$w <- d$weights
    after$stage <- if (info$type == "matching") "After matching" else "After weighting"
    out <- rbind(before, after[after$w > 0, , drop = FALSE])
  }
  rb <- if (is.null(model)) NULL else attr(model, "mi_restrict")
  if (!is.null(rb)) {
    attr(out, "bounds") <- data.frame(imputation = paste("Imputation", i),
                                      lo = rb$bounds[1], hi = rb$bounds[2])
  }
  out
}

ps_plot_layers <- function(d, type, bins) {
  base <- ggplot2::ggplot(d, ggplot2::aes(x = .data$ps, weight = .data$w,
                                          colour = .data$group, fill = .data$group))
  if (type == "density") {
    return(base + ggplot2::geom_density(alpha = 0.3, bounds = c(0, 1)) +
             ggplot2::labs(y = "Density"))
  }
  if (type == "histogram") {
    return(base + ggplot2::geom_histogram(alpha = 0.4, bins = bins,
                                          position = "identity", boundary = 0) +
             ggplot2::labs(y = "Weighted count"))
  }
  lev <- levels(d$group)
  top <- d[d$group == lev[length(lev)], , drop = FALSE]
  bottom <- d[d$group != lev[length(lev)], , drop = FALSE]
  ggplot2::ggplot(mapping = ggplot2::aes(x = .data$ps, weight = .data$w,
                                         fill = .data$group)) +
    ggplot2::geom_histogram(data = top, ggplot2::aes(y = ggplot2::after_stat(count)),
                            bins = bins, boundary = 0, alpha = 0.7) +
    ggplot2::geom_histogram(data = bottom, ggplot2::aes(y = -ggplot2::after_stat(count)),
                            bins = bins, boundary = 0, alpha = 0.7) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey40") +
    ggplot2::scale_y_continuous(labels = abs) +
    ggplot2::labs(y = paste0("Weighted count (", lev[length(lev)], " above, ",
                             paste(lev[-length(lev)], collapse = ", "), " below)"))
}

ps_plot_subtitle <- function(info, m, imputations) {
  how <- switch(info$type,
                matching = paste0("Matching (", info$method, "), estimand ", info$estimand),
                weighting = paste0("Weighting (", info$method, "), estimand ", info$estimand),
                "Before adjustment")
  if (m > 1L) {
    how <- paste0(how, "; ", if (imputations == "pooled") "pooled over" else "per imputation,",
                  " m = ", m, " imputations")
  }
  how
}
