#' Recommend a weighting or matching method
#'
#' `ps_recommend()` tries several propensity score weighting and/or matching
#' methods, measures the covariate balance each achieves (with cobalt) and
#' the effective sample size it keeps, and ranks them. The recommended
#' method has the best balance among the methods that keep at least
#' `min_ess` of the reference sample size. The effective sample size (ESS)
#' is Kish's \eqn{(\sum w)^2 / \sum w^2} of the weighting or matching
#' weights, summed over the two arms, so weighting and matching are compared
#' on the same scale. The reference is the whole sample for the ATE, ATO and
#' ATM, and twice the target group (treated for the ATT, controls for the
#' ATC) for the ATT and ATC, so that a 1:1 match of every target patient
#' counts as 100%.
#'
#' On imputed data each method is run in every imputation (via
#' [mi_weight()] or [mi_match()], `approach = "within"`) and the balance
#' and sample size statistics are averaged.
#'
#' Methods whose packages are not installed are skipped: `"cbps"` needs
#' 'CBPS', `"energy"` needs 'osqp', `"gbm"` needs 'gbm', and the `"optimal"`
#' and `"full"` matching methods need 'optmatch'.
#'
#' @param data A data frame, or a `mids`/`mi_mids` object.
#' @param formula `treatment ~ covariates`.
#' @param estimand Target estimand, such as `"ATE"` or `"ATT"`. Defaults to
#'   `"ATE"` for weighting only and `"ATT"` when matching is included.
#' @param type `"weighting"`, `"matching"` or `"both"`.
#' @param methods Methods to try. Defaults to `c("glm", "cbps", "ebal",
#'   "energy")` for weighting and `c("nearest", "optimal", "full")` for
#'   matching.
#' @param criterion How to rank balance: the largest absolute SMD
#'   (`"max_smd"`, the default), the mean absolute SMD (`"mean_smd"`) or the
#'   largest Kolmogorov-Smirnov statistic (`"max_ks"`).
#' @param min_ess Smallest acceptable share of the sample kept, as a
#'   proportion of the number of patients.
#' @param threshold Absolute SMD below which a covariate counts as balanced.
#' @param treated_level The value of the treatment that marks the treated
#'   arm; see [mi_match()].
#' @param ... Passed to the weighting or matching functions.
#'
#' @return An object of class `"ps_recommendation"`: a data frame with one
#'   row per method (`type`, `method`, `max_smd`, `mean_smd`, `max_ks`,
#'   `n_unbalanced`, `ess`, `ess_share`, `ok`, `rank`, `error`), and
#'   attributes `recommended` and `reason`. `tbl_ps_recommend()` turns it
#'   into a gtsummary table.
#' @export
#' @examples
#' cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
#' rec <- ps_recommend(cc, treated ~ age + sex + diabetes + stage,
#'                     methods = c("glm", "ebal"))
#' rec
#' tbl_ps_recommend(rec)
ps_recommend <- function(data, formula, estimand = NULL,
                         type = c("weighting", "matching", "both"),
                         methods = NULL,
                         criterion = c("max_smd", "mean_smd", "max_ks"),
                         min_ess = 0.5, threshold = 0.1,
                         treated_level = NULL, ...) {
  type <- rlang::arg_match(type)
  criterion <- rlang::arg_match(criterion)
  if (!is.data.frame(data) && !mice::is.mids(data)) {
    cli::cli_abort("{.arg data} must be a data frame or a {.cls mids} object.")
  }
  data <- code_treatment(data, formula, treated_level)$data
  obs <- if (mice::is.mids(data)) data$data else data
  estimand <- estimand %||% if (type == "weighting") "ATE" else "ATT"
  n <- nrow(obs)
  tr <- obs[[all.vars(formula[[2]])]]
  lv <- sort(unique(tr))
  n_ref <- switch(toupper(estimand),
                  ATT = 2 * sum(tr == lv[2]),
                  ATC = 2 * sum(tr == lv[1]),
                  n)

  wanted <- methods
  cand <- list()
  if (type %in% c("weighting", "both")) {
    w <- wanted %||% c("glm", "cbps", "ebal", "energy")
    w <- intersect(w, c("glm", "cbps", "ebal", "energy", "gbm", "ipt", "npcbps", "bart", "super"))
    cand <- c(cand, lapply(w, function(m) list(type = "weighting", method = m)))
  }
  if (type %in% c("matching", "both")) {
    mm <- wanted %||% c("nearest", "optimal", "full")
    mm <- intersect(mm, c("nearest", "optimal", "full", "genetic", "cem", "quick"))
    cand <- c(cand, lapply(mm, function(m) list(type = "matching", method = m)))
  }
  if (length(cand) == 0L) {
    cli::cli_abort("No known methods in {.arg methods}.")
  }
  needs <- c(cbps = "CBPS", energy = "osqp", gbm = "gbm", optimal = "optmatch",
             full = "optmatch", genetic = "rgenoud", bart = "dbarts",
             super = "SuperLearner", npcbps = "CBPS")

  rows <- lapply(cand, function(cd) {
    pkg <- needs[cd$method]
    if (!is.na(pkg) && !requireNamespace(pkg, quietly = TRUE)) {
      return(candidate_row(cd, error = paste("package", pkg, "not installed")))
    }
    obj <- tryCatch(
      suppressWarnings(if (cd$type == "weighting") {
        mi_weight(data, formula, method = cd$method, estimand = estimand, ...)
      } else {
        mi_match(data, formula, method = cd$method, estimand = estimand, ...)
      }),
      error = function(e) conditionMessage(e)
    )
    if (is.character(obj)) return(candidate_row(cd, error = obj))
    candidate_stats(cd, obj, threshold)
  })
  out <- do.call(rbind, rows)
  out$ess_share <- pmin(out$ess / n_ref, 1)
  out$ok <- is.na(out$error) & out$ess_share >= min_ess
  crit <- out[[criterion]]
  ord <- order(!out$ok, is.na(crit), crit, -out$ess_share)
  out <- out[ord, , drop = FALSE]
  out$rank <- seq_len(nrow(out))
  rownames(out) <- NULL

  best <- out[out$ok, , drop = FALSE]
  if (nrow(best) == 0L) {
    rec <- NA_character_
    reason <- paste0("No method kept at least ", fmt_pct(min_ess, 0),
                     " of the sample; consider a different estimand, ",
                     "overlap weights (estimand = \"ATO\") or restriction.")
  } else {
    b <- best[1, ]
    rec <- paste(b$type, b$method, sep = ": ")
    reason <- paste0(
      "Best balance (", criterion_label(criterion), " = ",
      formatC(b[[criterion]], format = "f", digits = 3), ") among methods keeping at least ",
      fmt_pct(min_ess, 0), " of the sample (", fmt_pct(b$ess_share, 0), " kept); ",
      if (b$n_unbalanced == 0) paste0("all covariates have |SMD| < ", threshold, ".") else
        paste0(round(b$n_unbalanced, 1), " covariate(s) with |SMD| >= ", threshold, ".")
    )
  }
  attr(out, "recommended") <- rec
  attr(out, "reason") <- reason
  attr(out, "criterion") <- criterion
  attr(out, "estimand") <- estimand
  attr(out, "m") <- n_imputations(data)
  class(out) <- c("ps_recommendation", "data.frame")
  out
}

criterion_label <- function(criterion) {
  switch(criterion, max_smd = "max |SMD|", mean_smd = "mean |SMD|", max_ks = "max KS")
}

candidate_row <- function(cd, error = NA_character_) {
  data.frame(type = cd$type, method = cd$method, max_smd = NA_real_,
             mean_smd = NA_real_, max_ks = NA_real_, n_unbalanced = NA_real_,
             ess = NA_real_, error = error, stringsAsFactors = FALSE)
}

candidate_stats <- function(cd, obj, threshold) {
  bal <- cobalt::bal.tab(strip_mi_causal(obj), stats = c("mean.diffs", "ks.statistics"),
                         binary = "std", un = FALSE, disp.v.ratio = FALSE)
  per_imp <- if (!is.null(bal$Imputation.Balance)) {
    lapply(bal$Imputation.Balance, function(b) b$Balance)
  } else {
    list(bal$Balance)
  }
  stats_one <- function(b) {
    b <- b[b$Type != "Distance", , drop = FALSE]
    smd <- abs(b$Diff.Adj)
    ks <- b$KS.Adj
    c(max_smd = max(smd, na.rm = TRUE), mean_smd = mean(smd, na.rm = TRUE),
      max_ks = if (is.null(ks)) NA_real_ else max(ks, na.rm = TRUE),
      n_unbalanced = sum(smd >= threshold, na.rm = TRUE))
  }
  s <- rowMeans(vapply(per_imp, stats_one, numeric(4)))
  ess <- mi_ess(obj)
  ess <- ess[ess$imputation == (if (n_imputations(obj) > 1L) "mean" else "1"), ]
  data.frame(type = cd$type, method = cd$method, max_smd = s[["max_smd"]],
             mean_smd = s[["mean_smd"]], max_ks = s[["max_ks"]],
             n_unbalanced = s[["n_unbalanced"]], ess = sum(ess$ess),
             error = NA_character_, stringsAsFactors = FALSE)
}

#' @export
print.ps_recommendation <- function(x, ...) {
  cli::cli_h1("Propensity score method comparison")
  m <- attr(x, "m")
  cli::cli_bullets(c(
    "*" = "Estimand {attr(x, 'estimand')}; ranked by {criterion_label(attr(x, 'criterion'))}\\
           {if (m > 1) paste0(', averaged over ', m, ' imputations') else ''}.",
    "v" = "Recommended: {.strong {attr(x, 'recommended')}}.",
    "i" = attr(x, "reason")
  ))
  out <- as.data.frame(x)
  num <- vapply(out, is.numeric, logical(1))
  out[num] <- lapply(out[num], function(v) round(v, 3))
  cli::cli_text("")
  print(out[, c("rank", "type", "method", "max_smd", "mean_smd", "max_ks",
                "ess", "ess_share", "ok", "error")], row.names = FALSE)
  invisible(x)
}

#' @rdname ps_recommend
#' @param x A result of `ps_recommend()`.
#' @export
tbl_ps_recommend <- function(x) {
  if (!inherits(x, "ps_recommendation")) {
    cli::cli_abort("{.arg x} must come from {.fn ps_recommend}.")
  }
  body <- dplyr::as_tibble(data.frame(
    variable = paste(x$type, x$method),
    label = paste0(x$method, " (", x$type, ")"),
    rank = as.character(x$rank),
    max_smd = x$max_smd, mean_smd = x$mean_smd, max_ks = x$max_ks,
    ess = x$ess, ess_share = x$ess_share,
    note = ifelse(!is.na(x$error), x$error,
                  ifelse(x$ok, ifelse(x$rank == 1L & !is.na(attr(x, "recommended")),
                                      "Recommended", ""),
                         "Too few patients kept")),
    stringsAsFactors = FALSE
  ))
  tbl <- gtsummary::as_gtsummary(body)
  tbl <- gtsummary::modify_column_hide(tbl, "variable")
  tbl <- gtsummary::modify_header(
    tbl, label = "**Method**", rank = "**Rank**", max_smd = "**Max |SMD|**",
    mean_smd = "**Mean |SMD|**", max_ks = "**Max KS**", ess = "**ESS**",
    ess_share = "**Share kept**", note = "**Note**"
  )
  three <- gtsummary::label_style_number(digits = 3)
  tbl <- gtsummary::modify_fmt_fun(
    tbl, max_smd = three, mean_smd = three, max_ks = three,
    ess = gtsummary::label_style_number(digits = 0),
    ess_share = gtsummary::label_style_percent(suffix = "%")
  )
  m <- attr(x, "m")
  tbl <- gtsummary::modify_source_note(tbl, paste0(
    "Estimand ", attr(x, "estimand"), "; balance after adjustment from cobalt",
    if (m > 1) paste0(", averaged over m = ", m, " imputations") else "",
    ". ESS = effective sample size (Kish) of the weighting or matching weights; share kept relative to ", if (toupper(attr(x, "estimand")) %in% c("ATT", "ATC")) "twice the target group" else "the whole sample", ". ",
    attr(x, "reason")
  ))
  class(tbl) <- c("tbl_ps_recommend", "gtsummary")
  tbl
}
