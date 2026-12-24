#' Weighted competing-risks analysis
#'
#' `mi_weighted_cr()` gives, in one call, the competing-risks summaries of a
#' treatment comparison after matching or weighting:
#'
#' * the cumulative incidence of `cause` in each arm (weighted
#'   Aalen-Johansen) at `times`, with their difference (treated minus
#'   control) and ratio;
#' * the cause-specific hazard ratio (a weighted Cox model of `cause`,
#'   censoring the competing events), the effect of treatment on the rate of
#'   the event among patients still free of any event;
#' * the subdistribution hazard ratio (weighted Fine-Gray model), the effect
#'   on the cumulative incidence itself.
#'
#' Both hazard ratios are reported because they answer different
#' questions: a treatment can lower the cause-specific hazard of an event
#' and still raise its cumulative incidence by lowering a competing risk.
#'
#' @section Variance:
#' `se = "robust"` uses the influence functions of the weighted estimators
#' (from [survival::survfit()] and [survival::coxph()] with `robust = TRUE`),
#' summed over matched sets after matching without replacement, so the
#' variance of the difference in incidence takes the pairing into account.
#' It treats the weights as known. `se = "bootstrap"` resamples patients in
#' each completed data set, re-estimates the propensity score and the
#' weights (or the matching) in each resample, and recomputes every
#' estimate, so the variance also reflects the estimation of the weights.
#' The resampling is seeded and leaves the session's random number stream
#' as it was. Estimates are pooled over imputations by Rubin's rules:
#' cumulative incidences on the complementary log-log scale, ratios and
#' hazard ratios on the log scale and differences as they are.
#'
#' @param x A result of [mi_match()] or [mi_weight()] with a binary
#'   treatment, or a data frame or `mids` for an unweighted analysis.
#' @param formula `Surv(time, status) ~ treatment`, with `status` a factor
#'   whose first level is censoring.
#' @param cause The event of interest, a level of `status`.
#' @param times Times at which the cumulative incidences are compared.
#' @param se `"robust"` or `"bootstrap"`.
#' @param R Number of bootstrap resamples per imputation.
#' @param seed Seed for the bootstrap.
#' @param conf.level Confidence level.
#' @return An object of class `"mi_weighted_cr"`: a list with `cif` (one
#'   row per time and quantity: `cif_treated`, `cif_control`, `difference`,
#'   `ratio`) and `hazard_ratios` (cause-specific and subdistribution), each
#'   with `estimate`, `std.error` (on the pooling scale), `conf.low`,
#'   `conf.high` and `p.value`. It has `print()` and `tidy()` methods.
#' @references Austin PC, Fine JP (2017). Practical recommendations for
#'   reporting Fine-Gray model analyses for competing risk data.
#'   *Statistics in Medicine* 36, 4391-4400.
#' @export
#' @examples
#' cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
#' set.seed(1)
#' cc$status <- factor(ifelse(cc$event == 1,
#'                            ifelse(stats::runif(nrow(cc)) < 0.3, "death", "relapse"),
#'                            "censor"), levels = c("censor", "relapse", "death"))
#' w <- mi_weight(cc, treated ~ age + sex + stage)
#' mi_weighted_cr(w, survival::Surv(time, status) ~ treated, cause = "relapse",
#'                times = c(1, 3))
mi_weighted_cr <- function(x, formula, cause, times, se = c("robust", "bootstrap"),
                           R = 200L, seed = NULL, conf.level = 0.95) {
  se <- rlang::arg_match(se)
  if (!is.data.frame(x) && !mice::is.mids(x) && !is_causal(x)) {
    cli::cli_abort("{.arg x} must be a data frame, a {.cls mids} object, or come from {.fn mi_match} or {.fn mi_weight}.")
  }
  if (is_causal(x)) check_binary_design(x, "mi_weighted_cr")
  if (!inherits(formula, "formula") || length(formula) != 3L || !is_surv_call(formula[[2]])) {
    cli::cli_abort("{.arg formula} must be {.code Surv(time, status) ~ treatment}.")
  }
  rhs <- all.vars(formula[[3]])
  if (length(rhs) != 1L) {
    cli::cli_abort("The right side of {.arg formula} must be the treatment only.")
  }
  causal <- is_causal(x)
  info <- if (causal) causal_info(x) else NULL
  if (causal && !identical(rhs, info$treatment)) {
    cli::cli_abort("The right side of {.arg formula} must be the treatment {.field {info$treatment}}.")
  }
  if (!is.numeric(times) || !length(times) || anyNA(times) || any(times <= 0)) {
    cli::cli_abort("{.arg times} must be positive times.")
  }
  times <- sort(unique(times))
  if (se == "bootstrap") check_count(R, "R", min = 2L)
  conf.level <- check_conf_level(conf.level)
  status <- all.vars(formula[[2]])[2]
  time_var <- all.vars(formula[[2]])[1]
  matched <- causal && info$type == "matching" && !isTRUE(info$replace)
  m <- n_imputations(x)
  spec <- list(formula = formula, cause = cause, times = times, trt = rhs, status = status,
               time = time_var)

  per <- with_kept_seed(if (se == "bootstrap") seed else NULL, lapply(seq_len(m), function(i) {
    d <- prepare_cr_data(causal_data(x, i), spec, causal, matched)
    est <- cr_estimates(d, spec, influence = se == "robust")
    if (se == "bootstrap") {
      base <- if (causal) pre_ps_data(x, i, info) else d
      reps <- boot_reps(nrow(base), R, function(idx) {
        b <- base[idx, , drop = FALSE]
        rownames(b) <- NULL
        if (causal) {
          obj <- redo_ps(b, info)
          b <- prepare_cr_data(causal_data(obj, 1L), spec, TRUE,
                               obj_matched = FALSE)
        } else {
          b <- prepare_cr_data(b, spec, FALSE, FALSE)
        }
        cr_estimates(b, spec, influence = FALSE)$q
      }, k = length(est$q), what = if (m > 1L) paste("in imputation", i))
      est$u <- apply(reps, 2, stats::var, na.rm = TRUE)
    }
    est
  }))
  key <- per[[1]]$key
  q <- do.call(rbind, lapply(per, `[[`, "q"))
  u <- do.call(rbind, lapply(per, `[[`, "u"))
  n <- mean(vapply(per, `[[`, numeric(1), "n"))
  pooled <- pool_scaled(q, u, scale = key$scale, null = key$null, dfcom = max(1, n - 2),
                        conf.level = conf.level)
  out <- cbind(key[, c("part", "time", "term")], pooled)
  cif <- out[out$part == "cif", setdiff(names(out), "part")]
  hr <- out[out$part == "hr", setdiff(names(out), c("part", "time"))]
  rownames(cif) <- rownames(hr) <- NULL
  structure(list(cif = cif, hazard_ratios = hr),
            class = "mi_weighted_cr", cause = cause, se = se, R = if (se == "bootstrap") R,
            m = m, n = n, design = if (causal) info$type else "none",
            estimand = if (causal) info$estimand else NA_character_,
            treated = if (causal) info$treated, control = if (causal) info$control,
            conf.level = conf.level)
}

prepare_cr_data <- function(d, spec, causal, obj_matched) {
  if (!causal) d$weights <- 1
  d <- d[d$weights > 0, , drop = FALSE]
  ar <- analysis_rows(d, spec$formula)
  d <- ar$data
  st <- d[[spec$status]]
  if (!is.factor(st)) {
    cli::cli_abort("The status {.field {spec$status}} must be a factor whose first level is censoring.",
                   call = rlang::caller_env(3))
  }
  check_censor_first(st, spec$status, call = rlang::caller_env(3))
  if (!spec$cause %in% levels(st)[-1]) {
    cli::cli_abort("{.arg cause} must be one of {.val {levels(st)[-1]}}.",
                   call = rlang::caller_env(3))
  }
  if (!any(!st %in% c(levels(st)[1], spec$cause))) {
    cli::cli_abort(c("There are no competing events.",
                     "i" = "Without competing risks use {.fn mi_km} and {.fn mi_cox}."),
                   call = rlang::caller_env(3))
  }
  tr <- d[[spec$trt]]
  lv <- sort(unique(tr))
  if (length(lv) != 2L) {
    cli::cli_abort("The treatment must have two groups.", call = rlang::caller_env(3))
  }
  d$.a <- as.integer(tr == lv[2])
  d$.row <- seq_len(nrow(d))
  d$.cluster <- if (obj_matched) d$subclass else d$.row
  d$.cs <- as.integer(st == spec$cause)
  d
}

# Point estimates (and influence-based variances) in one data set.
cr_estimates <- function(d, spec, influence) {
  times <- spec$times
  nt <- length(times)
  arm_fit <- function(a) {
    da <- d[d$.a == a, , drop = FALSE]
    da$.pos <- seq_len(nrow(da))
    f <- stats::as.formula(paste0("survival::Surv(", spec$time, ", ", spec$status, ") ~ 1"))
    environment(f) <- environment()
    fit <- survival::survfit(f, data = da, weights = weights, id = .pos,
                             influence = influence)
    j <- match(spec$cause, fit$states)
    k <- findInterval(times, fit$time)
    if (any(times > max(fit$time))) {
      cli::cli_abort("{.arg times} goes beyond the follow-up of a treatment group.",
                     call = rlang::caller_env(4))
    }
    cif <- ifelse(k == 0L, 0, fit$pstate[pmax(k, 1L), j])
    infl <- NULL
    if (influence) {
      ip <- fit$influence.pstate[, , j, drop = FALSE]
      ip <- matrix(ip, nrow = dim(fit$influence.pstate)[1])
      infl <- matrix(0, nrow(da), nt)
      ok <- k > 0L
      infl[, ok] <- ip[, k[ok], drop = FALSE]
      # rows are the patients in the order of their id, here their position
      infl <- rowsum(infl, as.character(da$.cluster), reorder = FALSE)
    }
    list(cif = cif, infl = infl)
  }
  f1 <- arm_fit(1L)
  f0 <- arm_fit(0L)
  # cause-specific and subdistribution hazard ratios
  cs_f <- stats::as.formula(paste0("survival::Surv(", spec$time, ", .cs) ~ .a"))
  environment(cs_f) <- environment()
  cs <- survival::coxph(cs_f, data = d, weights = weights, robust = TRUE, cluster = .cluster)
  fg_formula <- stats::as.formula(paste0("survival::Surv(", spec$time, ", ", spec$status,
                                         ") ~ .a"))
  fg <- fit_finegray(d, fg_formula, weighted = TRUE, cluster = ".cluster",
                     cause = spec$cause, ties = "efron")
  cll <- function(p) ifelse(p > 0 & p < 1, log(-log(1 - p)), NA_real_)
  diff <- f1$cif - f0$cif
  ratio <- ifelse(f1$cif > 0 & f0$cif > 0, log(f1$cif / f0$cif), NA_real_)
  q <- c(cll(f1$cif), cll(f0$cif), diff, ratio,
         unname(stats::coef(cs)[".a"]), unname(stats::coef(fg)[".a"]))
  key <- data.frame(
    part = c(rep("cif", 4 * nt), "hr", "hr"),
    time = c(rep(times, 4), NA, NA),
    term = c(rep(c("cif_treated", "cif_control", "difference", "ratio"), each = nt),
             "cause_specific_hr", "subdistribution_hr"),
    scale = c(rep("cloglog_inc", 2 * nt), rep("identity", nt), rep("log", nt), "log", "log"),
    null = c(rep(NA, 2 * nt), rep(0, nt), rep(0, nt), 0, 0),
    stringsAsFactors = FALSE
  )
  out <- list(q = q, key = key, n = nrow(d))
  if (influence) {
    # clusters in both arms (matched sets) are combined for the difference
    ids <- union(rownames(f1$infl), rownames(f0$infl))
    full <- function(z) {
      mm <- matrix(0, length(ids), nt)
      mm[match(rownames(z), ids), ] <- z
      mm
    }
    i1 <- full(f1$infl)
    i0 <- full(f0$infl)
    v1 <- colSums(i1^2)
    v0 <- colSums(i0^2)
    vd <- colSums((i1 - i0)^2)
    dcll <- function(p) 1 / ((1 - p) * -log(1 - p))
    vr <- colSums((sweep(i1, 2, f1$cif, "/") - sweep(i0, 2, f0$cif, "/"))^2)
    out$u <- c(v1 * dcll(f1$cif)^2, v0 * dcll(f0$cif)^2, vd, vr,
               stats::vcov(cs)[".a", ".a"], stats::vcov(fg)[".a", ".a"])
  }
  out
}

#' @export
print.mi_weighted_cr <- function(x, ...) {
  cli::cli_h1("Weighted competing-risks analysis of {.val {attr(x, 'cause')}}")
  m <- attr(x, "m")
  design <- switch(attr(x, "design"), matching = "matching", weighting = "weighting",
                   "no matching or weighting")
  se <- if (attr(x, "se") == "bootstrap") paste0("bootstrap re-estimating the weights (", attr(x, "R"), " resamples)") else
    "robust (influence function, weights treated as known)"
  cli::cli_bullets(c(
    "*" = "Design: {design}{if (!is.na(attr(x, 'estimand'))) paste0(', estimand ', attr(x, 'estimand')) else ''}.",
    "*" = "Standard errors: {se}{if (m > 1L) paste0('; pooled over ', m, ' imputations') else ''}.",
    "i" = "Difference and ratio are treated minus control."
  ))
  fmt <- function(d) {
    d[] <- lapply(d, function(v) if (is.numeric(v)) signif(v, 3) else v)
    d
  }
  cli::cli_text("")
  cli::cli_text("Cumulative incidence:")
  print(fmt(x$cif), row.names = FALSE)
  cli::cli_text("")
  cli::cli_text("Hazard ratios:")
  print(fmt(x$hazard_ratios), row.names = FALSE)
  invisible(x)
}

#' @export
tidy.mi_weighted_cr <- function(x, ...) {
  hr <- x$hazard_ratios
  hr$time <- NA_real_
  dplyr::as_tibble(rbind(x$cif, hr[, names(x$cif)]))
}
