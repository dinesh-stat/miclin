#' Outcome models after matching or weighting, pooled over imputations
#'
#' `mi_model()` fits an outcome model in each imputed dataset (after
#' matching or weighting when `x` comes from [mi_match()] or [mi_weight()])
#' and pools the estimates with Rubin's rules using [mice::pool()], with the
#' Barnard-Rubin degrees of freedom. On complete data (a data frame, or a
#' `matchit` or `weightit` object) it fits one model. `mi_cox()` and
#' `mi_finegray()` are shortcuts for `family = "cox"` and `"finegray"`.
#'
#' Families:
#'
#' * `"cox"`: [survival::coxph()] with a [survival::Surv()] outcome.
#' * `"finegray"`: Fine-Gray subdistribution hazards for competing risks,
#'   with [survival::finegray()] and a weighted [survival::coxph()]. The
#'   outcome is `Surv(time, status)` where `status` is a factor whose first
#'   level is censoring; `cause` is the event of interest.
#' * `"logistic"`, `"linear"`, `"poisson"`: generalized linear models; after
#'   matching or weighting, or with `weights`, fitted with
#'   [survey::svyglm()] for a robust (sandwich) variance.
#'
#' The variance follows the design:
#'
#' * **Matching without replacement**: matching weights and a robust variance
#'   clustered on the matched set (`subclass`).
#' * **Matching with replacement**: matching weights and a robust variance
#'   clustered on the patient.
#' * **Weighting** (or `weights` given): weights and a robust (sandwich)
#'   variance. This treats the weights as fixed and ignores the estimation
#'   of the propensity score: for the ATE it is usually conservative, but for
#'   the ATT, ATO and other estimands it can be too small or too large.
#'   [mi_bootstrap()] refits the model with a variance that accounts for
#'   the estimation (M-estimation or a bootstrap).
#' * **No matching or weighting**: the model-based variance, unless
#'   `robust = TRUE`. Fine-Gray models always use the robust variance.
#'
#' For Cox models the proportional hazards assumption is checked with
#' [survival::cox.zph()] in each imputation; the share of imputations with a
#' global test p < 0.05 is stored in the attribute `"ph_check"`.
#'
#' @param x A data frame, a `mids` or `mi_mids`, or a result of [mi_match()]
#'   or [mi_weight()].
#' @param formula Model formula. For `"cox"`, `Surv(time, event) ~ ...`.
#' @param family One of `"cox"`, `"finegray"`, `"logistic"`, `"linear"`,
#'   `"poisson"`.
#' @param weights For a data frame or `mids`: optional name of a column of
#'   weights, for example from [ipmw_weights()] or [combine_weights()].
#' @param robust Use a robust variance? Defaults to `TRUE` with matching,
#'   weighting or `weights`, and `FALSE` otherwise.
#' @param cluster `"auto"` (cluster on `subclass` for matching without
#'   replacement), `NULL` for no clustering, or the name of a column.
#' @param cause For `"finegray"`: the event of interest, a level of the
#'   status factor.
#' @param ties Method for ties in Cox models.
#' @param entry For `mi_cox()`: optional name of a column with the time each
#'   patient enters follow-up, for delayed entry (left truncation): the
#'   outcome becomes `Surv(entry, time, event)`, so patients are in the risk
#'   set only from their entry. The conditional Kendall's tau test of
#'   [mi_quasi_independence()] is run and a warning given if entry and
#'   event times look dependent.
#' @param firth For Cox models: `TRUE` maximises Firth's penalized partial
#'   likelihood (log partial likelihood plus half the log determinant of the
#'   information; Heinze and Schemper 2001), which gives finite, less biased
#'   hazard ratios when events are few or a group has none (monotone
#'   likelihood). `"auto"` uses it when a level of a categorical covariate
#'   has fewer than 5 events in some imputation; with `FALSE` (the default)
#'   such sparse data give a message suggesting `firth = TRUE`. The penalized
#'   fit is done natively on the (weighted) partial likelihood of
#'   [survival::coxph()], so it allows weights, strata and clusters; without
#'   weights it equals [coxphf::coxphf()] with Breslow ties. Standard errors
#'   are Wald (inverse information, or robust, at the penalized estimate),
#'   pooled by Rubin's rules; the profile penalized-likelihood intervals of
#'   `coxphf()` are not reproduced.
#' @param ... Passed to the model function.
#'
#' @return With imputed data, an object of class `"mi_pooled"`: a list with
#'   `fits` (a `mira`), `pooled` (a `mipo`), `variance` (a description),
#'   `m`, `approach`, `estimand`, `design`, `family`, `treatment` (the
#'   treatment of [mi_match()] or [mi_weight()], or the treatment declared in
#'   [mi_impute()] when it is in the formula; otherwise `NA`, and functions
#'   such as [mi_evalue()] then need `term`),
#'   `formula`, `n` (patients used, averaged over imputations) and `method`.
#'   With complete data, an object of class `"mi_single"` with
#'   `fit` in place of `fits` and `pooled`. Both work with
#'   [gtsummary::tbl_regression()] and [tbl_cox_compare()].
#' @export
#' @examples
#' cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
#' w <- mi_weight(cc, treated ~ age + sex + diabetes + stage)
#' mi_cox(w, survival::Surv(time, event) ~ treated)
#' \donttest{
#' imp <- mi_impute(miclin_cohort, treatment = "treated", time = "time",
#'                  event = "event", id = "id", m_rule = "fixed", m = 3,
#'                  seed = 1, check = FALSE)
#' crude <- mi_cox(imp, survival::Surv(time, event) ~ treated)
#' crude
#' wi <- mi_weight(imp, treated ~ age + sex + bmi + diabetes + stage +
#'                   smoking + egfr + crp)
#' summary(mi_cox(wi, survival::Surv(time, event) ~ treated))
#' }
mi_model <- function(x, formula,
                     family = c("cox", "finegray", "logistic", "linear", "poisson"),
                     weights = NULL, robust = NULL, cluster = "auto",
                     cause = NULL, ties = c("efron", "breslow", "exact"), firth = FALSE,
                     ...) {
  family <- rlang::arg_match(family)
  if (!(isTRUE(firth) || isFALSE(firth) || identical(firth, "auto"))) {
    cli::cli_abort("{.arg firth} must be {.code TRUE}, {.code FALSE} or {.val auto}.")
  }
  if (!isFALSE(firth) && family != "cox") {
    cli::cli_abort("{.arg firth} applies to Cox models only.")
  }
  ties <- rlang::arg_match(ties)
  env <- rlang::current_env()
  if (!is.data.frame(x) && !mice::is.mids(x) && !is_causal(x)) {
    cli::cli_abort(
      "{.arg x} must be a data frame, a {.cls mids} object, or come from {.fn mi_match} or {.fn mi_weight}."
    )
  }
  if (!inherits(formula, "formula") || length(formula) != 3L) {
    cli::cli_abort("{.arg formula} must be a two-sided formula.")
  }
  causal <- is_causal(x)
  if (causal && !is.null(weights)) {
    cli::cli_abort("{.arg weights} cannot be combined with matching or weighting; use {.fn combine_weights}.")
  }
  if (family == "finegray" && is.null(cause)) {
    cli::cli_abort("{.arg cause} is required for a Fine-Gray model.")
  }
  info <- if (causal) causal_info(x) else NULL
  weighted <- causal || !is.null(weights)
  robust <- robust %||% weighted
  if (!is.logical(robust) || length(robust) != 1L || is.na(robust)) {
    cli::cli_abort("{.arg robust} must be {.code TRUE}, {.code FALSE} or {.code NULL}.")
  }
  design <- if (causal) info$type else if (weighted) "weights" else "none"
  if (identical(cluster, "auto")) {
    cluster <- if (design == "matching" && !isTRUE(info$replace)) "subclass" else NULL
  }
  if (design == "matching" && isTRUE(info$replace) && is.null(cluster)) {
    cluster <- ".row"
  }
  if (!is.null(cluster) || family == "finegray") robust <- TRUE
  variance <- describe_variance(robust, cluster)

  m <- n_imputations(x)
  n_used <- numeric(m)
  dropped <- numeric(m)
  counts <- vector("list", m)
  prepare <- function(i) {
    d <- causal_data(x, i)
    d$.row <- seq_len(nrow(d))
    if (!is.null(weights)) {
      check_columns(weights, d, "weights")
      d$weights <- d[[weights]]
    }
    what <- if (m > 1L) paste0("weights in imputation ", i) else "weights"
    if (weighted) {
      check_weights(d$weights, what, call = env)
      check_level_weights(d, formula, what, call = env)
    }
    # Patients with weight 0 (outside a restricted range) do not contribute;
    # coxph() refuses zero weights.
    if (weighted) d <- d[d$weights > 0, , drop = FALSE]
    ar <- analysis_rows(d, formula, extra = setdiff(cluster, ".row"))
    d <- ar$data
    dropped[i] <<- ar$dropped
    n_used[i] <<- nrow(d)
    check_surv_data(d, formula, family, call = env)
    check_events(d, formula, family, cause, i, m, call = env)
    counts[[i]] <<- events_by_level(d, formula, family, cause)
    d
  }
  if (identical(firth, "auto")) {
    # a first pass counts the events, so that every imputation uses the
    # same model; the completed data are not kept
    for (i in seq_len(m)) prepare(i)
    firth <- has_sparse_events(counts)
    if (firth) {
      cli::cli_inform(c("i" = "A level has fewer than 5 events: using Firth's penalized \
                              partial likelihood ({.code firth = \"auto\"})."))
    }
  }
  fits <- lapply(seq_len(m), function(i) {
    fit_model(prepare(i), formula, family = family, weighted = weighted,
              cluster = cluster, robust = robust, ties = ties, cause = cause,
              firth = firth, ...)
  })
  sparse <- has_sparse_events(counts)

  inform_dropped(dropped, m, call = env)
  if (firth) {
    not_estimable <- character()
    variance <- paste0("Firth's penalized partial likelihood; ", variance)
  } else {
    not_estimable <- sparse_events(counts, call = env)
    if (sparse && family == "cox") {
      cli::cli_inform(c("i" = "With so few events consider {.code firth = TRUE}, \
                              which gives finite, less biased estimates."),
                      class = "miclin_suggest_firth")
    }
  }
  treatment <- declared_treatment(x, formula)
  out <- list(variance = variance, m = m,
              approach = if (causal) info$approach else NA_character_,
              estimand = if (causal) info$estimand else NA_character_,
              estimand_label = if (causal) estimand_label(x) else NA_character_,
              design = design, family = family, treatment = treatment,
              formula = formula, cause = cause, n = mean(n_used),
              ties = if (family %in% c("cox", "finegray")) ties,
              reference = if (causal && isTRUE(info$multi)) info$levels[1],
              not_estimable = not_estimable,
              term_vars = if (length(not_estimable)) term_variables(fits[[1]]),
              term_levels = if (length(not_estimable)) fits[[1]]$xlevels,
              method = if (causal) info$method else NA_character_,
              firth = isTRUE(firth))
  imputed <- mice::is.mids(x) || is_mi_causal(x)
  out$imputed <- imputed
  if (imputed && m == 1L) {
    cli::cli_inform(c("i" = "Only one imputation (m = 1): there is no \\
                       between-imputation variance, so standard errors ignore \\
                       the uncertainty due to missing data."))
    out$fit <- fits[[1]]
    class(out) <- "mi_single"
  } else if (imputed) {
    out$fits <- mice::as.mira(fits)
    out$pooled <- mice::pool(out$fits)
    class(out) <- "mi_pooled"
  } else {
    out$fit <- fits[[1]]
    class(out) <- "mi_single"
  }
  if (family == "cox") {
    ph <- vapply(fits, function(f) {
      p <- tryCatch(survival::cox.zph(f)$table["GLOBAL", "p"],
                    error = function(e) NA_real_)
      unname(p)
    }, numeric(1))
    attr(out, "ph_check") <- list(p = ph, share_p_below_05 = mean(ph < 0.05, na.rm = TRUE))
  }
  out
}

#' @rdname mi_model
#' @export
mi_cox <- function(x, formula, robust = NULL, cluster = "auto",
                   ties = c("efron", "breslow", "exact"), weights = NULL, entry = NULL,
                   firth = FALSE, ...) {
  if (!is.null(entry)) formula <- prepare_entry(x, formula, entry)
  mi_model(x, formula, family = "cox", weights = weights, robust = robust,
           cluster = cluster, ties = ties, firth = firth, ...)
}

#' @rdname mi_model
#' @export
mi_finegray <- function(x, formula, cause, cluster = "auto", weights = NULL, ...) {
  mi_model(x, formula, family = "finegray", weights = weights,
           cluster = cluster, cause = cause, ...)
}

# Sentence for tables and reports: robust and model-based standard errors
# after matching or weighting treat the weights as known.
fixed_weights_note <- function(design, m = 1L, bootstrap = FALSE, model = TRUE) {
  if (bootstrap || !design %in% c("matching", "weighting")) return("")
  paste0(" Standard errors treat the ", if (design == "matching") "matching" else "estimated",
         " weights as fixed and ignore the estimation of the propensity score",
         if (design == "matching") " and the matching" else "",
         if (model) "; use mi_bootstrap() for a variance that accounts for it." else
           "; a bootstrap of the whole analysis that redoes it would account for it.")
}

describe_variance <- function(robust, cluster) {
  if (!robust) return("model-based standard errors")
  if (is.null(cluster)) return("robust (sandwich) standard errors")
  if (cluster == "subclass") return("robust standard errors clustered on matched sets")
  if (cluster == ".row") return("robust (sandwich) standard errors clustered on patients")
  paste0("robust standard errors clustered on ", cluster)
}

# Fit one model. The formula's environment is this function's frame, so the
# data stay reachable for cox.zph(), broom and gtsummary.
fit_model <- function(d, formula, family, weighted, cluster, robust, ties,
                      cause, firth = FALSE, ...) {
  if (!is.null(cluster)) {
    check_columns(cluster, d, "cluster")
    d$.cluster <- d[[cluster]]
  }
  if (family == "finegray") {
    return(fit_finegray(d, formula, weighted, cluster, cause, ties, ...))
  }
  environment(formula) <- environment()
  if (family == "cox") {
    args <- list(formula, data = quote(d), ties = ties, robust = robust)
    if (weighted) args$weights <- quote(weights)
    if (!is.null(cluster)) args$cluster <- quote(.cluster)
    if (isTRUE(firth)) return(fit_firth_cox(args, environment(), ...))
    return(eval(as.call(c(list(quote(survival::coxph)), args, list(...)))))
  }
  fam <- switch(family,
                logistic = stats::quasibinomial(),
                linear = stats::gaussian(),
                poisson = stats::quasipoisson())
  if (weighted || robust) {
    rlang::check_installed("survey", reason = "for robust variances of weighted models.")
    if (!weighted) d$weights <- 1
    ids <- if (is.null(cluster)) ~1 else ~.cluster
    design <- survey::svydesign(ids = ids, weights = ~weights, data = d)
    return(survey::svyglm(formula, design = design, family = fam, ...))
  }
  fam <- switch(family,
                logistic = stats::binomial(),
                linear = stats::gaussian(),
                poisson = stats::poisson())
  eval(as.call(c(list(quote(stats::glm), formula, family = fam,
                      data = quote(d)), list(...))))
}

fit_finegray <- function(d, formula, weighted, cluster, cause, ties, ...) {
  lhs <- formula[[2]]
  rhs <- formula[[3]]
  status <- all.vars(lhs)[2]
  if (!is.factor(d[[status]])) {
    cli::cli_abort(c(
      "For a Fine-Gray model the status {.val {status}} must be a factor.",
      "i" = "Its first level is censoring; the others are the competing events."
    ), call = rlang::caller_env(2))
  }
  check_censor_first(d[[status]], status, call = rlang::caller_env(2))
  if (!cause %in% levels(d[[status]])[-1]) {
    cli::cli_abort("{.arg cause} must be one of {.val {levels(d[[status]])[-1]}}.",
                   call = rlang::caller_env(2))
  }
  if (!weighted) d$weights <- 1
  # finegray() needs one id per patient; robust variance clusters on the
  # matched set when there is one, else on the patient.
  d$.id <- d$.row
  if (is.null(cluster)) d$.cluster <- d$.row
  fg_formula <- stats::as.formula(call("~", lhs, quote(.)))
  environment(fg_formula) <- environment()
  fg <- survival::finegray(fg_formula, data = d, etype = cause, id = .id)
  # Case weights: the censoring weight of finegray() times the matching or
  # weighting weight of the patient.
  fg$fgwt <- fg$fgwt * fg$weights
  cox_formula <- stats::as.formula(call("~", quote(survival::Surv(fgstart, fgstop, fgstatus)), rhs))
  environment(cox_formula) <- environment()
  survival::coxph(cox_formula, data = fg, weights = fgwt, cluster = .cluster,
                  robust = TRUE, ties = ties, ...)
}

#' @export
print.mi_pooled <- function(x, ...) {
  print_model_header(x)
  s <- summary(x)
  s[] <- lapply(s, function(v) if (is.numeric(v)) signif(v, 3) else v)
  cli::cli_text("")
  print(s, row.names = FALSE)
  invisible(x)
}

#' @export
print.mi_single <- print.mi_pooled

print_model_header <- function(x) {
  title <- switch(x$family, cox = "Cox model", finegray = "Fine-Gray model",
                  logistic = "Logistic model", linear = "Linear model",
                  poisson = "Poisson model")
  pooled <- inherits(x, "mi_pooled")
  cli::cli_h1(if (pooled) paste("Pooled", title) else title)
  design <- switch(x$design,
                   matching = paste0("matching (", x$estimand_label %||% x$estimand, ")"),
                   weighting = paste0("weighting (", x$estimand_label %||% x$estimand, ")"),
                   weights = "user-supplied weights",
                   "no matching or weighting")
  bullets <- c(
    "*" = if (pooled && (x$m > 1L || isTRUE(x$imputed))) "{x$m} imputation{?s}; {design}." else if (isTRUE(x$imputed))
      "One imputation (no between-imputation variance); {design}." else "Complete data; {design}.",
    "*" = paste0("Variance: {x$variance}",
                 if (pooled && x$m > 1L) "; pooled by Rubin's rules." else "."),
    "*" = if (!is.null(x$ties)) "Ties: {x$ties} method.",
    "*" = if (!is.null(x$reference)) "Multi-arm treatment {.field {x$treatment}}: each arm is \\
          compared with the reference arm {.val {x$reference}}."
  )
  if (length(x$not_estimable)) {
    bullets <- c(bullets, "!" = "Not estimable (no events in a group): {.field {x$not_estimable}}.")
  }
  if (x$design %in% c("matching", "weighting") && !isTRUE(x$bootstrap)) {
    bullets <- c(bullets, "i" = trimws(fixed_weights_note(x$design)))
  }
  ph <- attr(x, "ph_check")
  if (!is.null(ph) && pooled) {
    bullets <- c(bullets, "*" = "Proportional hazards: global test p < 0.05 in \\
                 {fmt_pct(ph$share_p_below_05, 0)} of imputations.")
  } else if (!is.null(ph)) {
    bullets <- c(bullets, "*" = "Proportional hazards: global test p = {signif(ph$p, 2)}.")
  }
  cli::cli_bullets(bullets)
}

effect_name <- function(family) {
  switch(family, cox = "HR", finegray = "SHR", logistic = "OR",
         linear = "Beta", poisson = "RR")
}

#' @export
summary.mi_pooled <- function(object, conf.level = 0.95, ...) {
  expo <- object$family != "linear"
  s <- summary(object$pooled, conf.int = TRUE, conf.level = conf.level,
               exponentiate = expo)
  out <- data.frame(
    term = as.character(s$term), estimate = s$estimate,
    conf.low = s[["conf.low"]], conf.high = s[["conf.high"]],
    p.value = s$p.value,
    fmi = object$pooled$pooled$fmi[match(as.character(s$term),
                                         as.character(object$pooled$pooled$term))],
    stringsAsFactors = FALSE
  )
  names(out)[2] <- effect_name(object$family)
  blank_not_estimable(out, object)
}

#' @export
summary.mi_single <- function(object, conf.level = 0.95, ...) {
  expo <- object$family != "linear"
  fit <- object$fit
  b <- stats::coef(fit)
  if (object$family %in% c("cox", "finegray")) b <- b[!is.na(b)]
  se <- sqrt(diag(stats::vcov(fit)))[names(b)]
  # t with residual df for linear and survey-weighted models (as in their
  # summary() and tbl_regression()), normal otherwise.
  df <- if (object$family == "linear" || inherits(fit, "svyglm")) fit$df.residual else Inf
  z <- stats::qt(1 - (1 - conf.level) / 2, df)
  p <- 2 * stats::pt(-abs(b / se), df)
  tr <- if (expo) exp else identity
  out <- data.frame(term = names(b), estimate = tr(b), conf.low = tr(b - z * se),
                    conf.high = tr(b + z * se), p.value = p,
                    stringsAsFactors = FALSE)
  rownames(out) <- NULL
  names(out)[2] <- effect_name(object$family)
  blank_not_estimable(out, object)
}

# The treatment of an analysis: the treatment of mi_match() or mi_weight(),
# or the treatment role of the imputation plan when it is in the formula.
# Never an arbitrary first variable of the formula: NA when there is none.
declared_treatment <- function(x, formula) {
  if (is_causal(x)) return(causal_info(x)$treatment)
  tr <- if (mice::is.mids(x)) attr(x, "mi_plan")$roles$treatment
  rhs <- if (inherits(formula, "formula") && length(formula) == 3L) all.vars(formula[[3]])
  if (length(tr) == 1L && tr %in% rhs) tr else NA_character_
}

# Firth's penalized partial likelihood: maximise l(b) + log|I(b)| / 2, the
# (weighted) log partial likelihood and information of coxph() evaluated at
# b without iterating. The returned coxph object is the fit at the penalized
# estimate, so its variance is the inverse information (or the robust
# variance) there, and it pools like any other Cox model.
fit_firth_cox <- function(args, env, ...) {
  at <- function(b) {
    a <- c(args, list(...))
    a$init <- b
    a$control <- survival::coxph.control(iter.max = 0)
    suppressWarnings(eval(as.call(c(list(quote(survival::coxph)), a)), env))
  }
  f0 <- at(NULL)
  p <- length(stats::coef(f0))
  if (p == 0L) return(f0)
  naive <- function(f) if (is.null(f$naive.var)) f$var else f$naive.var
  # steps on the scale of the standard errors at 0
  sc <- sqrt(diag(naive(f0)))
  sc[!is.finite(sc) | sc <= 0] <- 1
  pen <- function(b) {
    f <- tryCatch(at(b), error = function(e) NULL)
    if (is.null(f)) return(1e100)
    v <- naive(f)
    ld <- tryCatch(-determinant(v, logarithm = TRUE)$modulus, error = function(e) NA_real_)
    if (!is.finite(ld)) return(1e100)
    -(f$loglik[2] + 0.5 * ld)
  }
  o <- stats::optim(rep(0, p), pen, method = "BFGS",
                    control = list(reltol = 1e-12, maxit = 500, parscale = sc))
  if (o$convergence != 0L) {
    cli::cli_warn("Firth's penalized Cox model did not converge.")
  }
  fit <- at(o$par)
  fit$firth <- TRUE
  fit$penalized_loglik <- -o$value
  fit
}
