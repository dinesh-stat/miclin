#' Mediation analysis of an exposure effect or group disparity
#'
#' `mi_mediation()` splits the effect of a binary exposure (or the
#' difference between two groups) on an outcome into a direct effect and
#' indirect effects through one or more mediators, adjusting for
#' covariates. On imputed data it is applied to each completed data set
#' and the estimates are pooled by Rubin's rules, with the bootstrap (or
#' simulation) variance of each imputation as the within-imputation
#' variance.
#'
#' @section Weighting method:
#' `method = "weighting"` (the default) estimates natural effects by
#' weighting (Hong 2010; Huber 2014). The mean outcome under exposure with
#' the mediators as they would be without exposure, \eqn{E[Y(1, M(0))]}, is
#' the weighted mean of the outcome in the exposed with weights
#' \eqn{P(A = 0 \mid M, C) / \{P(A = 1 \mid M, C) P(A = 0 \mid C)\}};
#' \eqn{E[Y(1, M(1))]} and \eqn{E[Y(0, M(0))]} use the usual inverse
#' probability weights \eqn{1 / P(A = a \mid C)}. The probabilities come
#' from logistic regressions of the exposure on the covariates, without and
#' with the mediators (bounded to \[0.01, 0.99\]), and the weighted means are
#' normalized (Hajek). The mediators can be of any type, since only the
#' exposure is modelled.
#'
#' With several `mediators`, taken in the order given (causal order, the
#' first upstream), the weights are computed with \eqn{M_1}, then
#' \eqn{M_1, M_2}, and so on, giving \eqn{\psi_0 = E[Y(1, M(1))], \psi_1,
#' \ldots, \psi_k = E[Y(1, M(0))]}. The sequential path-specific effects
#' are \eqn{\psi_{j-1} - \psi_j}: the effect through \eqn{M_j} and its
#' consequences not already through \eqn{M_1, \ldots, M_{j-1}}. So the
#' first path includes everything downstream of \eqn{M_1}, the results
#' depend on the order, and the direct effect \eqn{\psi_k - E[Y(0, M(0))]}
#' and the path effects sum exactly to the total effect (VanderWeele,
#' Vansteelandt and Robins 2014).
#'
#' Effects are differences in means (continuous outcome), in risks (binary
#' outcome) or, for a survival outcome, in risks \eqn{1 - S(t)} at each of
#' `times`, from weighted Kaplan-Meier curves.
#'
#' @section Product of coefficients:
#' `method = "product"` fits linear models of each mediator on the exposure
#' and covariates (coefficient \eqn{a_j}) and an outcome model on the
#' exposure, all mediators and the covariates (exposure coefficient
#' \eqn{c'}, mediator coefficients \eqn{b_j}): the direct effect is
#' \eqn{c'} and the indirect effect through \eqn{M_j} is \eqn{a_j b_j},
#' treating the mediators as parallel. For continuous and binary outcomes
#' the outcome model is a linear (for a binary outcome, linear probability)
#' model, and the total effect, the exposure coefficient without the
#' mediators, equals the direct plus the indirect effects exactly. For a
#' survival outcome the outcome model is Aalen's additive hazards model
#' ([survival::aareg()]) and effects are differences in cumulative hazard
#' at each of `times`: the cumulative exposure coefficient (direct) and
#' \eqn{a_j} times the cumulative mediator coefficient (indirect; Lange and
#' Hansen 2011); the total is their sum. Mediators must be numeric (binary
#' mediators coded 0/1), and the method assumes no exposure-mediator
#' interaction.
#'
#' @section Inference:
#' `se = "bootstrap"` resamples patients `R` times in each completed data
#' set and refits every model; the session's random number stream is saved
#' and restored. `se = "simulation"` (product method with a continuous or
#' binary outcome) draws the coefficients from their estimated normal
#' distributions, independently for each model. Confidence intervals are
#' Wald intervals with Rubin's rules. The proportion mediated (one mediator)
#' is the indirect over the total effect: unstable, and best not reported,
#' when the total effect is near 0.
#'
#' @param x A data frame, or a `mids` or `mi_mids` object.
#' @param exposure Name of the binary exposure (or group) column.
#' @param mediators Names of the mediator columns, in causal order.
#' @param outcome Name of the outcome column; for a survival outcome, the
#'   0/1 event indicator.
#' @param covariates Names of the covariates to adjust for.
#' @param method `"weighting"` or `"product"`.
#' @param outcome_type `"continuous"`, `"binary"` or `"survival"`.
#' @param time For a survival outcome: name of the follow-up time column.
#' @param times For a survival outcome: times at which effects are given.
#' @param exposed_level The value of `exposure` that marks the exposed
#'   group, needed unless it is 0/1 or logical.
#' @param se `"bootstrap"` or `"simulation"`.
#' @param R Number of bootstrap resamples or simulation draws per
#'   imputation.
#' @param seed Seed for the bootstrap or simulation.
#' @param conf.level Confidence level.
#' @return An object of class `"mi_mediation"`: a data frame with one row
#'   per effect (and time, for survival outcomes): `term` (`"total"`,
#'   `"direct"`, `"indirect"` and `"proportion_mediated"` with one mediator;
#'   `"total"`, `"direct"` and `"via_<mediator>"` with several), `time`,
#'   `estimate`, `std.error`, `df`, `conf.low`, `conf.high` and `p.value`.
#'   It has `print()` and `tidy()` methods.
#' @references Hong G (2010). Ratio of mediator probability weighting for
#'   estimating natural direct and indirect effects. *Proceedings of the
#'   American Statistical Association, Biometrics Section*, 2401-2415.
#'
#'   Huber M (2014). Identifying causal mechanisms (primarily) based on
#'   inverse probability weighting. *Journal of Applied Econometrics* 29,
#'   920-943.
#'
#'   VanderWeele TJ, Vansteelandt S, Robins JM (2014). Effect decomposition
#'   in the presence of an exposure-induced mediator-outcome confounder.
#'   *Epidemiology* 25, 300-306.
#'
#'   Lange T, Hansen JV (2011). Direct and indirect effects in a survival
#'   context. *Epidemiology* 22, 575-581.
#' @export
#' @examples
#' set.seed(1)
#' n <- 600
#' d <- data.frame(age = stats::rnorm(n, 60, 8))
#' d$group <- stats::rbinom(n, 1, stats::plogis((d$age - 60) / 10))
#' d$access <- stats::rbinom(n, 1, stats::plogis(-0.5 + 1.2 * d$group))
#' d$event <- stats::rbinom(n, 1, stats::plogis(-1 + 0.4 * d$group + 0.8 * d$access))
#' mi_mediation(d, exposure = "group", mediators = "access", outcome = "event",
#'              covariates = "age", outcome_type = "binary", R = 50, seed = 1)
#' mi_mediation(d, exposure = "group", mediators = "access", outcome = "event",
#'              covariates = "age", outcome_type = "binary", method = "product",
#'              se = "simulation", R = 500, seed = 1)
mi_mediation <- function(x, exposure, mediators, outcome, covariates = NULL,
                         method = c("weighting", "product"),
                         outcome_type = c("continuous", "binary", "survival"),
                         time = NULL, times = NULL, exposed_level = NULL,
                         se = c("bootstrap", "simulation"), R = 500L, seed = NULL,
                         conf.level = 0.95) {
  method <- rlang::arg_match(method)
  outcome_type <- rlang::arg_match(outcome_type)
  se <- rlang::arg_match(se)
  if (is_causal(x)) {
    cli::cli_abort("{.arg x} must be a data frame or imputed data, not a matched or weighted object.")
  }
  if (!is.data.frame(x) && !mice::is.mids(x)) {
    cli::cli_abort("{.arg x} must be a data frame or a {.cls mids} object.")
  }
  for (a in list(exposure, outcome)) {
    if (!is.character(a) || length(a) != 1L) {
      cli::cli_abort("{.arg exposure} and {.arg outcome} must be single column names.")
    }
  }
  if (!is.character(mediators) || !length(mediators) || anyDuplicated(mediators)) {
    cli::cli_abort("{.arg mediators} must be one or more distinct column names.")
  }
  if (!is.null(covariates) && !is.character(covariates)) {
    cli::cli_abort("{.arg covariates} must be column names.")
  }
  if (outcome_type == "survival") {
    if (!is.character(time) || length(time) != 1L) {
      cli::cli_abort("A survival outcome needs {.arg time}, the name of the follow-up time column.")
    }
    if (!is.numeric(times) || !length(times) || anyNA(times) || any(times <= 0)) {
      cli::cli_abort("A survival outcome needs positive {.arg times}.")
    }
    times <- sort(unique(times))
  }
  if (se == "simulation" && (method != "product" || outcome_type == "survival")) {
    cli::cli_abort("{.code se = \"simulation\"} is available for the product method with a continuous or binary outcome.")
  }
  check_count(R, "R", min = 2L)
  conf.level <- check_conf_level(conf.level)
  tc <- code_treatment(x, stats::as.formula(paste(exposure, "~ 1")), exposed_level)
  if (isTRUE(tc$multi)) cli::cli_abort("{.arg exposure} must be binary.")
  x <- tc$data
  m <- n_imputations(x)
  vars <- unique(c(exposure, mediators, outcome, covariates, time))
  spec <- list(exposure = exposure, mediators = mediators, outcome = outcome,
               covariates = covariates, method = method, type = outcome_type,
               time = time, times = times)

  per <- with_kept_seed(seed, lapply(seq_len(m), function(i) {
    d <- if (mice::is.mids(x)) mice::complete(x, action = i) else x
    check_columns(vars, d, "x")
    if (anyNA(d[, vars, drop = FALSE])) {
      cli::cli_abort(c(
        "The analysis variables have missing values{if (m > 1L) paste0(' in imputation ', i) else ''}.",
        "i" = "Impute them first with {.fn mi_impute}."
      ))
    }
    d <- d[, vars, drop = FALSE]
    mediation_checks(d, spec, last = i == 1L)
    est <- mediation_one(d, spec)
    if (se == "bootstrap") {
      reps <- boot_reps(nrow(d), R, function(idx) mediation_one(d[idx, , drop = FALSE], spec),
                        k = length(est), what = if (m > 1L) paste("in imputation", i))
      u <- apply(reps, 2, stats::var, na.rm = TRUE)
    } else {
      u <- apply(mediation_simulate(d, spec, R), 2, stats::var)
    }
    list(q = est, u = u)
  }))
  q <- do.call(rbind, lapply(per, function(p) p$q))
  u <- do.call(rbind, lapply(per, function(p) p$u))
  n <- nrow(if (mice::is.mids(x)) x$data else x)
  k <- length(mediators) + length(covariates) + 2L
  pooled <- pool_scaled(q, u, scale = rep("identity", ncol(q)),
                        null = ifelse(grepl("^proportion", colnames(q)), NA, 0),
                        dfcom = max(1, n - k), conf.level = conf.level)
  key <- strsplit(colnames(q), "@", fixed = TRUE)
  out <- cbind(data.frame(term = vapply(key, `[`, "", 1),
                          time = as.numeric(vapply(key, function(z) if (length(z) > 1) z[2] else NA_character_, "")),
                          stringsAsFactors = FALSE), pooled)
  if (outcome_type != "survival") out$time <- NULL
  rownames(out) <- NULL
  per_imp <- as.data.frame(q)
  per_imp$imputation <- seq_len(m)
  structure(out, class = c("mi_mediation", "data.frame"), method = method,
            outcome_type = outcome_type, se = se, R = R, m = m, n = n,
            exposure = exposure, exposed = tc$treated, unexposed = tc$control,
            mediators = mediators, conf.level = conf.level, per_imputation = per_imp)
}

mediation_checks <- function(d, spec, last) {
  if (spec$method == "product") {
    bad <- spec$mediators[!vapply(d[spec$mediators], function(v) is.numeric(v) || is.logical(v),
                                  logical(1))]
    if (length(bad)) {
      cli::cli_abort(c(
        "The product method needs numeric mediators; {.val {bad}} {?is/are} not.",
        "i" = "Code binary mediators 0/1, or use {.code method = \"weighting\"}."
      ))
    }
  }
  y <- d[[spec$outcome]]
  if (spec$type %in% c("binary", "survival")) {
    if (is.factor(y) || !all(y %in% c(0, 1))) {
      cli::cli_abort("{.arg outcome} must be coded 0/1 for a {spec$type} outcome.")
    }
  }
  if (spec$type == "survival") {
    tt <- d[[spec$time]]
    if (!is.numeric(tt) || any(tt <= 0)) {
      cli::cli_abort("{.arg time} must be positive.")
    }
    a <- d[[spec$exposure]]
    last_fu <- min(max(tt[a == 1]), max(tt[a == 0]))
    if (any(spec$times > last_fu)) {
      cli::cli_abort(c(
        "{.arg times} goes beyond the follow-up of a group.",
        "x" = "The shortest per-group follow-up is {signif(last_fu, 4)}."
      ))
    }
    if (spec$method == "product" && last) {
      at_risk <- vapply(spec$times, function(t) sum(tt >= t), numeric(1))
      if (any(at_risk < 50)) {
        cli::cli_warn("Fewer than 50 patients are at risk at {.arg times} {spec$times[at_risk < 50]}: the additive hazards estimates are unstable there.")
      }
    }
  }
  invisible()
}

# Effects in one data set, as a named vector ("term" or "term@time").
mediation_one <- function(d, spec) {
  if (spec$method == "weighting") mediation_weighting(d, spec) else mediation_product(d, spec)
}

mediation_names <- function(spec) {
  terms <- if (length(spec$mediators) == 1L) {
    c("total", "direct", "indirect")
  } else {
    c("total", "direct", paste0("via_", spec$mediators))
  }
  terms
}

mediation_label <- function(eff, spec) {
  # eff: matrix (terms x times) or vector
  if (spec$type == "survival" || is.matrix(eff)) {
    eff <- as.matrix(eff)
    out <- as.vector(eff)
    names(out) <- paste0(rep(rownames(eff), ncol(eff)), "@", rep(spec$times, each = nrow(eff)))
    ord <- order(rep(seq_len(nrow(eff)), ncol(eff)))
    out[ord]
  } else {
    eff
  }
}

add_proportion <- function(eff, spec) {
  if (length(spec$mediators) != 1L) return(eff)
  if (is.matrix(eff)) {
    rbind(eff, proportion_mediated = eff["indirect", ] / eff["total", ])
  } else {
    c(eff, proportion_mediated = eff[["indirect"]] / eff[["total"]])
  }
}

mediation_weighting <- function(d, spec) {
  a <- d[[spec$exposure]]
  fit_p <- function(vars) {
    f <- stats::reformulate(if (length(vars)) vars else "1", response = spec$exposure)
    environment(f) <- environment()
    p <- stats::fitted(suppressWarnings(stats::glm(f, family = stats::binomial(), data = d)))
    pmin(pmax(p, 0.01), 0.99)
  }
  p0 <- fit_p(spec$covariates)
  k <- length(spec$mediators)
  w1 <- lapply(0:k, function(j) {
    if (j == 0L) return(1 / p0)
    pj <- fit_p(c(spec$covariates, spec$mediators[seq_len(j)]))
    (1 - pj) / (pj * (1 - p0))
  })
  w0 <- 1 / (1 - p0)
  # Mean outcome (or risk at times) in a group with weights.
  value <- function(sel, w) {
    if (spec$type == "survival") {
      tt <- d[[spec$time]][sel]
      ev <- d[[spec$outcome]][sel]
      fit <- survival::survfit(survival::Surv(tt, ev) ~ 1, weights = w[sel])
      1 - stats::stepfun(fit$time, c(1, fit$surv))(spec$times)
    } else {
      stats::weighted.mean(d[[spec$outcome]][sel], w[sel])
    }
  }
  psi <- lapply(w1, function(w) value(a == 1, w))
  y0 <- value(a == 0, w0)
  effects <- c(list(total = psi[[1]] - y0, direct = psi[[k + 1L]] - y0),
               lapply(seq_len(k), function(j) psi[[j]] - psi[[j + 1L]]))
  names(effects) <- mediation_names(spec)
  eff <- do.call(rbind, effects)
  if (spec$type != "survival") eff <- eff[, 1]
  mediation_label(add_proportion(eff, spec), spec)
}

mediation_product <- function(d, spec) {
  covs <- spec$covariates
  a_coef <- vapply(spec$mediators, function(mv) {
    f <- stats::reformulate(c(spec$exposure, covs), response = mv)
    stats::coef(stats::lm(f, data = d))[[spec$exposure]]
  }, numeric(1))
  if (spec$type == "survival") {
    f <- stats::as.formula(paste0("survival::Surv(", spec$time, ", ", spec$outcome, ") ~ ",
                                  paste(c(spec$exposure, spec$mediators, covs), collapse = " + ")))
    fit <- survival::aareg(f, data = d)
    cumb <- function(nm) {
      inc <- fit$coefficient[, nm]
      vapply(spec$times, function(t) sum(inc[fit$times <= t]), numeric(1))
    }
    direct <- cumb(spec$exposure)
    ind <- lapply(spec$mediators, function(mv) a_coef[[mv]] * cumb(mv))
    eff <- rbind(direct = direct, do.call(rbind, ind))
    eff <- rbind(total = colSums(eff), eff)
    rownames(eff) <- mediation_names(spec)
    return(mediation_label(add_proportion(eff, spec), spec))
  }
  fy <- stats::reformulate(c(spec$exposure, spec$mediators, covs), response = spec$outcome)
  by <- stats::coef(stats::lm(fy, data = d))
  ft <- stats::reformulate(c(spec$exposure, covs), response = spec$outcome)
  total <- stats::coef(stats::lm(ft, data = d))[[spec$exposure]]
  ind <- a_coef * by[spec$mediators]
  eff <- c(total = total, direct = by[[spec$exposure]], ind)
  names(eff) <- mediation_names(spec)
  add_proportion(eff, spec)
}

# Effects computed from coefficients drawn from their normal distributions.
mediation_simulate <- function(d, spec, R) {
  draw <- function(fit) {
    b <- stats::coef(fit)
    v <- stats::vcov(fit)
    z <- matrix(stats::rnorm(R * length(b)), R)
    out <- sweep(z %*% chol(v), 2, b, `+`)
    colnames(out) <- names(b)
    out
  }
  covs <- spec$covariates
  a_draws <- vapply(spec$mediators, function(mv) {
    draw(stats::lm(stats::reformulate(c(spec$exposure, covs), response = mv), data = d))[, spec$exposure]
  }, numeric(R))
  a_draws <- matrix(a_draws, nrow = R)
  yb <- draw(stats::lm(stats::reformulate(c(spec$exposure, spec$mediators, covs),
                                          response = spec$outcome), data = d))
  ind <- a_draws * yb[, spec$mediators, drop = FALSE]
  direct <- yb[, spec$exposure]
  out <- cbind(total = direct + rowSums(ind), direct = direct, ind)
  colnames(out) <- mediation_names(spec)
  if (length(spec$mediators) == 1L) {
    out <- cbind(out, proportion_mediated = out[, "indirect"] / out[, "total"])
  }
  out
}

#' @export
print.mi_mediation <- function(x, ...) {
  if (is.null(attr(x, "method"))) return(NextMethod())
  meth <- if (attr(x, "method") == "weighting") "weighting (natural effects)" else
    "product of coefficients"
  cli::cli_h1("Mediation analysis: {meth}")
  m <- attr(x, "m")
  scale <- switch(attr(x, "outcome_type"),
                  continuous = "differences in mean outcome",
                  binary = "risk differences",
                  survival = if (attr(x, "method") == "weighting") "risk differences at each time" else
                    "cumulative hazard differences at each time (additive hazards)")
  se <- if (attr(x, "se") == "bootstrap") paste0("bootstrap (", attr(x, "R"), " resamples)") else
    paste0("simulation (", attr(x, "R"), " draws)")
  cli::cli_bullets(c(
    "*" = "Exposure {.field {attr(x, 'exposure')}}: {.val {attr(x, 'exposed')}} vs {.val {attr(x, 'unexposed')}}; mediator{?s} {.field {attr(x, 'mediators')}}.",
    "*" = "Effects are {scale}.",
    "*" = if (m > 1L) "{m} imputations pooled by Rubin's rules; {se} standard errors." else
      "Complete data; {se} standard errors."
  ))
  show <- as.data.frame(unclass(x))
  attributes(show) <- attributes(show)[c("names", "row.names", "class")]
  show[] <- lapply(show, function(v) if (is.numeric(v)) signif(v, 3) else v)
  cli::cli_text("")
  print(show, row.names = FALSE)
  invisible(x)
}

#' @export
tidy.mi_mediation <- function(x, ...) {
  out <- as.data.frame(unclass(x))
  attributes(out) <- attributes(out)[c("names", "row.names", "class")]
  dplyr::as_tibble(out)
}
