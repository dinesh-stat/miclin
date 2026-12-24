#' Outcome models with a variance that accounts for the propensity score
#'
#' The standard errors of [mi_model()] after matching or weighting treat the
#' weights as known. `mi_bootstrap()` fits the same outcome model with a
#' variance that also reflects the estimation of the propensity score, in
#' one of two ways:
#'
#' * `"mestimation"`: M-estimation (stacked estimating equations of the
#'   propensity score and outcome models) with [WeightIt::glm_weightit()] or
#'   [WeightIt::coxph_weightit()]. Fast and exact in large samples; available
#'   for weighting with methods that store their estimating equations (such
#'   as `"glm"`, `"cbps"`, `"ebal"`), and only when the weights were not
#'   truncated or restricted afterwards. It needs 'WeightIt' 2.2.0 or later:
#'   earlier versions treat the weights of Cox models as fixed or compute
#'   their M-estimation variance incorrectly, and have known errors in the
#'   M-estimation variance of some weighting methods. Each fit is checked to
#'   have used the M-estimation variance (`vcov_type = "asympt"`); otherwise
#'   `mi_bootstrap()` stops.
#' * `"bootstrap"`: a nonparametric bootstrap of the whole propensity score
#'   and outcome pipeline. In each imputed dataset, patients are resampled
#'   `R` times; in every resample the matching or weighting is redone with
#'   the original settings (method, estimand, truncation, restriction,
#'   caliper) and the outcome model refitted. The bootstrap variance replaces
#'   the within-imputation variance, and the estimates are pooled over
#'   imputations with Rubin's rules.
#'
#' `"auto"` (the default) uses M-estimation when available and the bootstrap
#' otherwise, with a message saying why: always for matching, for truncated
#' or restricted weights, for weighting methods without M-estimation, and
#' whenever the installed 'WeightIt' is older than 2.2.0.
#'
#' @section Number of resamples:
#' The bootstrap standard error has Monte Carlo error: its relative
#' standard error is about \eqn{1/\sqrt{2R}}{1/sqrt(2R)}, so about 2 percent
#' with the default `R = 1000` but 5 percent with `R = 200`. Use at least
#' 1000 resamples for standard errors and confidence intervals that will be
#' reported, and set `seed` so that they can be reproduced. Smaller values are fine for a
#' quick look.
#'
#' @section Run time:
#' The bootstrap refits the matching or weighting and the outcome model `R`
#' times in each imputation, so its run time grows with `R`, `m` and the
#' number of patients. As a guide, `R = 1000` takes about 9 to 10 minutes
#' per imputation at n = 50,000 for a propensity score weighted Cox model on
#' one core; `parallel = TRUE` spreads the resamples over the active
#' 'future' plan. A message gives the number of refits when it is large.
#' M-estimation needs no refits and takes seconds.
#'
#' @section Impute, then bootstrap:
#' The bootstrap resamples within each completed dataset and combines with
#' Rubin's rules ("impute, then bootstrap"; Schomaker and Heumann 2018).
#' It is valid when the imputation model is congenial with the analysis (see
#' [mi_recommend()]) and costs `m * R` analyses. The alternative, "bootstrap,
#' then impute" (resample the incomplete data and impute each resample),
#' is more robust to an uncongenial imputation model but costs `R`
#' complete imputations; run it yourself by resampling the data, calling
#' [mi_impute()] and then this pipeline on each resample.
#'
#' @section Reproducibility:
#' With `seed`, every resample gets its own seed drawn once at the start, so
#' results are the same with `parallel = TRUE` (which uses
#' `future.apply::future_lapply()` with the active `future` plan) and
#' without. The random number stream of the session is saved and restored.
#'
#' @param x A result of [mi_match()] or [mi_weight()], on imputed or
#'   complete data.
#' @param formula Outcome model formula, as in [mi_model()].
#' @param family `"cox"`, `"logistic"`, `"linear"` or `"poisson"`.
#' @param method `"auto"`, `"mestimation"` or `"bootstrap"`.
#' @param R Number of bootstrap resamples per imputation (default 1000;
#'   see "Number of resamples").
#' @param seed Seed for the resamples.
#' @param parallel Run the resamples with `future.apply`?
#' @return An `mi_pooled` object (also for complete data, with `m = 1`), as
#'   from [mi_model()], whose pooled variance includes the propensity score
#'   estimation; `bootstrap = TRUE`, `variance` describes the method and
#'   `R` the number of resamples. [generics::tidy()],
#'   [gtsummary::tbl_regression()] and [mi_report()] use it and say how the
#'   variance was obtained.
#' @references Schomaker M, Heumann C (2018). Bootstrap inference when
#'   using multiple imputation. *Statistics in Medicine* 37, 2252-2266.
#'
#'   Greifer N (2024). WeightIt: Weighting for covariate balance in
#'   observational studies. R package.
#' @export
#' @examples
#' cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
#' w <- mi_weight(cc, treated ~ age + sex + diabetes + stage)
#' # R only matters if M-estimation is not available; it is kept small here.
#' fit <- mi_bootstrap(w, survival::Surv(time, event) ~ treated, R = 50, seed = 1)
#' tidy(fit)
#' \donttest{
#' m <- mi_match(cc, treated ~ age + sex + diabetes + stage)
#' mi_bootstrap(m, survival::Surv(time, event) ~ treated, R = 50, seed = 1)
#' }
mi_bootstrap <- function(x, formula, family = c("cox", "logistic", "linear", "poisson"),
                         method = c("auto", "mestimation", "bootstrap"),
                         R = 1000L, seed = NULL, parallel = FALSE) {
  check_causal(x)
  family <- rlang::arg_match(family)
  method <- rlang::arg_match(method)
  if (!inherits(formula, "formula") || length(formula) != 3L) {
    cli::cli_abort("{.arg formula} must be a two-sided formula.")
  }
  check_count(R, "R", min = 2L)
  info <- causal_info(x)
  m <- n_imputations(x)
  models <- if (is_mi_causal(x)) x$models else list(x)
  why_not <- mestimation_blocker(info, models, family)
  if (method == "auto") {
    method <- if (is.null(why_not)) "mestimation" else "bootstrap"
    if (!is.null(why_not)) {
      cli::cli_inform(c("i" = "Using the bootstrap ({R} resamples per imputation): M-estimation is not available because {why_not}."))
    }
  }
  if (method == "mestimation" && !is.null(why_not)) {
    cli::cli_abort(c("M-estimation is not available here: {why_not}.",
                     "i" = "Use {.code method = \"bootstrap\"}."))
  }
  if (parallel) rlang::check_installed("future.apply", reason = "for `parallel = TRUE`.")
  n_pat <- length(models[[1]]$weights)
  if (method == "bootstrap" && as.numeric(n_pat) * R * m >= 1e7) {
    cli::cli_inform(c("i" = "The bootstrap refits the analysis {R * m} times \\
                       ({R} resamples x {m} imputation{?s}, n = {n_pat}); this can take \\
                       several minutes per imputation (about 10 at n = 50,000 and R = 1000)."))
  }

  genv <- globalenv()
  old_seed <- if (exists(".Random.seed", genv, inherits = FALSE)) get(".Random.seed", genv) else NULL
  on.exit({
    if (is.null(old_seed)) {
      if (exists(".Random.seed", genv, inherits = FALSE)) rm(".Random.seed", envir = genv)
    } else {
      assign(".Random.seed", old_seed, envir = genv)
    }
  }, add = TRUE)
  if (!is.null(seed)) set.seed(seed)
  seeds <- matrix(sample.int(.Machine$integer.max, m * R), nrow = m)

  per <- lapply(seq_len(m), function(i) {
    if (method == "mestimation") {
      mest_one(x, i, models[[i]], formula, family)
    } else {
      boot_one(x, i, info, formula, family, seeds[i, ], parallel)
    }
  })
  terms <- names(per[[1]]$coef)
  q <- matrix(vapply(per, function(p) p$coef[terms], numeric(length(terms))), ncol = m)
  u <- matrix(vapply(per, function(p) p$var[terms], numeric(length(terms))), ncol = m)
  n <- mean(vapply(per, function(p) p$n, numeric(1)))
  pooled <- build_mipo(terms, q, u, dfcom = max(n - length(terms), 1))

  variance <- if (method == "mestimation") {
    "M-estimation (sandwich) standard errors that account for estimating the propensity score"
  } else {
    paste0("bootstrap standard errors (", R, " resamples per imputation, ",
           "propensity score re-estimated in each)")
  }
  out <- list(variance = variance, m = m,
              approach = if (m > 1L) info$approach else NA_character_,
              estimand = info$estimand, estimand_label = estimand_label(x),
              design = info$type, family = family, treatment = info$treatment,
              reference = if (isTRUE(info$multi)) info$levels[1],
              formula = formula, cause = NULL, n = n, method = info$method,
              imputed = is_mi_causal(x), bootstrap = TRUE,
              variance_method = method, R = if (method == "bootstrap") R,
              fits = mice::as.mira(lapply(per, function(p) p$fit)),
              pooled = pooled)
  class(out) <- "mi_pooled"
  out
}

# Why M-estimation cannot be used, or NULL.
mestimation_blocker <- function(info, models, family = "cox") {
  if (info$type != "weighting") return("it needs weighting, not matching")
  if (!all(vapply(models, function(w) !is.null(attr(w, "Mparts")), logical(1)))) {
    return(paste0("the weighting method \"", info$method, "\" does not support it"))
  }
  if (!is.null(info$truncate) || !is.null(info$trim)) return("the weights were truncated")
  if (!is.null(info$restrict)) return("the propensity score range was restricted")
  if (weightit_version() < "2.2.0") {
    return(paste0("it needs 'WeightIt' 2.2.0 or later (installed: ",
                  weightit_version(), "); earlier versions treat the weights ",
                  "of Cox models as fixed or compute some M-estimation ",
                  "variances incorrectly"))
  }
  NULL
}

mest_one <- function(x, i, w, formula, family) {
  d <- causal_data(x, i, all = TRUE)
  environment(formula) <- environment()
  fit <- if (family == "cox") {
    WeightIt::coxph_weightit(formula, data = d, weightit = w)
  } else {
    fam <- switch(family, logistic = stats::binomial(), linear = stats::gaussian(),
                  poisson = stats::poisson())
    WeightIt::glm_weightit(formula, data = d, weightit = w, family = fam)
  }
  if (!identical(fit$vcov_type, "asympt")) {
    used <- if (is.null(fit$vcov_type)) "an unrecorded" else paste0("a \"", fit$vcov_type, "\"")
    cli::cli_abort(c("'WeightIt' used {used} variance, not the M-estimation variance that accounts for estimating the propensity score.",
                     "i" = "Use {.code method = \"bootstrap\"}."))
  }
  b <- stats::coef(fit)
  list(fit = fit, coef = b, var = diag(stats::vcov(fit))[names(b)], n = nrow(d))
}

weightit_version <- function() utils::packageVersion("WeightIt")

# Data before matching or weighting for imputation i.
pre_ps_data <- function(x, i, info) {
  if (is_mi_causal(x)) {
    d <- mice::complete(x$object, action = i)
    return(d[, !is_helper_col(names(d)), drop = FALSE])
  }
  causal_base_data(x)
}

# Redo the matching or weighting of x on new data, with the same settings.
redo_ps <- function(d, info) {
  # The overlap warning was given for the original data; not once per resample.
  quiet_ps <- function(expr) {
    withCallingHandlers(expr, miclin_extreme_ps = function(w) invokeRestart("muffleWarning"))
  }
  quiet_ps(suppressMessages(if (info$type == "weighting") {
    # A multi-arm ATT needs its focal arm again; a binary treatment is
    # already coded 0/1 in d.
    cont <- isTRUE(info$continuous)
    args <- c(list(d, info$formula, method = info$method, estimand = info$estimand,
                   stabilize = if (cont) NULL else info$stabilize, trim = info$trim,
                   restrict = info$restrict,
                   treated_level = if (isTRUE(info$multi)) info$treated,
                   continuous = cont), info$args)
    w <- do.call(mi_weight, args)
    tr <- info$truncate
    if (!is.null(tr) && is.null(info$trim)) {
      w <- apply_trim(w, trim_spec(tr$upper, tr$lower, tr$type, tr$by_arm))
    }
    w
  } else {
    do.call(mi_match, c(list(d, info$formula, method = info$method, estimand = info$estimand,
                             ratio = info$ratio %||% 1, caliper = info$caliper,
                             replace = isTRUE(info$replace)), info$args))
  }))
}

# Point estimate of the outcome model on a matched or weighted object.
outcome_coef <- function(obj, formula, family, i = 1L) {
  d <- causal_data(obj, i)
  d <- d[d$weights > 0, , drop = FALSE]
  d$.row <- seq_len(nrow(d))
  fit <- suppressWarnings(fit_model(d, formula, family = family, weighted = TRUE,
                                    cluster = NULL, robust = FALSE, ties = "efron",
                                    cause = NULL))
  list(fit = fit, coef = stats::coef(fit), n = nrow(d))
}

boot_one <- function(x, i, info, formula, family, seeds, parallel) {
  d <- pre_ps_data(x, i, info)
  point <- outcome_coef(x, formula, family, i = i)
  one <- function(s) {
    set.seed(s)
    db <- d[sample.int(nrow(d), replace = TRUE), , drop = FALSE]
    rownames(db) <- NULL
    tryCatch(suppressWarnings(outcome_coef(redo_ps(db, info), formula, family)$coef),
             error = function(e) rep(NA_real_, length(point$coef)))
  }
  reps <- if (parallel) {
    future.apply::future_lapply(seeds, one, future.seed = NULL)
  } else {
    lapply(seeds, one)
  }
  reps <- do.call(rbind, reps)
  ok <- stats::complete.cases(reps)
  if (sum(ok) < 2L) {
    err <- tryCatch({
      set.seed(seeds[1])
      db <- d[sample.int(nrow(d), replace = TRUE), , drop = FALSE]
      outcome_coef(redo_ps(db, info), formula, family)
      NULL
    }, error = function(e) conditionMessage(e))
    cli::cli_abort(c(
      "{sum(!ok)} of {length(seeds)} bootstrap resamples failed in imputation {i}; \\
       no variance can be computed.",
      "x" = if (!is.null(err)) "First failure: {err}"
    ))
  }
  if (sum(ok) < 0.9 * length(seeds)) {
    cli::cli_warn("{sum(!ok)} of {length(seeds)} bootstrap resample{?s} failed in imputation {i}; \\
                   the variance uses the other {sum(ok)}.")
  }
  v <- apply(reps[ok, , drop = FALSE], 2, stats::var)
  names(v) <- names(point$coef)
  list(fit = point$fit, coef = point$coef, var = v, n = point$n)
}

# A mice "mipo" object from estimates q and within variances u (terms x m),
# pooled by Rubin's rules with Barnard-Rubin degrees of freedom.
build_mipo <- function(terms, q, u, dfcom) {
  m <- ncol(q)
  rows <- lapply(seq_along(terms), function(j) {
    if (m == 1L) {
      return(data.frame(estimate = q[j, 1], ubar = u[j, 1], b = 0, t = u[j, 1],
                        dfcom = dfcom, df = dfcom, riv = 0, lambda = 0, fmi = 0))
    }
    p <- mice::pool.scalar(q[j, ], u[j, ], n = dfcom + 1, k = 1)
    data.frame(estimate = p$qbar, ubar = p$ubar, b = p$b, t = p$t, dfcom = dfcom,
               df = p$df, riv = p$r, lambda = (1 + 1 / m) * p$b / p$t, fmi = p$fmi)
  })
  pooled <- cbind(data.frame(term = factor(terms, levels = terms), m = m),
                  do.call(rbind, rows))
  structure(list(call = match.call(), m = m, pooled = pooled), class = "mipo")
}
