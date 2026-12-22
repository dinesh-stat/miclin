#' G-computation and augmented IPW, pooled over imputations
#'
#' `mi_gcomp()` estimates a marginal treatment effect by g-computation
#' (standardization): an outcome model is fitted, the outcome of every
#' patient in the target population is predicted with the treatment set to
#' treated and to control, and the predictions are averaged. `mi_aipw()`
#' adds a propensity score model and combines the two in the augmented
#' inverse probability weighted (doubly robust) estimator, which is
#' consistent when either model is correct.
#'
#' On imputed data (a `mids` or `mi_mids`) the estimator is applied to each
#' completed data set and the estimates are pooled with Rubin's rules, with
#' the Barnard-Rubin degrees of freedom; on a data frame it is applied once.
#'
#' Results are given as the mean outcome (risk, for a binary outcome) under
#' each treatment and as contrasts: the difference, the ratio and, for a
#' logistic outcome model, the odds ratio. Ratios are pooled and given
#' confidence limits on the log scale.
#'
#' @section Estimands:
#' * `"ATE"`: the effect in the whole sample.
#' * `"ATT"`: in the treated. g-computation averages the predictions over the
#'   treated; AIPW uses the observed outcomes of the treated and an
#'   augmented weighted estimate of their mean outcome under control.
#' * `"ATC"`: in the controls, symmetrically.
#'
#' @section Standard errors:
#' * `"influence"` (the default): the empirical variance of the influence
#'   function. For g-computation it includes the estimation of the outcome
#'   model (a sandwich variance of the GLM coefficients, propagated by the
#'   delta method), so it is valid also when the outcome model is
#'   misspecified. For AIPW it is the usual variance of the efficient
#'   influence function, which treats the propensity score as known; this is
#'   conservative for the ATE when both models are correct.
#' * `"bootstrap"`: patients are resampled `R` times in each completed data
#'   set and both models are refitted; the bootstrap variance is the
#'   within-imputation variance in Rubin's rules. The random number stream
#'   of the session is saved and restored.
#'
#' For survival outcomes use [mi_gcomp_surv()] and [mi_aipw_surv()]
#' (adjusted curves, risk differences and RMST), or [mi_surv_contrast()]
#' and [mi_rmst()] after [mi_weight()].
#'
#' @param x A data frame, or a `mids` or `mi_mids` object.
#' @param formula Outcome model formula, `outcome ~ treatment + covariates`.
#'   Interactions with the treatment are allowed.
#' @param treatment Name of the treatment column. For `mi_aipw()` it is
#'   taken from the left side of `ps_formula` when not given.
#' @param ps_formula For `mi_aipw()`: propensity score model
#'   `treatment ~ covariates`, fitted by logistic regression.
#' @param family Outcome model: `"logistic"` (binary outcome), `"linear"` or
#'   `"poisson"` (counts). For counts over unequal follow-up, put the log
#'   follow-up in the formula as `offset(log(time))`: predictions under each
#'   arm then use each patient's observed offset, so the arm means are
#'   expected counts per patient over the observed follow-up; divided by the
#'   mean follow-up they are events per unit of person-time. The ratio is
#'   the same either way.
#' @param estimand `"ATE"`, `"ATT"` or `"ATC"`.
#' @param se `"influence"` or `"bootstrap"`; see "Standard errors".
#' @param R Number of bootstrap resamples per imputation.
#' @param seed Seed for the bootstrap.
#' @param treated_level The treated arm, needed when the treatment is not
#'   0/1 or logical, as in [mi_weight()].
#' @param trim_ps For `mi_aipw()`: propensity scores are bounded to
#'   `[trim_ps, 1 - trim_ps]` to avoid extreme weights.
#' @param conf.level Confidence level.
#' @return An object of class `"mi_effect"`: a data frame with one row per
#'   quantity (`"mean_treated"`, `"mean_control"`, `"difference"`, `"ratio"`
#'   and, for logistic models, `"odds_ratio"`) and columns `estimate`,
#'   `std.error` (on the log scale for ratios), `df`, `conf.low`,
#'   `conf.high` and `p.value` (for contrasts, against no effect). The
#'   per-imputation estimates are in the attribute `"per_imputation"`.
#' @references Robins JM, Rotnitzky A, Zhao LP (1994). Estimation of
#'   regression coefficients when some regressors are not always observed.
#'   *Journal of the American Statistical Association* 89, 846-866.
#'
#'   Snowden JM, Rose S, Mortimer KM (2011). Implementation of G-computation
#'   on a simulated data set. *American Journal of Epidemiology* 173,
#'   731-738.
#' @export
#' @examples
#' cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
#' cc$event3 <- as.integer(cc$event == 1 & cc$time <= 3)
#' mi_gcomp(cc, event3 ~ treated + age + sex + diabetes + stage,
#'          treatment = "treated")
#' mi_aipw(cc, event3 ~ treated + age + sex + diabetes + stage,
#'         ps_formula = treated ~ age + sex + diabetes + stage)
#' \donttest{
#' d <- miclin_cohort
#' d$event3 <- as.integer(d$event == 1 & d$time <= 3)
#' imp <- mi_impute(d, treatment = "treated", outcome = "event3",
#'                  exclude = c("time", "event"), id = "id",
#'                  m_rule = "fixed", m = 5, seed = 1, check = FALSE)
#' mi_aipw(imp, event3 ~ treated + age + sex + bmi + diabetes + stage + egfr,
#'         ps_formula = treated ~ age + sex + bmi + diabetes + stage + egfr,
#'         estimand = "ATT")
#' }
mi_gcomp <- function(x, formula, treatment,
                     family = c("logistic", "linear", "poisson"),
                     estimand = c("ATE", "ATT", "ATC"),
                     se = c("influence", "bootstrap"), R = 200L, seed = NULL,
                     treated_level = NULL, conf.level = 0.95) {
  family <- rlang::arg_match(family)
  estimand <- rlang::arg_match(estimand)
  se <- rlang::arg_match(se)
  if (missing(treatment) || !is.character(treatment) || length(treatment) != 1L) {
    cli::cli_abort("{.arg treatment} must be the name of the treatment column.")
  }
  effect_estimate(x, formula, treatment, ps_formula = NULL, family = family,
                  estimand = estimand, method = "gcomp", se = se, R = R,
                  seed = seed, treated_level = treated_level, trim_ps = 0,
                  conf.level = conf.level)
}

#' @rdname mi_gcomp
#' @export
mi_aipw <- function(x, formula, ps_formula, treatment = NULL,
                    family = c("logistic", "linear", "poisson"),
                    estimand = c("ATE", "ATT", "ATC"),
                    se = c("influence", "bootstrap"), R = 200L, seed = NULL,
                    treated_level = NULL, trim_ps = 0.01, conf.level = 0.95) {
  family <- rlang::arg_match(family)
  estimand <- rlang::arg_match(estimand)
  se <- rlang::arg_match(se)
  if (missing(ps_formula) || !inherits(ps_formula, "formula") || length(ps_formula) != 3L) {
    cli::cli_abort("{.arg ps_formula} must be a formula {.code treatment ~ covariates}.")
  }
  ps_trt <- all.vars(ps_formula[[2]])
  treatment <- treatment %||% ps_trt[1]
  if (length(ps_trt) != 1L || !identical(ps_trt, treatment)) {
    cli::cli_abort("The left side of {.arg ps_formula} must be the treatment {.val {treatment}}.")
  }
  if (!is.numeric(trim_ps) || length(trim_ps) != 1L || trim_ps < 0 || trim_ps >= 0.5) {
    cli::cli_abort("{.arg trim_ps} must be a number in [0, 0.5).")
  }
  effect_estimate(x, formula, treatment, ps_formula = ps_formula, family = family,
                  estimand = estimand, method = "aipw", se = se, R = R,
                  seed = seed, treated_level = treated_level, trim_ps = trim_ps,
                  conf.level = conf.level)
}

effect_estimate <- function(x, formula, treatment, ps_formula, family, estimand,
                            method, se, R, seed, treated_level, trim_ps,
                            conf.level, call = rlang::caller_env()) {
  if (is_causal(x)) {
    cli::cli_abort(c(
      "{.arg x} must be a data frame or imputed data, not a matched or weighted object.",
      "i" = "g-computation and AIPW model the outcome (and the propensity score) themselves."
    ), call = call)
  }
  if (!is.data.frame(x) && !mice::is.mids(x)) {
    cli::cli_abort("{.arg x} must be a data frame or a {.cls mids} object.", call = call)
  }
  if (!inherits(formula, "formula") || length(formula) != 3L) {
    cli::cli_abort("{.arg formula} must be a two-sided formula {.code outcome ~ treatment + covariates}.",
                   call = call)
  }
  if (!treatment %in% all.vars(formula[[3]])) {
    cli::cli_abort("The treatment {.val {treatment}} must be on the right of {.arg formula}.",
                   call = call)
  }
  if (se == "bootstrap") check_count(R, "R", min = 2L, call = call)
  # Recode the treatment to 0/1 once, in the observed data.
  tc <- code_treatment(x, stats::as.formula(paste(treatment, "~ 1")), treated_level,
                       call = call)
  x <- tc$data
  m <- n_imputations(x)
  conf.level <- check_conf_level(conf.level, call = call)

  seeds <- NULL
  if (se == "bootstrap") {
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
  }

  events <- vector("list", m)
  per <- lapply(seq_len(m), function(i) {
    d <- if (mice::is.mids(x)) mice::complete(x, action = i) else x
    vars <- unique(c(all.vars(formula), if (!is.null(ps_formula)) all.vars(ps_formula)))
    check_columns(vars, d, "formula", call = call)
    if (anyNA(d[, vars, drop = FALSE])) {
      cli::cli_abort(c(
        "The model variables have missing values{if (m > 1L) paste0(' in imputation ', i) else ''}.",
        "i" = "Impute them first with {.fn mi_impute}."
      ), call = call)
    }
    d <- d[, vars, drop = FALSE]
    events[[i]] <<- arm_events(d, formula, treatment, family)
    est <- effect_one(d, formula, treatment, ps_formula, family, estimand, method,
                      trim_ps, call = call)
    if (se == "bootstrap" && !all(is.na(est$q))) {
      boots <- t(vapply(seq_len(R), function(r) {
        b <- d[sample.int(nrow(d), replace = TRUE), , drop = FALSE]
        res <- tryCatch(suppressWarnings(
          effect_one(b, formula, treatment, ps_formula, family, estimand, method,
                     trim_ps, call = call, quiet = TRUE)$q),
                        error = function(e) rep(NA_real_, length(est$q)))
        res
      }, numeric(length(est$q))))
      ok <- stats::complete.cases(boots)
      if (sum(ok) < 2L) {
        cli::cli_abort("The bootstrap failed in almost every resample.", call = call)
      }
      est$u <- apply(boots[ok, , drop = FALSE], 2, stats::var)
    }
    est
  })

  sparse_arm_events(events, treatment, call = call)
  q <- do.call(rbind, lapply(per, function(p) p$q))
  u <- do.call(rbind, lapply(per, function(p) p$u))
  n <- per[[1]]$n
  dfcom <- max(1, n - per[[1]]$p)
  out <- pool_effects(q, u, m, dfcom, conf.level, family)
  per_imp <- as.data.frame(q)
  per_imp$imputation <- seq_len(m)
  structure(out, class = c("mi_effect", "data.frame"), method = method,
            estimand = estimand, family = family, se = se, R = if (se == "bootstrap") R,
            m = m, n = n, treatment = treatment, treated = tc$treated,
            control = tc$control, per_imputation = per_imp,
            conf.level = conf.level)
}

check_conf_level <- function(conf.level, call = rlang::caller_env()) {
  if (!is.numeric(conf.level) || length(conf.level) != 1L || conf.level <= 0 ||
      conf.level >= 1) {
    cli::cli_abort("{.arg conf.level} must be a number between 0 and 1.", call = call)
  }
  conf.level
}

# Estimates in one data set, on the analysis scale (means, difference, log
# ratio, log odds ratio), with their influence-function variances.
effect_one <- function(d, formula, treatment, ps_formula, family, estimand, method,
                       trim_ps, call, quiet = FALSE) {
  a <- d[[treatment]]
  if (length(unique(a)) != 2L) {
    cli::cli_abort("Both treatment arms must be present.", call = call)
  }
  ev <- arm_events(d, formula, treatment, family)
  if (!is.null(ev) && any(ev == 0)) {
    # No events in an arm: the contrast is not estimable.
    qn <- c("mean_treated", "mean_control", "difference", "log_ratio",
            if (family == "logistic") "log_odds_ratio")
    na <- stats::setNames(rep(NA_real_, length(qn)), qn)
    return(list(q = na, u = na, n = nrow(d), p = NA_integer_))
  }
  fam <- switch(family, logistic = stats::binomial(), linear = stats::gaussian(),
                poisson = stats::poisson())
  environment(formula) <- environment()
  fit <- glm_noting(stats::glm(formula, family = fam, data = d), "outcome model",
                    quiet, call)
  if (!fit$converged) {
    cli::cli_warn("The outcome model did not converge.", call = call)
  }
  y <- fit$y
  n <- length(y)
  X <- stats::model.matrix(fit)
  b <- stats::coef(fit)
  keep <- !is.na(b)
  X <- X[, keep, drop = FALSE]
  b <- b[keep]
  tt <- stats::delete.response(stats::terms(fit))
  # An offset (such as log follow-up in a Poisson model of counts) is part
  # of every linear predictor: predictions are on the observed offset.
  off_of <- function(mf) {
    o <- stats::model.offset(mf)
    if (is.null(o)) rep(0, nrow(mf)) else o
  }
  off <- off_of(stats::model.frame(fit))
  design_at <- function(level) {
    nd <- d
    nd[[treatment]] <- level
    mf <- stats::model.frame(tt, nd, xlev = fit$xlevels)
    list(X = stats::model.matrix(tt, mf)[, keep, drop = FALSE], off = off_of(mf))
  }
  D1 <- design_at(1)
  D0 <- design_at(0)
  X1 <- D1$X
  X0 <- D0$X
  linkinv <- fam$linkinv
  mu.eta <- fam$mu.eta
  eta1 <- drop(X1 %*% b) + D1$off
  eta0 <- drop(X0 %*% b) + D0$off
  eta <- drop(X %*% b) + off
  mu1 <- linkinv(eta1)
  mu0 <- linkinv(eta0)
  mu <- linkinv(eta)
  target <- switch(estimand, ATE = rep(TRUE, n), ATT = a == 1, ATC = a == 0)
  pt <- mean(target)

  if (method == "gcomp") {
    psi1 <- mean(mu1[target])
    psi0 <- mean(mu0[target])
    # Influence of the GLM coefficients (canonical links: score x (y - mu)).
    w <- mu.eta(eta)^2 / fam$variance(mu)
    bread <- solve(crossprod(X * sqrt(w)) / n)
    score <- X * ((y - mu) * mu.eta(eta) / fam$variance(mu))
    if_beta <- score %*% bread
    g1 <- colMeans(X1[target, , drop = FALSE] * mu.eta(eta1[target])) * 1
    g0 <- colMeans(X0[target, , drop = FALSE] * mu.eta(eta0[target]))
    if1 <- target * (mu1 - psi1) / pt + drop(if_beta %*% g1)
    if0 <- target * (mu0 - psi0) / pt + drop(if_beta %*% g0)
  } else {
    environment(ps_formula) <- environment()
    psfit <- glm_noting(stats::glm(ps_formula, family = stats::binomial(), data = d),
                        "propensity score model", quiet, call)
    e <- stats::fitted(psfit)
    e <- pmin(pmax(e, trim_ps), 1 - trim_ps)
    if (estimand == "ATE") {
      phi1 <- mu1 + a * (y - mu1) / e
      phi0 <- mu0 + (1 - a) * (y - mu0) / (1 - e)
      psi1 <- mean(phi1)
      psi0 <- mean(phi0)
      if1 <- phi1 - psi1
      if0 <- phi0 - psi0
    } else if (estimand == "ATT") {
      psi1 <- sum(a * y) / sum(a)
      phi0 <- a * mu0 + (1 - a) * e / (1 - e) * (y - mu0)
      psi0 <- sum(phi0) / sum(a)
      if1 <- a * (y - psi1) / pt
      if0 <- (phi0 - a * psi0) / pt
    } else {
      psi0 <- sum((1 - a) * y) / sum(1 - a)
      phi1 <- (1 - a) * mu1 + a * (1 - e) / e * (y - mu1)
      psi1 <- sum(phi1) / sum(1 - a)
      if0 <- (1 - a) * (y - psi0) / pt
      if1 <- (phi1 - (1 - a) * psi1) / pt
    }
  }
  q <- c(mean_treated = psi1, mean_control = psi0, difference = psi1 - psi0)
  ifs <- cbind(if1, if0, if1 - if0)
  if (all(c(psi1, psi0) > 0)) {
    q <- c(q, log_ratio = log(psi1 / psi0))
    ifs <- cbind(ifs, if1 / psi1 - if0 / psi0)
  } else {
    q <- c(q, log_ratio = NA_real_)
    ifs <- cbind(ifs, NA_real_)
  }
  if (family == "logistic") {
    ok <- all(c(psi1, psi0) > 0 & c(psi1, psi0) < 1)
    q <- c(q, log_odds_ratio = if (ok) stats::qlogis(psi1) - stats::qlogis(psi0) else NA_real_)
    ifs <- cbind(ifs, if (ok) if1 / (psi1 * (1 - psi1)) - if0 / (psi0 * (1 - psi0)) else NA_real_)
  }
  u <- colSums(ifs^2) / n^2
  names(u) <- names(q)
  list(q = q, u = u, n = n, p = ncol(X) + if (method == "aipw") 1L else 0L)
}

# Run a glm and pass on its warnings (such as fitted probabilities of 0 or 1,
# a sign of separation) as warnings that name the model.
glm_noting <- function(expr, what, quiet, call) {
  msgs <- character()
  fit <- withCallingHandlers(expr, warning = function(w) {
    msgs <<- c(msgs, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  if (!quiet && length(msgs)) {
    msgs <- unique(msgs)
    sep <- any(grepl("numerically 0 or 1", msgs))
    cli::cli_warn(c(
      "The {what} gave {cli::qty(length(msgs))}warning{?s}: {msgs}.",
      "i" = if (sep) "Fitted probabilities of 0 or 1 suggest separation: estimates may be unstable."
    ), call = call)
  }
  fit
}

# Number of events (outcome > 0) in each arm; NULL for linear outcomes.
arm_events <- function(d, formula, treatment, family) {
  if (family == "linear") return(NULL)
  y <- d[[all.vars(formula[[2]])[1]]]
  if (is.factor(y)) y <- as.integer(y) - 1L
  a <- d[[treatment]]
  c(treated = sum(y[a == 1] > 0), control = sum(y[a == 0] > 0))
}

sparse_arm_events <- function(events, treatment, call) {
  events <- Filter(Negate(is.null), events)
  if (!length(events)) return(invisible())
  low <- do.call(pmin, events)
  if (any(low == 0)) {
    cli::cli_warn(c(
      "No events in the {names(low)[low == 0]} arm of {.field {treatment}}{if (length(events) > 1L) ' (in at least one imputation)' else ''}: the effect is not estimable.",
      "i" = "The estimates are reported as {.code NA}."
    ), call = call)
  } else if (any(low < 5)) {
    cli::cli_warn(c(
      "Fewer than 5 events in the {names(low)[low < 5]} arm of {.field {treatment}} ({low[low < 5]}).",
      "i" = "The estimates are unstable and their intervals unreliable."
    ), call = call)
  }
  invisible()
}

# Rubin's rules for each quantity; ratios on the log scale.
pool_effects <- function(q, u, m, dfcom, conf.level, family) {
  qn <- colnames(q)
  rows <- lapply(qn, function(k) {
    qk <- q[, k]
    uk <- u[, k]
    if (anyNA(qk) || anyNA(uk)) {
      return(c(estimate = NA, std.error = NA, df = NA, conf.low = NA,
               conf.high = NA, p.value = NA))
    }
    if (m == 1L) {
      qbar <- qk
      tv <- uk
      df <- Inf
    } else {
      p <- mice::pool.scalar(qk, uk, n = dfcom + 1, k = 1)
      qbar <- p$qbar
      tv <- p$t
      df <- p$df
    }
    se <- sqrt(tv)
    crit <- stats::qt(1 - (1 - conf.level) / 2, df)
    null <- if (k %in% c("difference", "log_ratio", "log_odds_ratio")) 0 else NA_real_
    p_val <- if (is.na(null)) NA_real_ else 2 * stats::pt(-abs((qbar - null) / se), df)
    est <- c(qbar, qbar - crit * se, qbar + crit * se)
    if (k %in% c("log_ratio", "log_odds_ratio")) est <- exp(est)
    c(estimate = est[1], std.error = se, df = df, conf.low = est[2],
      conf.high = est[3], p.value = p_val)
  })
  out <- as.data.frame(do.call(rbind, rows))
  names(out) <- c("estimate", "std.error", "df", "conf.low", "conf.high", "p.value")
  out <- cbind(data.frame(term = sub("^log_", "", qn), stringsAsFactors = FALSE), out)
  rownames(out) <- NULL
  out
}

#' @export
print.mi_effect <- function(x, ...) {
  what <- if (attr(x, "method") == "gcomp") "G-computation" else "Augmented IPW (doubly robust)"
  cli::cli_h1(paste(what, "estimate of the", attr(x, "estimand")))
  m <- attr(x, "m")
  se <- if (attr(x, "se") == "bootstrap") paste0("bootstrap (", attr(x, "R"), " resamples)") else
    "influence function"
  cli::cli_bullets(c(
    "*" = "Treatment {.field {attr(x, 'treatment')}}: {.val {attr(x, 'treated')}} vs {.val {attr(x, 'control')}}; {attr(x, 'family')} outcome model.",
    "*" = if (m > 1L) "{m} imputations; pooled by Rubin's rules; {se} standard errors." else
      "Complete data; {se} standard errors.",
    "i" = "Ratios are pooled on the log scale; their std.error is on that scale."
  ))
  show <- as.data.frame(unclass(x))
  attributes(show) <- attributes(show)[c("names", "row.names", "class")]
  show[] <- lapply(show, function(v) if (is.numeric(v)) signif(v, 3) else v)
  cli::cli_text("")
  print(show, row.names = FALSE)
  invisible(x)
}

#' @export
tidy.mi_effect <- function(x, ...) {
  out <- as.data.frame(unclass(x))
  attributes(out) <- attributes(out)[c("names", "row.names", "class")]
  dplyr::as_tibble(out)
}
