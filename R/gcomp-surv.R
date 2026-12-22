#' Adjusted survival curves by g-computation and augmented IPW
#'
#' `mi_gcomp_surv()` estimates the survival curve that the target population
#' would have under each treatment arm by g-computation (standardization): a
#' Cox model of the outcome is fitted, every patient's survival curve is
#' predicted with the treatment set to each arm, and the curves are
#' averaged. `mi_aipw_surv()` adds a propensity score model and a model of
#' censoring and combines them in the augmented inverse probability weighted
#' estimator, which is consistent when either the outcome model or the
#' propensity score model is correct (given a correct censoring model).
#'
#' From the adjusted curves they report, at each of `times`, the survival
#' in each arm, the risk difference (treated minus control, risk = 1 -
#' survival) and the risk ratio, and with `tau` the restricted mean survival
#' time (RMST) up to `tau` in each arm and its difference. On imputed data
#' the estimator is applied to each completed data set and pooled by Rubin's
#' rules with Barnard-Rubin degrees of freedom: survival on the
#' complementary log-log scale, the risk ratio on the log scale, and
#' differences and RMST on their own scale.
#'
#' @section Outcome model:
#' * `outcome_model = "common"` (the default): one Cox model with the
#'   treatment as a covariate, so the hazards of the arms are proportional
#'   given the covariates (unless the formula has treatment interactions).
#' * `"by_arm"`: a separate Cox model in each arm on the covariates of
#'   `formula` (the treatment is dropped), so each arm has its own baseline
#'   hazard and covariate effects.
#'
#' Ties are handled by the Breslow method and the baseline cumulative hazard
#' is the Breslow estimator, so the g-computation curve equals the average
#' of `survival::survfit(fit, newdata)` over the target population. Strata
#' are not supported (use `"by_arm"` for separate baselines by arm).
#'
#' @section Augmented IPW:
#' For arm \eqn{a}, each patient contributes
#' \deqn{\phi_i(t) = S_a(t \mid L_i)\left[1 - \frac{I(A_i = a)}{\pi_a(L_i)}
#'   \left\{\frac{\Delta_i I(T_i \le t)}{S_a(T_i \mid L_i) G(T_i^- \mid L_i)} -
#'   \int_0^{\min(t, T_i)} \frac{d\Lambda_a(u \mid L_i)}{S_a(u \mid L_i)
#'   G(u^- \mid L_i)}\right\}\right],}{phi_i(t) = S_a(t|L) [1 - I(A = a) / pi_a(L) {Delta I(T <= t) / (S_a(T|L) G(T-|L)) - integral of dLambda_a(u|L) / (S_a(u|L) G(u-|L)) up to min(t, T)}],}
#' where \eqn{S_a} and \eqn{\Lambda_a} come from the outcome model,
#' \eqn{\pi_a} from the propensity score model and \eqn{G} is the
#' probability of remaining uncensored (Bai, Tsiatis and O'Brien 2013). The
#' censoring model is Kaplan-Meier within each arm (`censoring = "km"`) or a
#' Cox model on the treatment and `censoring_formula` (`"cox"`); censoring
#' probabilities below 0.01 are bounded at 0.01, with a warning below 0.05.
#' The augmentation of the censoring process itself (the AIPCW term) is not
#' included, so the estimator needs a correct censoring model. The
#' estimated curves are not forced to be monotone or to stay in \[0, 1\]:
#' with a poor outcome model and extreme weights they may not.
#'
#' @section Estimands:
#' `"ATE"` averages over all patients, `"ATT"` over the treated and `"ATC"`
#' over the controls. For AIPW the arm of the target population uses its own
#' outcomes (with the censoring augmentation) and the other arm the
#' augmented weighted estimator with weights \eqn{e / (1 - e)} (ATT) or
#' \eqn{(1 - e) / e} (ATC). Only two arms are supported.
#'
#' @section Standard errors:
#' * `"influence"` (the default): from the influence function. For
#'   g-computation it includes the estimation of the Cox coefficients and of
#'   the Breslow baseline hazard. For AIPW the nuisance models are treated
#'   as known, as in [mi_aipw()]; this is usually slightly conservative.
#' * `"bootstrap"`: patients are resampled `R` times in each completed data
#'   set and all models refitted; the session's random number stream is
#'   saved and restored.
#'
#' `times` and `tau` must not go beyond the last follow-up time of either
#' arm in any imputation, where the curves would be extrapolated.
#'
#' @param x A data frame, or a `mids` or `mi_mids` object.
#' @param formula Outcome model `Surv(time, event) ~ treatment + covariates`,
#'   with a 0/1 event. Treatment interactions are allowed with
#'   `outcome_model = "common"`.
#' @param treatment Name of the treatment column. For `mi_aipw_surv()` it is
#'   taken from the left side of `ps_formula` when not given.
#' @param ps_formula For `mi_aipw_surv()`: propensity score model
#'   `treatment ~ covariates`, fitted by logistic regression.
#' @param times Times at which survival, the risk difference and the risk
#'   ratio are reported.
#' @param tau Optional restriction time for the RMST.
#' @param estimand `"ATE"`, `"ATT"` or `"ATC"`.
#' @param outcome_model `"common"` or `"by_arm"`; see "Outcome model".
#' @param censoring For `mi_aipw_surv()`: `"km"` or `"cox"`.
#' @param censoring_formula For `censoring = "cox"`: a one-sided formula of
#'   the covariates of the censoring model (the treatment is added). Defaults
#'   to the right side of `ps_formula`.
#' @param se `"influence"` or `"bootstrap"`.
#' @param R Number of bootstrap resamples per imputation.
#' @param seed Seed for the bootstrap.
#' @param treated_level The treated arm, needed when the treatment is not
#'   0/1 or logical, as in [mi_weight()].
#' @param trim_ps For `mi_aipw_surv()`: propensity scores are bounded to
#'   `[trim_ps, 1 - trim_ps]`.
#' @param conf.level Confidence level.
#' @return An object of class `"mi_surv_effect"`: a list with `estimates`
#'   (one row per time and quantity: `surv_treated`, `surv_control`,
#'   `risk_difference`, `risk_ratio`), `rmst` (`rmst_treated`,
#'   `rmst_control`, `rmst_difference`, or `NULL`) and `curves` (the pooled
#'   adjusted curves on a grid, with pointwise confidence limits), each with
#'   `estimate`, `std.error` (on the pooling scale), `df`, `conf.low`,
#'   `conf.high` and, for contrasts, `p.value`. It has `print()`, `tidy()`
#'   and `plot()` methods.
#' @references Bai X, Tsiatis AA, O'Brien SM (2013). Doubly-robust
#'   estimators of treatment-specific survival distributions in
#'   observational studies with stratified sampling. *Biometrics* 69,
#'   830-839.
#'
#'   Ozenne BMH, Scheike TH, Staerk L, Gerds TA (2020). On the estimation of
#'   average treatment effects with right-censored time to event outcome and
#'   competing risks. *Biometrical Journal* 62, 751-763.
#' @seealso [mi_gcomp()] for binary, continuous and count outcomes;
#'   [mi_surv_contrast()] and [mi_rmst()] for curves after matching or
#'   weighting.
#' @export
#' @examples
#' cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
#' g <- mi_gcomp_surv(cc, survival::Surv(time, event) ~ treated + age + sex + stage,
#'                    treatment = "treated", times = c(1, 3), tau = 3)
#' g
#' \donttest{
#' a <- mi_aipw_surv(cc, survival::Surv(time, event) ~ treated + age + sex + stage,
#'                   ps_formula = treated ~ age + sex + stage, times = c(1, 3))
#' a
#' if (requireNamespace("ggplot2", quietly = TRUE)) plot(a)
#' }
mi_gcomp_surv <- function(x, formula, treatment, times, tau = NULL,
                          estimand = c("ATE", "ATT", "ATC"),
                          outcome_model = c("common", "by_arm"),
                          se = c("influence", "bootstrap"), R = 200L, seed = NULL,
                          treated_level = NULL, conf.level = 0.95) {
  estimand <- rlang::arg_match(estimand)
  outcome_model <- rlang::arg_match(outcome_model)
  se <- rlang::arg_match(se)
  if (missing(treatment) || !is.character(treatment) || length(treatment) != 1L) {
    cli::cli_abort("{.arg treatment} must be the name of the treatment column.")
  }
  surv_effect_estimate(x, formula, treatment, ps_formula = NULL, times = times,
                       tau = tau, estimand = estimand, outcome_model = outcome_model,
                       method = "gcomp", censoring = "km", censoring_formula = NULL,
                       se = se, R = R, seed = seed, treated_level = treated_level,
                       trim_ps = 0, conf.level = conf.level)
}

#' @rdname mi_gcomp_surv
#' @export
mi_aipw_surv <- function(x, formula, ps_formula, treatment = NULL, times, tau = NULL,
                         estimand = c("ATE", "ATT", "ATC"),
                         outcome_model = c("common", "by_arm"),
                         censoring = c("km", "cox"), censoring_formula = NULL,
                         se = c("influence", "bootstrap"), R = 200L, seed = NULL,
                         treated_level = NULL, trim_ps = 0.01, conf.level = 0.95) {
  estimand <- rlang::arg_match(estimand)
  outcome_model <- rlang::arg_match(outcome_model)
  censoring <- rlang::arg_match(censoring)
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
  if (!is.null(censoring_formula) &&
      (!inherits(censoring_formula, "formula") || length(censoring_formula) != 2L)) {
    cli::cli_abort("{.arg censoring_formula} must be a one-sided formula {.code ~ covariates}.")
  }
  surv_effect_estimate(x, formula, treatment, ps_formula = ps_formula, times = times,
                       tau = tau, estimand = estimand, outcome_model = outcome_model,
                       method = "aipw", censoring = censoring,
                       censoring_formula = censoring_formula, se = se, R = R,
                       seed = seed, treated_level = treated_level, trim_ps = trim_ps,
                       conf.level = conf.level)
}

surv_effect_estimate <- function(x, formula, treatment, ps_formula, times, tau,
                                 estimand, outcome_model, method, censoring,
                                 censoring_formula, se, R, seed, treated_level,
                                 trim_ps, conf.level, call = rlang::caller_env()) {
  if (is_causal(x)) {
    cli::cli_abort(c(
      "{.arg x} must be a data frame or imputed data, not a matched or weighted object.",
      "i" = "Use {.fn mi_surv_contrast} or {.fn mi_rmst} after matching or weighting."
    ), call = call)
  }
  if (!is.data.frame(x) && !mice::is.mids(x)) {
    cli::cli_abort("{.arg x} must be a data frame or a {.cls mids} object.", call = call)
  }
  if (!inherits(formula, "formula") || length(formula) != 3L || !is_surv_call(formula[[2]])) {
    cli::cli_abort("{.arg formula} must be {.code Surv(time, event) ~ treatment + covariates}.",
                   call = call)
  }
  lhs_vars <- all.vars(formula[[2]])
  if (length(formula[[2]]) != 3L || length(lhs_vars) != 2L) {
    cli::cli_abort("The outcome must be {.code Surv(time, event)} (no start-stop times).",
                   call = call)
  }
  rhs_text <- paste(deparse(formula[[3]]), collapse = " ")
  if (grepl("strata\\(|cluster\\(|tt\\(", rhs_text)) {
    cli::cli_abort(c(
      "{.fn strata}, {.fn cluster} and {.fn tt} terms are not supported in {.arg formula}.",
      "i" = "Use {.code outcome_model = \"by_arm\"} for a separate baseline hazard in each arm."
    ), call = call)
  }
  if (!treatment %in% all.vars(formula[[3]])) {
    cli::cli_abort("The treatment {.val {treatment}} must be on the right of {.arg formula}.",
                   call = call)
  }
  if (!is.numeric(times) || !length(times) || anyNA(times) || any(times <= 0) ||
      any(!is.finite(times))) {
    cli::cli_abort("{.arg times} must be positive, finite numbers.", call = call)
  }
  times <- sort(unique(times))
  if (!is.null(tau) && (!is.numeric(tau) || length(tau) != 1L || is.na(tau) || tau <= 0 ||
                        !is.finite(tau))) {
    cli::cli_abort("{.arg tau} must be a single positive number.", call = call)
  }
  if (se == "bootstrap") check_count(R, "R", min = 2L, call = call)
  conf.level <- check_conf_level(conf.level, call = call)

  tc <- code_treatment(x, stats::as.formula(paste(treatment, "~ 1")), treated_level,
                       call = call)
  if (isTRUE(tc$multi)) {
    cli::cli_abort("{.fn mi_gcomp_surv} and {.fn mi_aipw_surv} support two treatment arms only.",
                   call = call)
  }
  x <- tc$data
  m <- n_imputations(x)
  cens_rhs <- if (method == "aipw") {
    censoring_formula %||% stats::as.formula(paste("~", paste(deparse(ps_formula[[3]]),
                                                               collapse = " ")))
  }
  vars <- unique(c(all.vars(formula), if (!is.null(ps_formula)) all.vars(ps_formula),
                   if (!is.null(cens_rhs)) all.vars(cens_rhs)))

  datas <- lapply(seq_len(m), function(i) {
    d <- if (mice::is.mids(x)) mice::complete(x, action = i) else x
    check_columns(vars, d, "formula", call = call)
    if (anyNA(d[, vars, drop = FALSE])) {
      cli::cli_abort(c(
        "The model variables have missing values{if (m > 1L) paste0(' in imputation ', i) else ''}.",
        "i" = "Impute them first with {.fn mi_impute}."
      ), call = call)
    }
    d <- d[, vars, drop = FALSE]
    check_surv_data(d, formula, "cox", call = call)
    d
  })

  # Follow-up and events by arm, over imputations.
  arm_info <- lapply(datas, function(d) {
    y <- surv_outcome(d, formula)
    a <- d[[treatment]]
    c(last1 = max(y$time[a == 1]), last0 = max(y$time[a == 0]),
      ev1 = sum(y$status[a == 1]), ev0 = sum(y$status[a == 0]))
  })
  arm_info <- do.call(rbind, arm_info)
  if (any(arm_info[, c("ev1", "ev0")] == 0)) {
    cli::cli_abort("An arm of {.field {treatment}} has no events{if (m > 1L) ' in at least one imputation' else ''}: the curves are not estimable.",
                   call = call)
  }
  sparse_arm_events(lapply(seq_len(m), function(i) {
    c(treated = arm_info[i, "ev1"], control = arm_info[i, "ev0"])
  }), treatment, call = call)
  last <- min(arm_info[, c("last1", "last0")])
  beyond <- c(times, tau)[c(times, tau) > last]
  if (length(beyond)) {
    cli::cli_abort(c(
      "{.arg times} or {.arg tau} goes beyond the follow-up of an arm.",
      "x" = "The shortest per-arm follow-up is {signif(last, 4)}; the curves would be \\
             extrapolated past it."
    ), call = call)
  }
  grid <- sort(unique(c(seq(0, last, length.out = 101)[-1], times)))

  spec <- list(formula = formula, treatment = treatment, ps_formula = ps_formula,
               estimand = estimand, outcome_model = outcome_model, method = method,
               censoring = censoring, cens_rhs = cens_rhs, trim_ps = trim_ps,
               times = times, tau = tau, grid = grid)

  per <- with_kept_seed(if (se == "bootstrap") seed else NULL, lapply(seq_len(m), function(i) {
    d <- datas[[i]]
    est <- surv_effect_one(d, spec, quiet = FALSE, call = call)
    if (se == "bootstrap") {
      reps <- boot_reps(nrow(d), R, function(idx) {
        surv_effect_one(d[idx, , drop = FALSE], spec, quiet = TRUE, call = call,
                        need_if = FALSE)$q
      }, k = length(est$q), what = if (m > 1L) paste("in imputation", i), call = call)
      est$u <- apply(reps, 2, stats::var, na.rm = TRUE)
    }
    est
  }))

  q <- do.call(rbind, lapply(per, function(p) p$q))
  u <- do.call(rbind, lapply(per, function(p) p$u))
  n <- nrow(datas[[1]])
  dfcom <- max(1, n - per[[1]]$p)
  key <- per[[1]]$key
  pooled <- pool_scaled(q, u, scale = key$scale, null = key$null, dfcom = dfcom,
                        conf.level = conf.level)
  pooled <- cbind(key[, c("part", "time", "term")], pooled)
  pooled$p.value[!key$contrast] <- NA_real_
  rownames(pooled) <- NULL
  part <- function(p) {
    out <- pooled[pooled$part == p, setdiff(names(pooled), "part"), drop = FALSE]
    rownames(out) <- NULL
    out
  }
  curves <- part("curve")
  curves$arm <- ifelse(curves$term == "surv_treated", tc$treated, tc$control)
  curves <- curves[, c("time", "arm", "estimate", "conf.low", "conf.high")]
  rmst <- if (!is.null(tau)) part("rmst")
  if (!is.null(rmst)) names(rmst)[names(rmst) == "time"] <- "tau"
  per_imp <- as.data.frame(q)
  per_imp$imputation <- seq_len(m)
  structure(list(estimates = part("times"), rmst = rmst, curves = curves),
            class = "mi_surv_effect", method = method, estimand = estimand,
            outcome_model = outcome_model, censoring = if (method == "aipw") censoring,
            se = se, R = if (se == "bootstrap") R, m = m, n = n,
            treatment = treatment, treated = tc$treated, control = tc$control,
            conf.level = conf.level, per_imputation = per_imp)
}

# Time and 0/1 status of the Surv() outcome of `formula` in `d`.
surv_outcome <- function(d, formula) {
  y <- eval(formula[[2]], d, environment(formula))
  list(time = as.numeric(y[, 1]), status = as.numeric(y[, 2]))
}

# A Cox model of the outcome, with what the estimators need: the Breslow
# baseline at the event times, the influence of the coefficients and of the
# baseline hazard, and a function giving each patient's risk under an arm.
cox_parts <- function(d, rows, cov_rhs, treatment, y, call, quiet) {
  n <- nrow(d)
  ds <- d[rows, , drop = FALSE]
  time <- y$time[rows]
  status <- y$status[rows]
  labels <- attr(stats::terms(cov_rhs), "term.labels")
  if (length(labels)) {
    ds$.time <- time
    ds$.status <- status
    f <- stats::as.formula(paste("survival::Surv(.time, .status) ~",
                                 paste(labels, collapse = " + ")))
    environment(f) <- environment()
    msgs <- character()
    fit <- withCallingHandlers(survival::coxph(f, data = ds, ties = "breslow"),
                               warning = function(w) {
                                 msgs <<- c(msgs, conditionMessage(w))
                                 invokeRestart("muffleWarning")
                               })
    if (!quiet && length(msgs)) {
      cli::cli_warn("The outcome model gave {cli::qty(length(unique(msgs)))}warning{?s}: {unique(msgs)}.",
                    call = call)
    }
    b <- stats::coef(fit)
    keep <- !is.na(b)
    b <- b[keep]
    tt <- stats::delete.response(stats::terms(fit))
    design <- function(nd) {
      mf <- stats::model.frame(tt, nd, xlev = fit$xlevels)
      X <- stats::model.matrix(tt, mf, contrasts.arg = fit$contrasts)
      X[, names(b), drop = FALSE]
    }
    X <- design(ds)
    ctr <- colMeans(X)
    Xc <- sweep(X, 2, ctr)
    vb <- fit$var[keep, keep, drop = FALSE]
    sc <- stats::residuals(fit, type = "score")
    sc <- matrix(sc, nrow = nrow(ds))
    if (ncol(sc) == length(keep)) sc <- sc[, keep, drop = FALSE]
    if_beta <- matrix(0, n, length(b))
    if_beta[rows, ] <- n * sc %*% vb
  } else {
    b <- numeric()
    design <- function(nd) matrix(0, nrow(nd), 0)
    Xc <- matrix(0, sum(rows), 0)
    ctr <- numeric()
    if_beta <- matrix(0, n, 0)
  }
  r <- exp(drop(Xc %*% b))
  tk <- sort(unique(time[status == 1]))
  dk <- as.numeric(table(factor(time[status == 1], levels = tk)))
  ord <- order(time)
  # Sums over the risk set {time >= t_k} of r and r * x.
  at_risk_from <- findInterval(tk, time[ord], left.open = TRUE) + 1L
  rev_cum <- function(v) rev(cumsum(rev(v)))
  S0_all <- rev_cum(r[ord])
  S0 <- S0_all[at_risk_from]
  S1 <- if (length(b)) {
    cum <- matrix(apply(Xc[ord, , drop = FALSE] * r[ord], 2, rev_cum), ncol = length(b))
    cum[at_risk_from, , drop = FALSE]
  } else {
    matrix(0, length(tk), 0)
  }
  dL <- dk / S0
  Hvec <- if (length(b)) {
    matrix(apply(S1 * (dL / S0), 2, cumsum), ncol = length(b))
  } else {
    matrix(0, length(tk), 0)
  }
  list(b = b, ctr = ctr, design = design, rows = rows, r_obs = {
    ro <- numeric(n)
    ro[rows] <- r
    ro
  }, time = y$time, status = y$status, tk = tk, dL = dL, H0 = cumsum(dL), S0 = S0,
  A = cumsum(dL / S0), Hvec = Hvec,
  if_beta = if_beta, p = length(b))
}

# Risk exp(lp) of every patient with the treatment set to `level`.
cox_risk_at <- function(mod, d, treatment, level) {
  if (!mod$p) return(rep(1, nrow(d)))
  nd <- d
  if (!is.null(level)) nd[[treatment]] <- level
  X <- mod$design(nd)
  list_r <- exp(drop(sweep(X, 2, mod$ctr) %*% mod$b))
  attr(list_r, "Xc") <- sweep(X, 2, mod$ctr)
  list_r
}

# Censoring survival G(s-) for every patient at the times in `s` (a vector of
# times per patient, or a matrix rows x times), as a function.
censoring_g <- function(d, y, treatment, method, cens_rhs) {
  cens <- 1 - y$status
  a <- d[[treatment]]
  if (method == "km") {
    fs <- lapply(c(0, 1), function(lv) {
      f <- survival::survfit(survival::Surv(y$time[a == lv], cens[a == lv]) ~ 1)
      stats::stepfun(f$time, c(1, f$surv), right = TRUE)
    })
    return(function(rows, s) {
      out <- matrix(NA_real_, length(rows), if (is.matrix(s)) ncol(s) else length(s) / length(rows))
      s <- matrix(s, nrow = length(rows))
      for (lv in c(0, 1)) {
        w <- a[rows] == lv
        if (any(w)) out[w, ] <- fs[[lv + 1]](s[w, , drop = FALSE])
      }
      out
    })
  }
  dd <- d
  dd$.time <- y$time
  dd$.cens <- cens
  labs <- unique(c(treatment, attr(stats::terms(cens_rhs), "term.labels")))
  f <- stats::as.formula(paste("survival::Surv(.time, .cens) ~", paste(labs, collapse = " + ")))
  environment(f) <- environment()
  fit <- survival::coxph(f, data = dd)
  bh <- survival::basehaz(fit, centered = FALSE)
  h0 <- stats::stepfun(bh$time, c(0, bh$hazard), right = TRUE)
  risk <- exp(stats::predict(fit, type = "lp", reference = "zero"))
  function(rows, s) {
    s <- matrix(s, nrow = length(rows))
    exp(-matrix(h0(s), nrow = length(rows)) * risk[rows])
  }
}

# Estimates in one data set, on the pooling scale, with influence-function
# variances.
surv_effect_one <- function(d, spec, quiet, call, need_if = TRUE) {
  treatment <- spec$treatment
  a <- d[[treatment]]
  if (length(unique(a)) != 2L) cli::cli_abort("Both treatment arms must be present.", call = call)
  n <- nrow(d)
  y <- surv_outcome(d, spec$formula)
  rhs <- stats::delete.response(stats::terms(spec$formula))
  labels <- attr(rhs, "term.labels")
  if (spec$outcome_model == "by_arm") {
    with_trt <- vapply(labels, function(l) treatment %in% all.vars(str2lang(l)), logical(1))
    if (any(with_trt & labels != treatment)) {
      cli::cli_abort("With {.code outcome_model = \"by_arm\"} the formula cannot have treatment interactions.",
                     call = call)
    }
    cov_rhs <- stats::reformulate(c("1", labels[!with_trt]))
    mods <- lapply(c(0, 1), function(lv) {
      cox_parts(d, a == lv, cov_rhs, treatment, y, call, quiet)
    })
    mod_for <- function(lv) mods[[lv + 1]]
  } else {
    mod <- cox_parts(d, rep(TRUE, n), stats::reformulate(labels), treatment, y, call, quiet)
    mod_for <- function(lv) mod
  }

  e <- NULL
  G <- NULL
  if (spec$method == "aipw") {
    environment(spec$ps_formula) <- environment()
    psfit <- glm_noting(stats::glm(spec$ps_formula, family = stats::binomial(), data = d),
                        "propensity score model", quiet, call)
    e <- pmin(pmax(stats::fitted(psfit), spec$trim_ps), 1 - spec$trim_ps)
    G <- censoring_g(d, y, treatment, spec$censoring, spec$cens_rhs)
  }
  target <- switch(spec$estimand, ATE = rep(1, n), ATT = as.numeric(a == 1),
                   ATC = as.numeric(a == 0))
  norm <- sum(target)
  small_g <- FALSE

  arm <- function(lv) {
    md <- mod_for(lv)
    ra <- cox_risk_at(md, d, treatment, if (spec$outcome_model == "common") lv else NULL)
    Xa <- attr(ra, "Xc")
    ra <- as.numeric(ra)
    W <- target
    V <- if (spec$method == "aipw") {
      own <- as.numeric(a == lv)
      pa <- if (lv == 1) e else 1 - e
      switch(spec$estimand,
             ATE = own / pa,
             ATT = own * if (lv == 1) 1 else e / (1 - e),
             ATC = own * if (lv == 0) 1 else (1 - e) / e)
    } else {
      rep(0, n)
    }
    surv_arm_estimate(md, ra, Xa, W, V, norm, lv, a, G, spec, n, need_if,
                      on_small_g = function() small_g <<- TRUE)
  }
  r1 <- arm(1)
  r0 <- arm(0)
  if (small_g && !quiet) {
    cli::cli_warn(c(
      "The probability of remaining uncensored falls below 0.05 for some patients before the times used.",
      "i" = "Their censoring weights are large (values below 0.01 are bounded at 0.01); consider earlier {.arg times}."
    ), call = call)
  }
  surv_effect_assemble(r1, r0, spec, n, p = mod_for(1)$p + mod_for(0)$p *
                         (spec$outcome_model == "by_arm"))
}

# Adjusted survival of one arm at the grid of evaluation times and the RMST,
# with influence functions (n x times).
surv_arm_estimate <- function(md, ra, Xa, W, V, norm, lv, a, G, spec, n, need_if,
                              on_small_g) {
  tk <- md$tk
  K <- length(tk)
  H0 <- md$H0
  dL <- md$dL
  eval_t <- c(spec$times, spec$grid)
  idx <- findInterval(eval_t, tk)
  tau <- spec$tau
  w <- numeric(K)
  rmst_const <- 0
  if (!is.null(tau)) {
    kk <- which(tk <= tau)
    if (length(kk)) {
      nxt <- c(tk[kk][-1], tau)
      w[kk] <- nxt - tk[kk]
      rmst_const <- tk[kk[1]]
    } else {
      rmst_const <- tau
    }
  }
  aipw <- any(V != 0)
  own <- a == lv
  if (aipw) {
    Ti <- md$time
    Di <- md$status
    kT <- findInterval(Ti, tk)
  }
  phi_E <- matrix(0, n, length(eval_t))
  phi_int <- numeric(n)
  sum_phi <- numeric(K)
  gL <- numeric(K)
  gB <- matrix(0, md$p, K)
  chunk <- max(1L, floor(2e6 / max(K, 1L)))
  for (s in seq(1L, n, by = chunk)) {
    rows <- s:min(n, s + chunk - 1L)
    Sik <- exp(-outer(ra[rows], H0))
    phi <- Sik * W[rows]
    if (aipw) {
      ar <- rows[own[rows] & V[rows] != 0]
      if (length(ar)) {
        sub <- match(ar, rows)
        rr <- ra[ar]
        Gk <- G(ar, matrix(rep(tk, each = length(ar)), nrow = length(ar)))
        GT <- as.numeric(G(ar, Ti[ar]))
        tmax <- max(eval_t, tau %||% 0)
        used <- t(outer(tk, Ti[ar], "<=")) &
          matrix(tk <= tmax, length(ar), K, byrow = TRUE)
        if (any(Gk[used] < 0.05) || any(GT[Di[ar] == 1 & Ti[ar] <= tmax] < 0.05)) {
          on_small_g()
        }
        Gk <- pmax(Gk, 0.01)
        GT <- pmax(GT, 0.01)
        # Integral part: sum over knots l <= min(t_k, T_i) of
        # dL_l r exp(-(H0_k - H0_l) r) / G(t_l-), as exp(-H0_k r) times a
        # cumulative sum.
        inc <- outer(rr, dL) * exp(pmin(outer(rr, H0), 700)) / Gk
        inc[t(outer(tk, Ti[ar], ">"))] <- 0
        integ <- Sik[sub, , drop = FALSE] * t(apply(inc, 1, cumsum))
        integ <- matrix(integ, nrow = length(ar))
        # Event part: Delta I(T <= t_k) exp(-(H0_k - H0(T)) r) / G(T-).
        H0T <- c(0, H0)[kT[ar] + 1L]
        jump <- matrix(Di[ar] == 1, length(ar), K) & t(outer(tk, Ti[ar], ">="))
        evp <- exp(-(outer(rep(1, length(ar)), H0) - H0T) * rr) / GT
        evp[!jump] <- 0
        SB <- evp - integ
        phi[sub, ] <- phi[sub, , drop = FALSE] - V[ar] * SB
      }
    }
    sum_phi <- sum_phi + colSums(phi)
    phi_E[rows, idx > 0] <- phi[, idx[idx > 0], drop = FALSE]
    phi_E[rows, idx == 0] <- W[rows]
    phi_int[rows] <- drop(phi %*% w)
    if (!aipw) {
      wsr <- W[rows] * ra[rows]
      gL <- gL - colSums(Sik * wsr) / norm
      if (md$p) {
        gB <- gB - t(Xa[rows, , drop = FALSE]) %*% (Sik * wsr) *
          rep(H0, each = md$p) / norm
      }
    }
  }
  psi <- sum_phi / norm
  psi_E <- ifelse(idx > 0, c(1, psi)[idx + 1L], 1)
  rmst <- rmst_const + sum(w * psi)
  if (!need_if) return(list(psi_E = psi_E, rmst = rmst))
  IF_E <- (phi_E - outer(W, psi_E)) * (n / norm)
  IF_rmst <- (phi_int - W * sum(w * psi)) * (n / norm)
  if (!aipw && K) {
    # Coefficients and Breslow baseline hazard of the outcome model.
    ib <- md$if_beta
    fit_r <- md$r_obs
    kj <- findInterval(md$time, tk)
    S0T <- c(NA, md$S0)[kj + 1L]
    ev <- md$rows & md$status == 1
    Hv <- matrix(md$Hvec, nrow = K)
    for (j in which(idx > 0)) {
      k <- idx[j]
      Amin <- c(0, md$A)[pmin(kj, k) + 1L]
      ifL <- n * (ifelse(ev & md$time <= tk[k], 1 / S0T, 0) - md$rows * fit_r * Amin)
      if (md$p) ifL <- ifL - drop(ib %*% Hv[k, ])
      IF_E[, j] <- IF_E[, j] + gL[k] * ifL + if (md$p) drop(ib %*% gB[, k]) else 0
    }
    if (!is.null(tau)) {
      uu <- w * gL
      cu <- cumsum(uu)
      cuA <- cumsum(uu * md$A)
      tot <- sum(uu)
      ge <- tot - c(0, cu)[pmax(kj, 1L)]
      lastA <- c(0, md$A)[kj + 1L]
      Vj <- c(0, cuA)[kj + 1L] + lastA * (tot - c(0, cu)[kj + 1L])
      ifLint <- n * (ifelse(ev, ge / S0T, 0) - md$rows * fit_r * Vj)
      if (md$p) ifLint <- ifLint - drop(ib %*% (t(Hv) %*% uu))
      IF_rmst <- IF_rmst + ifLint + if (md$p) drop(ib %*% (gB %*% w)) else 0
    }
  }
  list(psi_E = psi_E, IF_E = IF_E, rmst = rmst, IF_rmst = IF_rmst)
}

# Quantities on the pooling scale and their variances.
surv_effect_assemble <- function(r1, r0, spec, n, p) {
  nt <- length(spec$times)
  ng <- length(spec$grid)
  it <- seq_len(nt)
  ig <- nt + seq_len(ng)
  cll <- function(s) ifelse(s > 0 & s < 1, log(-log(s)), NA_real_)
  dcll <- function(s) ifelse(s > 0 & s < 1, 1 / (s * log(s)), NA_real_)
  S1 <- r1$psi_E
  S0 <- r0$psi_E
  rd <- S0[it] - S1[it]
  ok_rr <- S1[it] < 1 & S0[it] < 1 & S1[it] > 0 & S0[it] > 0
  lrr <- ifelse(ok_rr, log((1 - S1[it]) / (1 - S0[it])), NA_real_)
  q <- c(cll(S1[it]), cll(S0[it]), rd, lrr, cll(S1[ig]), cll(S0[ig]))
  key <- data.frame(
    part = c(rep("times", 4 * nt), rep("curve", 2 * ng)),
    time = c(rep(spec$times, 4), rep(spec$grid, 2)),
    term = c(rep(c("surv_treated", "surv_control", "risk_difference", "risk_ratio"), each = nt),
             rep(c("surv_treated", "surv_control"), each = ng)),
    scale = c(rep("cloglog", 2 * nt), rep("identity", nt), rep("log", nt),
              rep("cloglog", 2 * ng)),
    null = c(rep(NA, 2 * nt), rep(0, 2 * nt), rep(NA, 2 * ng)),
    contrast = c(rep(FALSE, 2 * nt), rep(TRUE, 2 * nt), rep(FALSE, 2 * ng)),
    stringsAsFactors = FALSE
  )
  if (!is.null(spec$tau)) {
    q <- c(q, r1$rmst, r0$rmst, r1$rmst - r0$rmst)
    key <- rbind(key, data.frame(part = "rmst", time = spec$tau,
                                 term = c("rmst_treated", "rmst_control", "rmst_difference"),
                                 scale = "identity", null = c(NA, NA, 0),
                                 contrast = c(FALSE, FALSE, TRUE), stringsAsFactors = FALSE))
  }
  u <- NULL
  if (!is.null(r1$IF_E)) {
    I1 <- r1$IF_E
    I0 <- r0$IF_E
    ifs <- cbind(
      sweep(I1[, it, drop = FALSE], 2, dcll(S1[it]), `*`),
      sweep(I0[, it, drop = FALSE], 2, dcll(S0[it]), `*`),
      I0[, it, drop = FALSE] - I1[, it, drop = FALSE],
      sweep(I1[, it, drop = FALSE], 2, -1 / (1 - S1[it]), `*`) +
        sweep(I0[, it, drop = FALSE], 2, 1 / (1 - S0[it]), `*`),
      sweep(I1[, ig, drop = FALSE], 2, dcll(S1[ig]), `*`),
      sweep(I0[, ig, drop = FALSE], 2, dcll(S0[ig]), `*`)
    )
    if (!is.null(spec$tau)) {
      ifs <- cbind(ifs, r1$IF_rmst, r0$IF_rmst, r1$IF_rmst - r0$IF_rmst)
    }
    u <- colSums(ifs^2) / n^2
    u[!is.finite(q)] <- NA_real_
  }
  list(q = q, u = u, key = key, p = p)
}

#' @export
print.mi_surv_effect <- function(x, ...) {
  what <- if (attr(x, "method") == "gcomp") "G-computation" else "Augmented IPW (doubly robust)"
  cli::cli_h1(paste(what, "adjusted survival,", attr(x, "estimand")))
  m <- attr(x, "m")
  se <- if (attr(x, "se") == "bootstrap") paste0("bootstrap (", attr(x, "R"), " resamples)") else
    "influence function"
  om <- if (attr(x, "outcome_model") == "by_arm") "a Cox model in each arm" else
    "one Cox model with the treatment"
  cli::cli_bullets(c(
    "*" = "Treatment {.field {attr(x, 'treatment')}}: {.val {attr(x, 'treated')}} vs {.val {attr(x, 'control')}}; outcome model: {om}.",
    "*" = if (!is.null(attr(x, "censoring"))) "Censoring model: {if (attr(x, 'censoring') == 'km') 'Kaplan-Meier by arm' else 'Cox'}.",
    "*" = if (m > 1L) "{m} imputations pooled by Rubin's rules; {se} standard errors." else
      "Complete data; {se} standard errors.",
    "i" = "Risk = 1 - survival; risk_difference is treated minus control. Survival is pooled on the complementary log-log scale and the risk ratio on the log scale (their std.error is on that scale)."
  ))
  show <- function(tab) {
    tab[] <- lapply(tab, function(v) if (is.numeric(v)) signif(v, 3) else v)
    print(tab, row.names = FALSE)
  }
  cli::cli_text("")
  show(x$estimates)
  if (!is.null(x$rmst)) {
    cli::cli_text("")
    cli::cli_text("Restricted mean survival time:")
    show(x$rmst)
  }
  invisible(x)
}

#' @export
tidy.mi_surv_effect <- function(x, ...) {
  est <- x$estimates
  if (!is.null(x$rmst)) {
    r <- x$rmst
    names(r)[names(r) == "tau"] <- "time"
    est <- rbind(est, r)
  }
  dplyr::as_tibble(est)
}

#' @export
plot.mi_surv_effect <- function(x, ...) {
  rlang::check_installed("ggplot2", reason = "to plot curves.")
  cv <- x$curves
  start <- data.frame(time = 0, arm = unique(cv$arm), estimate = 1, conf.low = 1,
                      conf.high = 1)
  cv <- rbind(start, cv)
  cv$arm <- factor(cv$arm, levels = c(attr(x, "treated"), attr(x, "control")))
  what <- if (attr(x, "method") == "gcomp") "G-computation" else "Augmented IPW"
  ggplot2::ggplot(cv, ggplot2::aes(x = .data$time, y = .data$estimate,
                                   colour = .data$arm, fill = .data$arm)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$conf.low, ymax = .data$conf.high),
                         alpha = 0.15, colour = NA) +
    ggplot2::geom_line() +
    ggplot2::labs(x = "Time", y = "Adjusted survival", colour = attr(x, "treatment"),
                  fill = attr(x, "treatment"),
                  title = paste0(what, " adjusted survival (", attr(x, "estimand"), ")")) +
    ggplot2::coord_cartesian(ylim = c(0, 1)) +
    ggplot2::theme_minimal()
}
