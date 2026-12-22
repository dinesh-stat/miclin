#' Target trial emulation by clone-censor-weight
#'
#' `mi_ccw()` emulates a trial comparing two treatment strategies defined by
#' a grace period: **treat** (start treatment within `grace` of time zero)
#' and **no_treat** (do not start within `grace`). Every patient is cloned
#' into both strategies; each clone is artificially censored when the
#' patient's observed treatment deviates from its strategy; inverse
#' probability of censoring weights correct for that censoring; and a
#' weighted pooled logistic model over time intervals gives the survival
#' curve under each strategy, the risk difference and the risk ratio at
#' `times`. Confidence intervals come from a patient-level bootstrap
#' (patients are resampled before cloning, and the weights are refitted).
#' On imputed data the estimator is applied to each completed data set and
#' pooled by Rubin's rules with the bootstrap variance.
#'
#' @section Clones and artificial censoring:
#' Time is split into intervals at `grace`, `times` and a grid of width
#' `interval`; artificial censoring happens at the start of the interval in
#' which the deviation occurs, events and natural censoring at its end.
#' With treatment start time \eqn{s} (missing if never treated):
#' * The **no_treat** clone deviates when \eqn{s \le} `grace` and \eqn{s}
#'   is not after the end of follow-up; it is censored at the start of the
#'   interval containing \eqn{s} (a patient treated at time 0 contributes no
#'   follow-up, but counts in the weight model). Treatment after the grace
#'   period is allowed in this strategy.
#' * The **treat** clone deviates when the patient is still in follow-up
#'   after `grace` without having started treatment by then; it is censored
#'   at the end of the grace period.
#' * Untreated patients with an event (or natural censoring) during the
#'   grace period are compatible with both strategies and count in both.
#'
#' @section Weights:
#' * **no_treat**: the hazard of starting treatment in each interval of the
#'   grace period, among the clones still at risk, is modelled by pooled
#'   logistic regression on the interval and `weight_formula`; a clone's
#'   weight in interval \eqn{j} is \eqn{1 / \prod_{l \le j} (1 - h_l)}.
#' * **treat**: all artificial censoring falls at the end of the grace
#'   period, so the probability of having started by then, among the
#'   clones still at risk at that time, is modelled by logistic regression
#'   on `weight_formula`; after the grace period the treated clones get
#'   weight \eqn{1 / p}.
#'
#' With `grace = 0` the treat strategy means starting at time 0 and
#' no_treat not starting at time 0; the weights are then \eqn{1 / P(\mathrm{start~at~0}
#' \mid L)} and \eqn{1 / \{1 - P(\mathrm{start~at~0} \mid L)\}} from one logistic
#' model, as in inverse probability of treatment weighting.
#'
#' Weights use baseline covariates only (time-varying confounding of the
#' treatment decision is not handled). With `trim`, weights are truncated
#' at that upper quantile.
#'
#' @section Outcome model:
#' In each strategy, a pooled logistic regression of the event in each
#' interval on the interval (a factor) and `outcome_formula`, weighted by
#' the censoring weights, gives each patient's discrete-time survival
#' curve, averaged over all patients (standardization). With
#' `outcome_formula = ~ 1` (the default) the curve equals the weighted
#' Kaplan-Meier estimate on the interval grid. The estimand is the survival
#' had everyone followed each strategy, on the interval grid: a finer grid
#' approaches continuous time.
#'
#' @param x A data frame with one row per patient, or a `mids` or `mi_mids`
#'   object.
#' @param id Name of the patient identifier column.
#' @param time,event Names of the follow-up time (from time zero) and 0/1
#'   event columns.
#' @param treat_time Name of the column with the time treatment started (`NA`
#'   if never). For imputed data it is always taken from the original data,
#'   since `NA` means never treated, not missing.
#' @param grace Length of the grace period.
#' @param times Times at which survival and contrasts are reported.
#' @param weight_formula One-sided formula of the baseline covariates of
#'   the censoring (treatment start) models.
#' @param outcome_formula One-sided formula of baseline covariates of the
#'   outcome model; `~ 1` for the weighted Kaplan-Meier curve.
#' @param interval Width of the time intervals; by default the follow-up up
#'   to `max(times)` is cut into 50 intervals (plus `grace` and `times`).
#' @param se `"bootstrap"` or `"none"` (point estimates only).
#' @param R Number of bootstrap resamples per imputation.
#' @param seed Seed for the bootstrap.
#' @param trim Optional upper quantile, such as `0.99`, at which to truncate
#'   the weights.
#' @param conf.level Confidence level.
#' @return An object of class `"mi_ccw"`: a list with `estimates` (one row
#'   per time and quantity: `surv_treat`, `surv_no_treat`,
#'   `risk_difference` (treat minus no_treat), `risk_ratio`), `curves` (the
#'   survival curve of each strategy on the interval grid), `clones` (one
#'   row per clone of the first completed data set: `id`, `strategy`,
#'   `end` (the end of its follow-up), `event`, `artificial` (artificially
#'   censored?) and `censor_time`) and `weights` (a summary of the weights by
#'   strategy). The attribute `"per_imputation"` holds the estimates at
#'   `times` in each completed data set. It has `print()`, `tidy()` and
#'   `plot()` methods.
#' @references Hernan MA, Robins JM (2016). Using big data to emulate a
#'   target trial when a randomized trial is not available. *American
#'   Journal of Epidemiology* 183, 758-764.
#'
#'   Maringe C, Benitez Majano S, Exarchakou A, et al. (2020). Reflection on
#'   modern methods: trial emulation in the presence of immortal-time bias.
#'   Assessing the benefit of major surgery for elderly lung cancer patients
#'   using observational data. *International Journal of Epidemiology* 49,
#'   1719-1729.
#' @export
#' @examples
#' set.seed(1)
#' n <- 500
#' d <- data.frame(id = seq_len(n), age = stats::rnorm(n, 65, 8))
#' d$treat_time <- ifelse(stats::runif(n) < stats::plogis((d$age - 65) / 8),
#'                        stats::runif(n, 0, 1), NA)
#' t_event <- stats::rexp(n, 0.15 * exp(0.03 * (d$age - 65)))
#' d$time <- pmin(t_event, 5)
#' d$event <- as.integer(t_event <= 5)
#' fit <- mi_ccw(d, id = "id", time = "time", event = "event",
#'               treat_time = "treat_time", grace = 0.5, times = c(1, 3),
#'               weight_formula = ~ age, R = 20, seed = 1)
#' fit
mi_ccw <- function(x, id, time, event, treat_time, grace, times,
                   weight_formula = ~1, outcome_formula = ~1, interval = NULL,
                   se = c("bootstrap", "none"), R = 200L, seed = NULL, trim = NULL,
                   conf.level = 0.95) {
  se <- rlang::arg_match(se)
  if (!is.data.frame(x) && !mice::is.mids(x)) {
    cli::cli_abort("{.arg x} must be a data frame or a {.cls mids} object.")
  }
  for (a in list(id, time, event, treat_time)) {
    if (!is.character(a) || length(a) != 1L) {
      cli::cli_abort("{.arg id}, {.arg time}, {.arg event} and {.arg treat_time} must be single column names.")
    }
  }
  if (!is.numeric(grace) || length(grace) != 1L || is.na(grace) || grace < 0) {
    cli::cli_abort("{.arg grace} must be a single non-negative number.")
  }
  if (!is.numeric(times) || !length(times) || anyNA(times) || any(times <= 0)) {
    cli::cli_abort("{.arg times} must be positive numbers.")
  }
  times <- sort(unique(times))
  for (f in list(weight_formula, outcome_formula)) {
    if (!inherits(f, "formula") || length(f) != 2L) {
      cli::cli_abort("{.arg weight_formula} and {.arg outcome_formula} must be one-sided formulas.")
    }
  }
  if (!is.null(interval) && (!is.numeric(interval) || length(interval) != 1L || interval <= 0)) {
    cli::cli_abort("{.arg interval} must be a single positive number.")
  }
  if (!is.null(trim) && (!is.numeric(trim) || length(trim) != 1L || trim <= 0.5 || trim >= 1)) {
    cli::cli_abort("{.arg trim} must be an upper quantile between 0.5 and 1, such as 0.99.")
  }
  if (se == "bootstrap") check_count(R, "R", min = 2L)
  conf.level <- check_conf_level(conf.level)
  tmax <- max(times, grace)
  width <- interval %||% (tmax / 50)
  grid <- sort(unique(c(0, seq(0, tmax, by = width), grace, times)))
  grid <- grid[grid <= tmax]
  if (grid[length(grid)] < tmax) grid <- c(grid, tmax)
  spec <- list(id = id, time = time, event = event, treat_time = treat_time, grace = grace,
               times = times, wf = weight_formula, of = outcome_formula, grid = grid,
               trim = trim)
  vars <- unique(c(id, time, event, treat_time, all.vars(weight_formula),
                   all.vars(outcome_formula)))
  m <- n_imputations(x)
  datas <- lapply(seq_len(m), function(i) {
    d <- if (mice::is.mids(x)) mice::complete(x, action = i) else x
    d <- as.data.frame(d)
    check_columns(vars, d, "x")
    # NA means never treated: keep the observed treatment times, even if
    # the imputation model filled them in.
    if (mice::is.mids(x)) d[[treat_time]] <- x$data[[treat_time]]
    ccw_checks(d, spec, imputation = if (m > 1L) i)
    d[, vars, drop = FALSE]
  })
  per <- with_kept_seed(if (se == "bootstrap") seed else NULL, lapply(seq_len(m), function(i) {
    d <- datas[[i]]
    est <- ccw_one(d, spec, keep = i == 1L)
    s_at <- est$s_at
    if (any(is.na(s_at))) {
      miss <- which(is.na(s_at), arr.ind = TRUE)
      cli::cli_abort(c(
        "The {.val {colnames(s_at)[miss[1, 2]]}} strategy has no estimate at time {spec$times[miss[1, 1]]}{if (m > 1L) paste0(' (imputation ', i, ')') else ''}.",
        "i" = "No clone of that strategy is followed to that time, or nobody could follow it (see the censoring weights). Choose earlier {.arg times}."
      ))
    }
    if (se == "bootstrap") {
      reps <- boot_reps(nrow(d), R, function(idx) {
        b <- d[idx, , drop = FALSE]
        b[[id]] <- seq_len(nrow(b))
        ccw_one(b, spec)$q
      }, k = length(est$q), what = if (m > 1L) paste("in imputation", i))
      est$u <- apply(reps, 2, stats::var, na.rm = TRUE)
    } else {
      est$u <- rep(NA_real_, length(est$q))
    }
    est
  }))
  q <- do.call(rbind, lapply(per, function(p) p$q))
  u <- do.call(rbind, lapply(per, function(p) p$u))
  key <- per[[1]]$key
  n <- nrow(datas[[1]])
  pooled <- if (se == "bootstrap") {
    pool_scaled(q, u, scale = key$scale, null = key$null, dfcom = max(1, n - 2),
                conf.level = conf.level)
  } else {
    back <- vapply(seq_len(ncol(q)), function(j) {
      scale_fun(key$scale[j])$back(mean(q[, j]))
    }, numeric(1))
    data.frame(estimate = back, std.error = NA_real_, df = NA_real_, conf.low = NA_real_,
               conf.high = NA_real_, p.value = NA_real_)
  }
  pooled <- cbind(key[, c("part", "time", "term")], pooled)
  pooled$p.value[!key$contrast] <- NA_real_
  part <- function(p) {
    out <- pooled[pooled$part == p, setdiff(names(pooled), "part"), drop = FALSE]
    rownames(out) <- NULL
    out
  }
  tk <- which(key$part == "times")
  per_imp <- as.data.frame(vapply(tk, function(j) scale_fun(key$scale[j])$back(q[, j]),
                                  numeric(m)), optional = TRUE)
  if (m == 1L) per_imp <- as.data.frame(as.list(unlist(per_imp)))
  names(per_imp) <- paste0(key$term[tk], "@", key$time[tk])
  per_imp$imputation <- seq_len(m)
  curves <- part("curve")
  curves$strategy <- ifelse(curves$term == "surv_treat", "treat", "no_treat")
  curves <- curves[, c("time", "strategy", "estimate", "conf.low", "conf.high")]
  structure(list(estimates = part("times"), curves = curves, clones = per[[1]]$clones,
                 weights = per[[1]]$weights),
            class = "mi_ccw", grace = grace, se = se, R = if (se == "bootstrap") R,
            m = m, n = n, conf.level = conf.level, grid = grid, per_imputation = per_imp,
            weight_formula = weight_formula, outcome_formula = outcome_formula)
}

ccw_checks <- function(d, spec, imputation = NULL) {
  where <- if (!is.null(imputation)) paste0(" (imputation ", imputation, ")") else ""
  idv <- d[[spec$id]]
  if (anyNA(idv) || anyDuplicated(idv)) {
    cli::cli_abort("{.arg id} must be unique and not missing, one row per patient{where}.")
  }
  tt <- d[[spec$time]]
  ev <- d[[spec$event]]
  tr <- d[[spec$treat_time]]
  if (!is.numeric(tt) || anyNA(tt) || any(tt <= 0)) {
    cli::cli_abort("{.arg time} must be positive and not missing{where}.")
  }
  if (anyNA(ev) || !all(ev %in% c(0, 1))) {
    cli::cli_abort("{.arg event} must be coded 0/1 and not missing{where}.")
  }
  if (max(spec$times) > max(tt)) {
    cli::cli_abort(c(
      "{.arg times} goes beyond the follow-up{where}.",
      "x" = "The longest follow-up is {signif(max(tt), 4)}."
    ))
  }
  if (!is.numeric(tr) || any(tr[!is.na(tr)] < 0)) {
    cli::cli_abort("{.arg treat_time} must be non-negative times or {.code NA}{where}.")
  }
  covs <- unique(c(all.vars(spec$wf), all.vars(spec$of)))
  if (length(covs) && anyNA(d[, covs, drop = FALSE])) {
    cli::cli_abort(c(
      "The covariates have missing values{where}.",
      "i" = "Impute them first with {.fn mi_impute}."
    ))
  }
  invisible()
}

# Clones of each patient: last interval of follow-up, event, artificial
# censoring and the interval at whose start it happens.
ccw_clones <- function(d, spec) {
  g <- spec$grid
  J <- length(g) - 1L
  K <- match(spec$grace, g) - 1L
  tt <- d[[spec$time]]
  ev <- d[[spec$event]]
  tr <- d[[spec$treat_time]]
  jT <- findInterval(tt, g, left.open = TRUE)
  jtr <- pmax(1L, findInterval(tr, g, left.open = TRUE))
  started <- !is.na(tr) & tr <= spec$grace & tr <= tt
  # no_treat: censored at the start of the interval of treatment start
  last0 <- ifelse(started, jtr - 1L, jT)
  ev0 <- ifelse(started, 0L, ev)
  # treat: censored at the end of grace if still followed and not started
  dev1 <- !started & tt > spec$grace
  last1 <- ifelse(dev1, K, jT)
  ev1 <- ifelse(dev1, 0L, ev)
  out <- data.frame(
    row = rep(seq_len(nrow(d)), 2L),
    strategy = rep(c("no_treat", "treat"), each = nrow(d)),
    last = c(last0, last1),
    event = c(ev0, ev1),
    artificial = c(started, dev1),
    cens_interval = c(ifelse(started, jtr, NA_integer_), ifelse(dev1, K + 1L, NA_integer_)),
    stringsAsFactors = FALSE
  )
  # beyond the grid: administratively censored at its end
  over <- out$last > J
  out$event[over] <- 0L
  out$last[over] <- J
  out$end <- ifelse(out$artificial,
                    ifelse(out$strategy == "treat", spec$grace, g[pmax(out$cens_interval, 1L)]),
                    pmin(tt[out$row], g[J + 1L]))
  out
}

ccw_one <- function(d, spec, keep = FALSE) {
  g <- spec$grid
  J <- length(g) - 1L
  K <- match(spec$grace, g) - 1L
  n <- nrow(d)
  cl <- ccw_clones(d, spec)
  wcov <- all.vars(spec$wf)
  ocov <- all.vars(spec$of)
  fit_logit <- function(y, X, intervals = NULL) {
    dd <- if (length(wcov)) X[, wcov, drop = FALSE] else data.frame(row.names = seq_along(y))
    dd$.y <- y
    if (!is.null(intervals) && length(unique(intervals)) < 2L) intervals <- NULL
    rhs <- c(if (!is.null(intervals)) ".j", if (length(wcov)) labels(stats::terms(spec$wf)))
    if (!is.null(intervals)) dd$.j <- factor(intervals)
    f <- stats::reformulate(if (length(rhs)) rhs else "1", response = ".y")
    environment(f) <- environment()
    suppressWarnings(stats::glm(f, family = stats::binomial(), data = dd))
  }
  # no_treat weights: hazard of starting in each interval of grace
  c0 <- cl[cl$strategy == "no_treat", ]
  w0 <- matrix(1, n, J)
  if (K >= 1L) {
    at_end <- ifelse(c0$artificial, c0$cens_interval, c0$last)
    lr <- unlist(lapply(seq_len(n), function(i) seq_len(min(at_end[i], K))))
    li <- rep(seq_len(n), pmin(at_end, K) * (at_end >= 1L))
    if (length(li)) {
      yc <- as.integer(c0$artificial[li] & c0$cens_interval[li] == lr)
      if (any(yc == 1L)) {
        fit0 <- fit_logit(yc, d[c0$row[li], , drop = FALSE], intervals = lr)
        lev <- levels(factor(lr))
        nd <- d[rep(seq_len(n), each = K), , drop = FALSE]
        nd$.j <- factor(rep(seq_len(K), n), levels = lev)
        h <- matrix(stats::predict(fit0, newdata = nd, type = "response"), n, K, byrow = TRUE)
        h[is.na(h)] <- 0
        cumw <- t(apply(1 / (1 - pmin(h, 1 - 1e-8)), 1, cumprod))
        cumw <- matrix(cumw, n, K)
        w0[, seq_len(K)] <- cumw
        if (J > K) w0[, (K + 1L):J] <- cumw[, K]
      }
    }
  } else if (any(c0$artificial)) {
    # grace 0: the no_treat arm loses those who start at time 0
    fit0 <- fit_logit(as.integer(c0$artificial), d)
    p0 <- stats::predict(fit0, newdata = d, type = "response")
    w0[] <- 1 / pmax(1 - p0, 1e-8)
  }
  # treat weights: probability of having started by the end of grace
  c1 <- cl[cl$strategy == "treat", ]
  w1 <- matrix(1, n, J)
  risk_g <- d[[spec$time]] > spec$grace
  if (J > K && any(risk_g)) {
    y1 <- as.integer(!c1$artificial[risk_g])
    p <- rep(1, n)
    if (all(y1 == 1L)) {
      p[] <- 1
    } else if (!any(y1 == 1L)) {
      p[] <- NA_real_
    } else {
      fit1 <- fit_logit(y1, d[risk_g, , drop = FALSE])
      p <- stats::predict(fit1, newdata = d, type = "response")
    }
    w1[, (K + 1L):J] <- 1 / pmax(p, 1e-8)
  }
  wt <- list(no_treat = w0, treat = w1)
  # patient-intervals in follow-up in each arm
  cells <- function(s) {
    cs <- cl[cl$strategy == s, ]
    cbind(rep(seq_len(n), cs$last), unlist(lapply(cs$last, seq_len)))
  }
  if (!is.null(spec$trim)) {
    for (s in names(wt)) {
      cap <- stats::quantile(wt[[s]][cells(s)], spec$trim, na.rm = TRUE, names = FALSE)
      wt[[s]] <- pmin(wt[[s]], cap)
    }
  }
  surv <- lapply(c("treat", "no_treat"), function(s) {
    cs <- cl[cl$strategy == s, ]
    li <- rep(seq_len(n), cs$last)
    if (!length(li)) return(rep(NA_real_, J))
    jj <- unlist(lapply(cs$last, seq_len))
    yy <- as.integer(cs$event[li] == 1L & jj == cs$last[li])
    ww <- wt[[s]][cbind(li, jj)]
    if (!length(ocov)) {
      # Saturated in the intervals: the pooled logistic fit is the weighted
      # hazard of each interval (the weighted Kaplan-Meier on the grid).
      num <- tapply(ww * yy, factor(jj, levels = seq_len(J)), sum)
      den <- tapply(ww, factor(jj, levels = seq_len(J)), sum)
      hz <- ifelse(is.na(den) | den == 0, 0, num / den)
      s_bar <- cumprod(1 - hz)
      s_bar[seq_len(J) > max(jj)] <- NA_real_
      return(unname(s_bar))
    }
    dd <- if (length(ocov)) d[cs$row[li], ocov, drop = FALSE] else data.frame(row.names = seq_along(yy))
    dd$.y <- yy
    dd$.j <- factor(jj, levels = seq_len(J))
    dd$.w <- ww
    used <- sort(unique(jj))
    dd$.j <- droplevels(dd$.j)
    rhs <- c(".j", if (length(ocov)) labels(stats::terms(spec$of)))
    f <- stats::reformulate(rhs, response = ".y")
    environment(f) <- environment()
    fit <- suppressWarnings(stats::glm(f, family = stats::quasibinomial(), data = dd,
                                       weights = dd$.w))
    nd <- if (length(ocov)) d[rep(seq_len(n), each = length(used)), ocov, drop = FALSE] else
      data.frame(row.names = seq_len(n * length(used)))
    nd$.j <- factor(rep(used, n), levels = levels(dd$.j))
    h <- matrix(stats::predict(fit, newdata = nd, type = "response"), n, length(used),
                byrow = TRUE)
    hz <- matrix(0, n, J)
    hz[, used] <- h
    # intervals with nobody at risk: no information, the curve is undefined
    sv <- t(apply(1 - hz, 1, cumprod))
    sv <- matrix(sv, n, J)
    s_bar <- colMeans(sv)
    s_bar[seq_len(J) > max(used)] <- NA_real_
    s_bar
  })
  names(surv) <- c("treat", "no_treat")
  idx <- match(spec$times, g) - 1L
  S1 <- surv$treat[idx]
  S0 <- surv$no_treat[idx]
  cll <- function(s) ifelse(!is.na(s) & s > 0 & s < 1, log(-log(s)), NA_real_)
  nt <- length(spec$times)
  q <- c(cll(S1), cll(S0), S0 - S1,
         ifelse(S1 < 1 & S0 < 1, log((1 - S1) / (1 - S0)), NA_real_),
         cll(surv$treat), cll(surv$no_treat))
  key <- data.frame(
    part = c(rep("times", 4 * nt), rep("curve", 2 * J)),
    time = c(rep(spec$times, 4), rep(g[-1], 2)),
    term = c(rep(c("surv_treat", "surv_no_treat", "risk_difference", "risk_ratio"), each = nt),
             rep(c("surv_treat", "surv_no_treat"), each = J)),
    scale = c(rep("cloglog", 2 * nt), rep("identity", nt), rep("log", nt),
              rep("cloglog", 2 * J)),
    null = c(rep(NA, 2 * nt), rep(0, 2 * nt), rep(NA, 2 * J)),
    contrast = c(rep(FALSE, 2 * nt), rep(TRUE, 2 * nt), rep(FALSE, 2 * J)),
    stringsAsFactors = FALSE
  )
  out <- list(q = q, key = key, s_at = cbind(treat = S1, no_treat = S0))
  if (keep) {
    clones <- data.frame(id = d[[spec$id]][cl$row], strategy = cl$strategy, end = cl$end,
                         event = cl$event, artificial = cl$artificial,
                         censor_time = ifelse(cl$artificial, cl$end, NA_real_),
                         stringsAsFactors = FALSE)
    wsum <- do.call(rbind, lapply(names(wt), function(s) {
      cs <- cl[cl$strategy == s, ]
      li <- rep(seq_len(n), cs$last)
      jj <- unlist(lapply(cs$last, seq_len))
      w <- wt[[s]][cbind(li, jj)]
      if (!length(w)) w <- NA_real_
      data.frame(strategy = s, min = min(w), mean = mean(w), max = max(w))
    }))
    out$clones <- clones
    out$weights <- wsum
  }
  out
}

#' @export
print.mi_ccw <- function(x, ...) {
  cli::cli_h1("Target trial emulation: clone-censor-weight")
  m <- attr(x, "m")
  cl <- x$clones
  art <- tapply(cl$artificial, cl$strategy, sum)
  se <- if (attr(x, "se") == "bootstrap") paste0("patient bootstrap (", attr(x, "R"), " resamples)") else
    "none"
  cli::cli_bullets(c(
    "*" = "Strategies: treat (start within {attr(x, 'grace')}) vs no_treat (do not start within {attr(x, 'grace')}); {attr(x, 'n')} patients cloned into each.",
    "*" = "Artificially censored clones: treat {art[['treat']]}, no_treat {art[['no_treat']]}{if (m > 1L) ' (first imputation)' else ''}.",
    "*" = if (m > 1L) "{m} imputations pooled by Rubin's rules; standard errors: {se}." else
      "Complete data; standard errors: {se}.",
    "i" = "Risk = 1 - survival; risk_difference is treat minus no_treat.",
    "i" = if (attr(x, "se") == "bootstrap") "Survival is pooled on the cloglog scale and risk ratios on the log scale; their std.error is on that scale."
  ))
  show <- x$estimates
  show[] <- lapply(show, function(v) if (is.numeric(v)) signif(v, 3) else v)
  cli::cli_text("")
  print(show, row.names = FALSE)
  cli::cli_text("")
  cli::cli_text("Censoring weights:")
  w <- x$weights
  w[] <- lapply(w, function(v) if (is.numeric(v)) signif(v, 3) else v)
  print(w, row.names = FALSE)
  invisible(x)
}

#' @export
tidy.mi_ccw <- function(x, ...) {
  dplyr::as_tibble(x$estimates)
}

#' @export
plot.mi_ccw <- function(x, ...) {
  rlang::check_installed("ggplot2", reason = "to plot curves.")
  cv <- x$curves
  cv <- rbind(data.frame(time = 0, strategy = c("treat", "no_treat"), estimate = 1,
                         conf.low = 1, conf.high = 1), cv)
  cv <- cv[!is.na(cv$estimate), ]
  ggplot2::ggplot(cv, ggplot2::aes(x = .data$time, y = .data$estimate,
                                   colour = .data$strategy, fill = .data$strategy)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$conf.low, ymax = .data$conf.high),
                         alpha = 0.15, colour = NA, na.rm = TRUE) +
    ggplot2::geom_step() +
    ggplot2::labs(x = "Time", y = "Survival", colour = "Strategy", fill = "Strategy",
                  title = "Clone-censor-weight survival by strategy") +
    ggplot2::coord_cartesian(ylim = c(0, 1)) +
    ggplot2::theme_minimal()
}
