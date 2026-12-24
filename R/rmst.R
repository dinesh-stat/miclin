#' Restricted mean survival time
#'
#' `mi_rmst()` estimates the restricted mean survival time (RMST) up to
#' `tau` in each group, the area under the (weighted) Kaplan-Meier curve
#' from 0 to `tau`, and the difference between each group and the first.
#' The RMST does not need proportional hazards and is a useful summary when
#' survival curves cross.
#'
#' In each imputation the RMST is the area under the (weighted)
#' Kaplan-Meier curve from [survival::survfit()] (`rmean = tau`), after
#' matching or weighting when `x` comes from [mi_match()] or [mi_weight()].
#' Estimates are pooled over imputations with Rubin's rules.
#'
#' Variance: the standard errors come from the influence function of the
#' RMST (the infinitesimal jackknife, the influence of each patient on the
#' Kaplan-Meier curve integrated from 0 to `tau`), summed over patients, or
#' over matched sets after matching without replacement. Without weights
#' this equals the usual `survfit()` standard error (with delayed entry,
#' `survfit()` prints a slightly different one). With weights it is a
#' robust variance that does not change when all weights are multiplied by
#' a constant (the frequency-weight variance printed by `survfit()` does).
#' The variance of a difference is computed from the same influence
#' functions, so the pairing of matched sets is taken into account. The
#' weights are treated as fixed: the estimation of the propensity score is
#' ignored, which usually makes the intervals somewhat conservative for the
#' ATE; a bootstrap of the whole analysis that refits the propensity score
#' in each resample is the exact alternative ([mi_bootstrap()] does this
#' for regression models, not for the RMST).
#'
#' @param x A data frame, `mids`, or a result of [mi_match()] or
#'   [mi_weight()].
#' @param formula `Surv(time, event) ~ group` (or `~ 1`).
#' @param tau Restriction time. It must not exceed the largest follow-up
#'   time of any group in any imputation: beyond that the Kaplan-Meier curve
#'   is undefined and the RMST would be extrapolated, so `mi_rmst()` stops
#'   with an error. If `NULL` (the default), `tau` is set to that limit and
#'   a message says which value was used.
#' @param weights For a data frame or `mids`: optional name of a weight
#'   column.
#' @param conf.level Confidence level.
#' @param entry Optional name of a column with the time each patient enters
#'   follow-up, for delayed entry (left truncation); see [mi_km()]. The
#'   influence function then uses the risk sets of the truncated data.
#' @return An object of class `"mi_rmst"`: a data frame with one row per
#'   group (`term` = `"RMST <group>"`) and per difference (`"<group> vs
#'   <reference>"`), and columns `estimate`, `std.error`, `conf.low`,
#'   `conf.high` and `p.value` (for differences). `tidy()` returns it.
#' @export
#' @examples
#' cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
#' mi_rmst(cc, survival::Surv(time, event) ~ treated, tau = 5)
#' w <- mi_weight(cc, treated ~ age + sex + diabetes + stage)
#' mi_rmst(w, survival::Surv(time, event) ~ treated, tau = 5)
mi_rmst <- function(x, formula, tau = NULL, weights = NULL, conf.level = 0.95,
                    entry = NULL) {
  if (is_causal(x)) check_binary_design(x, "mi_rmst")
  if (!is.null(entry)) formula <- prepare_entry(x, formula, entry)
  if (!is.null(tau) &&
      (!is.numeric(tau) || length(tau) != 1L || is.na(tau) || tau <= 0)) {
    cli::cli_abort("{.arg tau} must be a single positive time.")
  }
  cv <- curve_fit(x, formula, type = "km", weights = weights, cause = NULL,
                  conf.level = conf.level)
  last <- min(vapply(cv$fits, arm_max_time, numeric(1)))
  if (is.null(tau)) {
    tau <- last
    cli::cli_inform(c("i" = "Using {.code tau = {signif(tau, 4)}}, the shortest \\
                       follow-up among the groups (smallest over imputations)."))
  } else if (tau > last) {
    cli::cli_abort(c(
      "{.arg tau} = {tau} is beyond the follow-up of at least one group.",
      "x" = "The shortest per-group follow-up is {signif(last, 4)}; the curves \\
             would be extrapolated past it.",
      "i" = "Choose {.arg tau} <= {signif(last, 4)}, or leave it out to use that value."
    ))
  }
  per <- lapply(seq_along(cv$fits), function(i) {
    tab <- summary(cv$fits[[i]], rmean = tau)$table
    if (is.null(dim(tab))) tab <- matrix(tab, nrow = 1L, dimnames = list("Overall", names(tab)))
    infl <- rmst_influence(rmst_data(cv, i), formula, tau, rownames(tab))
    list(est = tab[, "rmean"], infl = infl, groups = rownames(tab), n = tab[, "n.max"],
         sd = restricted_sd(cv$fits[[i]], tau))
  })
  groups <- strata_label(per[[1]]$groups)
  ng <- length(groups)
  est <- matrix(vapply(per, function(p) unname(p$est), numeric(ng)), nrow = ng)
  var_of <- function(p, g, ref = NULL) {
    a <- p$infl[, g]
    if (!is.null(ref)) a <- a - p$infl[, ref]
    sum(a^2)
  }
  u <- matrix(vapply(per, function(p) vapply(seq_len(ng), var_of, numeric(1), p = p),
                     numeric(ng)), nrow = ng)
  n <- matrix(vapply(per, function(p) unname(p$n), numeric(ng)), nrow = ng)
  n <- rowMeans(n)
  rows <- lapply(seq_len(ng), function(g) {
    pool_rmst(est[g, ], u[g, ], conf.level, paste("RMST", groups[g]), p = FALSE,
              n = n[g])
  })
  if (ng > 1L) {
    rows <- c(rows, lapply(seq_len(ng)[-1], function(g) {
      ud <- vapply(per, var_of, numeric(1), g = g, ref = 1L)
      pool_rmst(est[g, ] - est[1, ], ud, conf.level,
                paste(groups[g], "vs", groups[1]), p = TRUE, n = n[g] + n[1])
    }))
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  sds <- matrix(vapply(per, function(p) unname(p$sd), numeric(ng)), nrow = ng)
  structure(out, class = c("mi_rmst", "data.frame"), tau = tau, m = cv$m,
            sd = stats::setNames(sqrt(rowMeans(sds^2)), groups),
            design = cv$design, estimand = cv$estimand, conf.level = conf.level)
}

# Analysis data of imputation i as curve_fit() used it: weights in
# `weights` (1 without weighting), patients with zero weight dropped, and the
# cluster (matched set) in `.cluster`.
rmst_data <- function(cv, i) {
  d <- causal_data(cv$x, i)
  if (!is.null(cv$weights)) d$weights <- d[[cv$weights]]
  if (!cv$weighted) d$weights <- rep(1, nrow(d))
  d <- d[d$weights > 0, , drop = FALSE]
  matched <- cv$design == "matching" && !isTRUE(causal_info(cv$x)$replace)
  d$.cluster <- if (matched) d$subclass else seq_len(nrow(d))
  d
}

# Influence function of the RMST up to tau in each group: a matrix with one
# row per cluster and one column per group (in the order of `groups`, the
# survfit strata names). For patient i in a group with weighted risk sets
# Y_j, weighted events D_j at event times t_j and A_j the area under the
# Kaplan-Meier curve from t_j to tau, the influence is
# -w_i (dN_i(t_j) A_j / (Y_j - D_j) - sum_{t_j <= T_i} A_j D_j / (Y_j (Y_j - D_j))).
# The sum of squares is the infinitesimal-jackknife variance; it equals the
# Greenwood-type survfit() variance without weights and does not depend on
# the scale of the weights.
rmst_influence <- function(d, formula, tau, groups) {
  environment(formula) <- environment()
  mf <- stats::model.frame(formula, data = d, na.action = stats::na.omit)
  keep <- match(rownames(mf), rownames(d))
  y <- mf[[1]]
  w <- d$weights[keep]
  cl <- d$.cluster[keep]
  g <- if (ncol(mf) > 1L) as.character(do.call(survival::strata, as.list(mf[-1]))) else
    rep(groups[1], nrow(mf))
  ucl <- unique(cl)
  out <- matrix(0, nrow = length(ucl), ncol = length(groups))
  for (k in seq_along(groups)) {
    sel <- g == groups[k]
    if (!any(sel)) next
    ifk <- if (ncol(y) == 3L) {
      rmst_if_one(y[sel, 2], y[sel, 3], w[sel], tau, entry = y[sel, 1])
    } else {
      rmst_if_one(y[sel, 1], y[sel, 2], w[sel], tau)
    }
    agg <- rowsum(ifk, cl[sel], reorder = FALSE)
    out[match(rownames(agg), as.character(ucl)), k] <- agg[, 1]
  }
  out
}

rmst_if_one <- function(time, status, w, tau, entry = NULL) {
  tj <- sort(unique(time[status > 0 & time <= tau]))
  if (length(tj) == 0L) return(numeric(length(time)))
  ev <- status > 0 & time <= tau
  # weighted number at risk just before each event time
  ws <- w[order(time)]
  y <- rev(cumsum(rev(ws)))[findInterval(tj, sort(time), left.open = TRUE) + 1L]
  if (!is.null(entry)) {
    # delayed entry: at risk at t only when entry < t <= time
    we <- w[order(entry)]
    late <- c(rev(cumsum(rev(we))), 0)[findInterval(tj, sort(entry), left.open = TRUE) + 1L]
    y <- y - late
  }
  dd <- as.numeric(rowsum(w[ev], time[ev], reorder = TRUE)[, 1])
  s <- cumprod(1 - dd / y)
  # area under S from t_j to tau: S is s_j on [t_j, t_{j+1})
  width <- diff(c(tj, tau))
  a <- rev(cumsum(rev(s * width)))
  # exact Kaplan-Meier derivative: d log(1 - D/Y) gives the factor 1/(Y - D)
  rem <- y - dd
  c1 <- ifelse(rem > 0, a / rem, 0)
  ch <- cumsum(c1 * dd / y)
  pos <- findInterval(time, tj)
  term2 <- c(0, ch)[pos + 1L]
  if (!is.null(entry)) term2 <- term2 - c(0, ch)[findInterval(entry, tj) + 1L]
  term1 <- numeric(length(time))
  term1[ev] <- c1[match(time[ev], tj)]
  -w * (term1 - term2)
}

# Largest follow-up time in each stratum of a survfit; returns the smallest.
arm_max_time <- function(f) {
  if (is.null(f$strata)) return(max(f$time))
  arm <- rep(seq_along(f$strata), f$strata)
  min(vapply(split(f$time, arm), max, numeric(1)))
}

# Rubin's rules for one RMST or difference; n (patients in the groups) is
# the complete-data sample size for the Barnard-Rubin degrees of freedom.
pool_rmst <- function(q, u, conf.level, term, p, n = Inf) {
  m <- length(q)
  if (m == 1L) {
    qbar <- q
    se <- sqrt(u)
    crit <- stats::qnorm(1 - (1 - conf.level) / 2)
    df <- Inf
  } else {
    pl <- mice::pool.scalar(q, u, n = n, k = 1)
    qbar <- pl$qbar
    se <- sqrt(pl$t)
    df <- pl$df
    crit <- stats::qt(1 - (1 - conf.level) / 2, df)
  }
  data.frame(term = term, estimate = qbar, std.error = se,
             conf.low = qbar - crit * se, conf.high = qbar + crit * se,
             p.value = if (p) 2 * stats::pt(-abs(qbar / se), df) else NA_real_,
             stringsAsFactors = FALSE)
}

#' @export
print.mi_rmst <- function(x, ...) {
  if (is.null(attr(x, "tau"))) return(NextMethod())
  cli::cli_h1("Restricted mean survival time up to {attr(x, 'tau')}")
  design <- switch(attr(x, "design"),
                   matching = paste0("matching (", attr(x, "estimand"), ")"),
                   weighting = paste0("weighting (", attr(x, "estimand"), ")"),
                   weights = "user-supplied weights", "no matching or weighting")
  cli::cli_bullets(c(
    "*" = if (attr(x, "m") > 1L) "{attr(x, 'm')} imputations pooled by Rubin's rules \\
          (Barnard-Rubin degrees of freedom); {design}." else
      "Complete data; {design}.",
    "*" = "Differences are against the first group.",
    "i" = if (attr(x, "design") %in% c("matching", "weighting")) trimws(fixed_weights_note(attr(x, "design"), 2L, model = FALSE))
  ))
  show <- tidy.mi_rmst(x)
  show[] <- lapply(show, function(v) if (is.numeric(v)) signif(v, 3) else v)
  cli::cli_text("")
  print(as.data.frame(show), row.names = FALSE)
  invisible(x)
}

#' @rdname mi_rmst
#' @param ... Not used.
#' @export
tidy.mi_rmst <- function(x, ...) {
  out <- as.data.frame(unclass(x))
  for (a in c("tau", "m", "design", "estimand", "conf.level")) attr(out, a) <- NULL
  dplyr::as_tibble(out)
}

# Standard deviation of the restricted survival time min(T, tau) in each
# stratum of a Kaplan-Meier fit: Var = 2 * int_0^tau t S(t) dt - RMST^2.
restricted_sd <- function(fit, tau) {
  one <- function(time, surv) {
    keep <- time < tau
    t <- c(0, time[keep], tau)
    s <- c(1, surv[keep])
    mu <- sum(s * diff(t))
    m2 <- sum(s * diff(t^2))
    sqrt(max(m2 - mu^2, 0))
  }
  if (is.null(fit$strata)) return(c(Overall = one(fit$time, fit$surv)))
  k <- rep(seq_along(fit$strata), fit$strata)
  vapply(seq_along(fit$strata), function(j) one(fit$time[k == j], fit$surv[k == j]),
         numeric(1))
}
