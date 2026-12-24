#' Simulate a cohort with a known treatment effect
#'
#' `mi_simulate()` generates an observational cohort whose true effects are
#' known, to check an analysis or compare methods. Patients have a
#' confounded binary treatment, a survival outcome, covariates missing at
#' random and, optionally, a competing event and clustering by site.
#'
#' The data are generated as follows:
#'
#' * covariates: `age` (normal, mean 60, SD 10), `sex` (binary),
#'   `stage` (factor with 3 levels), `biomarker` (standard normal,
#'   correlated with age);
#' * treatment: logistic in the covariates, with log odds ratios multiplied
#'   by `confounding` (0 for a randomised treatment);
#' * event time: Weibull proportional hazards with shape 1.2, conditional
#'   log hazard ratio `effect` for treatment and covariate effects
#'   multiplied by `confounding`, plus a normal site effect (SD
#'   `cluster_sd`) with `clusters`;
#' * competing event (with `competing`): an independent exponential time
#'   not affected by treatment, scaled so that about that share of patients
#'   would have it first;
#' * censoring: uniform drop-out and administrative censoring at
#'   `follow_up`;
#' * missing values: `biomarker` and `stage` are set missing at random with
#'   probability depending on the observed `age` and treatment, averaging
#'   `missing`.
#'
#' The truth is computed from the potential outcomes of every patient
#' (both event times are drawn with the same random numbers, so they
#' differ only by treatment): the survival (or cumulative incidence) under
#' treatment and under control at `times`, their difference, and the
#' restricted mean survival times up to `follow_up`, for the patients
#' simulated (sample averages) and for the treated (ATT). The conditional
#' hazard ratio is `exp(effect)`; the marginal hazard ratio is not
#' constant over time and is not given.
#'
#' @param n Number of patients.
#' @param effect Conditional log hazard ratio of treatment.
#' @param confounding Multiplier of the covariate effects on treatment and
#'   outcome (0 for none).
#' @param missing Average proportion of missing `biomarker` and `stage`
#'   values (0 for complete data).
#' @param competing Approximate proportion with a competing event first
#'   (`0` for none).
#' @param clusters Number of sites (`NULL` or 1 for none).
#' @param cluster_sd SD of the site effect on the log hazard.
#' @param follow_up Administrative end of follow-up.
#' @param times Times at which the true survival is given.
#' @param seed Optional seed; the session's random number stream is kept.
#' @return A data frame with `id`, `age`, `sex`, `stage`, `biomarker`,
#'   `treated`, `time`, `event` (and `status`, a factor
#'   censor/event/competing, with `competing`; `site` with `clusters`). The
#'   attribute `"truth"` is a list with `log_hr`, `hr`, `survival` (a data
#'   frame by time: `s1`, `s0`, `difference` for all patients and `att_s1`,
#'   `att_s0`, `att_difference` for the treated; for a competing event the
#'   cumulative incidence of the event, `cif1`, `cif0`, `difference`),
#'   `rmst` (`rmst1`, `rmst0`, `difference`, up to `follow_up`; `NULL` with
#'   a competing event) and the
#'   potential event times `t1` and `t0`; `"settings"` has the arguments.
#' @export
#' @examples
#' d <- mi_simulate(500, effect = log(0.7), seed = 1)
#' attr(d, "truth")$survival
#' summary(survival::coxph(survival::Surv(time, event) ~ treated + age + sex +
#'                           stage + biomarker, data = d))$coefficients["treated", ]
mi_simulate <- function(n = 1000L, effect = log(0.7), confounding = 1, missing = 0.2,
                        competing = 0, clusters = NULL, cluster_sd = 0.5,
                        follow_up = 5, times = c(1, 2, 3), seed = NULL) {
  check_count(n, "n", min = 20L)
  num <- function(v, nm, lo = -Inf, hi = Inf) {
    if (!is.numeric(v) || length(v) != 1L || is.na(v) || v < lo || v > hi) {
      cli::cli_abort("{.arg {nm}} must be a single number in [{lo}, {hi}].", call = rlang::caller_env(2))
    }
  }
  num(effect, "effect")
  num(confounding, "confounding", 0)
  num(missing, "missing", 0, 0.8)
  num(competing, "competing", 0, 0.8)
  num(cluster_sd, "cluster_sd", 0)
  num(follow_up, "follow_up", 0)
  if (!is.null(clusters)) check_count(clusters, "clusters", min = 1L)
  if (!is.numeric(times) || !length(times) || any(times <= 0 | times > follow_up)) {
    cli::cli_abort("{.arg times} must be positive and at most {.arg follow_up}.")
  }
  settings <- as.list(environment())
  with_kept_seed(seed, {
    age <- stats::rnorm(n, 60, 10)
    sex <- stats::rbinom(n, 1, 0.5)
    stage <- cut(stats::rnorm(n, 0.02 * (age - 60)), c(-Inf, -0.5, 0.6, Inf),
                 labels = c("I", "II", "III"))
    biomarker <- 0.3 * (age - 60) / 10 + stats::rnorm(n, sd = sqrt(1 - 0.09))
    stage_n <- as.integer(stage) - 1L
    lp_a <- -0.3 + confounding * (0.04 * (age - 60) + 0.4 * sex + 0.35 * stage_n +
                                    0.4 * biomarker)
    treated <- stats::rbinom(n, 1, stats::plogis(lp_a))
    site <- NULL
    u_site <- 0
    if (!is.null(clusters) && clusters > 1L) {
      site <- sample.int(clusters, n, replace = TRUE)
      u_site <- stats::rnorm(clusters, sd = cluster_sd)[site]
    }
    lp_y <- confounding * (0.03 * (age - 60) + 0.2 * sex + 0.45 * stage_n + 0.35 * biomarker) +
      u_site
    shape <- 1.2
    scale0 <- 0.12
    u <- stats::runif(n)
    # potential event times with the same random number
    t_of <- function(a) (-log(u) / (scale0 * exp(lp_y + effect * a)))^(1 / shape)
    t1 <- t_of(1)
    t0 <- t_of(0)
    tc <- rep(Inf, n)
    if (competing > 0) {
      # competing hazard so that about `competing` of the controls have it first
      rate_c <- competing_rate(competing, scale0, shape, lp_y, follow_up)
      tc <- stats::rexp(n, rate_c)
    }
    drop <- stats::runif(n, 0, 3 * follow_up)
    cens <- pmin(drop, follow_up)
    t_obs <- ifelse(treated == 1, t1, t0)
    time <- pmin(t_obs, tc, cens)
    status <- ifelse(time == t_obs & t_obs <= cens, "event",
                     ifelse(time == tc & tc <= cens, "competing", "censor"))
    d <- data.frame(id = seq_len(n), age = age, sex = sex, stage = stage,
                    biomarker = biomarker, treated = treated, time = time,
                    event = as.integer(status == "event"))
    if (competing > 0) {
      d$status <- factor(status, levels = c("censor", "event", "competing"))
    }
    if (!is.null(site)) d$site <- factor(site)
    if (missing > 0) {
      lp_m <- stats::qlogis(missing) + 0.04 * (age - 60) + 0.5 * (treated - mean(treated))
      d$biomarker[stats::runif(n) < stats::plogis(lp_m)] <- NA
      d$stage[stats::runif(n) < stats::plogis(lp_m - 0.3)] <- NA
    }
    truth <- simulate_truth(t1, t0, tc, treated, times, follow_up, competing > 0, effect)
  })
  attr(d, "truth") <- truth
  attr(d, "settings") <- settings[setdiff(names(settings), "num")]
  d
}

# Rate of an exponential competing time that comes first for about a share
# p of untreated patients by the end of follow-up.
competing_rate <- function(p, scale0, shape, lp, follow_up) {
  f <- function(r) {
    # share with the competing time before the event time, averaged over lp
    mean(vapply(stats::quantile(lp, c(0.1, 0.3, 0.5, 0.7, 0.9)), function(l) {
      s <- function(t) exp(-scale0 * exp(l) * t^shape - r * t)
      stats::integrate(function(t) r * s(t), 0, follow_up)$value
    }, numeric(1))) - p
  }
  hi <- 1
  while (f(hi) < 0 && hi < 1e4) hi <- hi * 2
  stats::uniroot(f, c(1e-6, hi))$root
}

simulate_truth <- function(t1, t0, tc, treated, times, follow_up, competing, effect) {
  if (competing) {
    cif <- function(t, ev) mean(ev <= t & ev < tc)
    surv <- data.frame(time = times,
                       cif1 = vapply(times, cif, numeric(1), ev = t1),
                       cif0 = vapply(times, cif, numeric(1), ev = t0))
    surv$difference <- surv$cif1 - surv$cif0
    tr <- treated == 1
    surv$att_cif1 <- vapply(times, function(t) mean(t1[tr] <= t & t1[tr] < tc[tr]), numeric(1))
    surv$att_cif0 <- vapply(times, function(t) mean(t0[tr] <= t & t0[tr] < tc[tr]), numeric(1))
    surv$att_difference <- surv$att_cif1 - surv$att_cif0
  } else {
    surv <- data.frame(time = times,
                       s1 = vapply(times, function(t) mean(t1 > t), numeric(1)),
                       s0 = vapply(times, function(t) mean(t0 > t), numeric(1)))
    surv$difference <- surv$s1 - surv$s0
    tr <- treated == 1
    surv$att_s1 <- vapply(times, function(t) mean(t1[tr] > t), numeric(1))
    surv$att_s0 <- vapply(times, function(t) mean(t0[tr] > t), numeric(1))
    surv$att_difference <- surv$att_s1 - surv$att_s0
  }
  rmst <- NULL
  if (!competing) {
    rmst <- c(rmst1 = mean(pmin(t1, follow_up)), rmst0 = mean(pmin(t0, follow_up)))
    rmst <- c(rmst, difference = unname(rmst[1] - rmst[2]))
  }
  list(log_hr = effect, hr = exp(effect), survival = surv, rmst = rmst, tau = follow_up,
       t1 = t1, t0 = t0)
}
