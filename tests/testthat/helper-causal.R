# Shared, cached fixtures for the causal, model and curve tests. The
# imputation is the slowest step, so it runs once per test session.
causal_cache <- new.env(parent = emptyenv())

ps_formula <- function() {
  treated ~ age + sex + bmi + diabetes + stage + smoking + egfr + crp
}

cohort_cc <- function() {
  if (is.null(causal_cache$cc)) {
    d <- miclin_cohort
    causal_cache$cc <- d[stats::complete.cases(d), ]
  }
  causal_cache$cc
}

cohort_imp <- function() {
  if (is.null(causal_cache$imp)) {
    causal_cache$imp <- suppressMessages(mi_impute(
      miclin_cohort, treatment = "treated", time = "time", event = "event",
      id = "id", m_rule = "fixed", m = 2, seed = 2026,
      check = FALSE
    ))
  }
  causal_cache$imp
}

cohort_wimp <- function() {
  if (is.null(causal_cache$wimp)) {
    causal_cache$wimp <- mi_weight(cohort_imp(), ps_formula())
  }
  causal_cache$wimp
}

# Add a competing-risks status factor to a data frame.
add_status <- function(d, seed = 1) {
  withr::with_seed(seed, {
    u <- stats::runif(nrow(d))
  })
  d$status <- factor(ifelse(d$event == 1, ifelse(u < 0.3, "death", "relapse"),
                            "censor"),
                     levels = c("censor", "relapse", "death"))
  d
}

surv_f <- function() survival::Surv(time, event) ~ treated

# Pooled curve values at given times, one row per stratum and time.
curve_at_times <- function(km, times) {
  cv <- km$curves
  out <- lapply(unique(cv$strata), function(s) {
    d <- cv[cv$strata == s, ]
    d <- d[order(d$time), ]
    d[vapply(times, function(t) max(which(d$time <= t)), integer(1)), ]
  })
  do.call(rbind, out)
}

# M-estimation in mi_bootstrap() needs WeightIt 2.2.0 or later.
skip_if_old_weightit <- function() {
  skip_if(utils::packageVersion("WeightIt") < "2.2.0",
          "M-estimation needs WeightIt 2.2.0 or later")
}
