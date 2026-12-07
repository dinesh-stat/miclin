test_that("ipmw weights are the inverse of the fitted probability", {
  d <- miclin_cohort
  r <- stats::complete.cases(d)
  w <- ipmw_weights(d, ~ age + sex + treated, stabilize = FALSE)
  fit <- stats::glm(r ~ age + sex + treated, family = stats::binomial(),
                    data = cbind(d, r = as.integer(r)))
  expect_equal(w[r], unname(1 / stats::fitted(fit)[r]), tolerance = 1e-8)
  expect_true(all(w[!r] == 0))
  ws <- ipmw_weights(d, ~ age + sex + treated)
  expect_equal(ws, w * mean(r), tolerance = 1e-8)
  expect_error(ipmw_weights(d, ~ age, complete = "nope"), "nope")
  expect_error(ipmw_weights(d, treated ~ age), "one-sided")
})

test_that("ipsw weights target the population or everyone", {
  cc <- cohort_cc()
  cc$s <- as.integer(seq_len(nrow(cc)) <= 300)
  wp <- ipsw_weights(cc, ~ age + stage, "s")
  wa <- ipsw_weights(cc, ~ age + stage, "s", target = "all")
  p <- stats::fitted(stats::glm(s ~ age + stage, family = stats::binomial(), data = cc))
  expect_equal(unname(wp[cc$s == 1]), unname(((1 - p) / p)[cc$s == 1]), tolerance = 1e-8)
  expect_equal(unname(wa[cc$s == 1]), unname((1 / p)[cc$s == 1]), tolerance = 1e-8)
  expect_true(all(wp[cc$s == 0] == 0))
  cc$s[1] <- 2
  expect_error(ipsw_weights(cc, ~ age, "s"), "0/1")
})

test_that("ipcw weights are 1 / G at the horizon or event time", {
  cc <- cohort_cc()
  w <- ipcw_weights(cc, "time", "event", times = 3)
  g <- survival::survfit(survival::Surv(time, 1 - event) ~ 1, data = cc)
  # Events by the horizon: 1 / G(T-); still at risk at the horizon: 1 / G(t).
  G_left <- stats::stepfun(g$time, c(1, g$surv), right = TRUE)
  G_right <- stats::stepfun(g$time, c(1, g$surv), right = FALSE)
  ev <- cc$time <= 3 & cc$event == 1
  at_risk <- cc$time > 3
  known <- ev | at_risk
  expect_equal(w[ev], 1 / G_left(cc$time[ev]), tolerance = 1e-8)
  expect_equal(w[at_risk], rep(1 / G_right(3), sum(at_risk)), tolerance = 1e-8)
  expect_true(all(w[!known] == 0))
  wm <- ipcw_weights(cc, "time", "event", ~ age + stage, times = c(1, 3),
                     method = "cox")
  expect_equal(dim(wm), c(nrow(cc), 2L))
  expect_true(all(wm >= 0))
  expect_error(ipcw_weights(cc, "time", "event"), "times")
})

test_that("combine_weights multiplies, trims and stabilizes", {
  a <- c(1, 2, 0, 4)
  b <- c(1, 0.5, 3, 1)
  expect_equal(combine_weights(a, b), a * b)
  s <- combine_weights(a, b, stabilize = TRUE)
  expect_equal(s, c(1, 1, 0, 4) / 2)
  t <- combine_weights(c(1, 2, 3, 100), trim = 0.5)
  expect_equal(max(t), stats::quantile(c(1, 2, 3, 100), 0.5, names = FALSE))
  expect_error(combine_weights(), "at least one")
  expect_error(combine_weights(1:2, 1:3), "same length")
  expect_error(combine_weights(c(-1, 1)), "non-negative")
  expect_error(combine_weights("a"), "numeric")
  expect_error(combine_weights(1:3, trim = 2), "quantile")
})

test_that("IPCW weights match a hand calculation", {
  x <- data.frame(time = c(1, 2, 3, 3, 4, 5), event = c(1, 0, 1, 0, 0, 1))
  # Censoring Kaplan-Meier (survfit convention): censorings at 2 (5 at
  # risk), 3 (4 at risk) and 4 (2 at risk).
  g <- function(s) {
    out <- 1
    if (s >= 2) out <- out * (1 - 1 / 5)
    if (s >= 3) out <- out * (1 - 1 / 4)
    if (s >= 4) out <- out * (1 - 1 / 2)
    out
  }
  w <- ipcw_weights(x, "time", "event", times = 3)
  # Event at 1: 1/G(1-) = 1. Censored at 2: 0. Event at 3: 1/G(3-) = 1/0.8.
  # Censored at 3: 0. Followed beyond 3: 1/G(3).
  expect_equal(w, c(1, 0, 1 / g(2.999), 0, 1 / g(3), 1 / g(3)))
  expect_warning(ipcw_weights(x, "time", "event", ~ time, times = 3), "ignores")
})

test_that("Cox IPCW equals survfit predictions for each patient", {
  cc <- cohort_cc()
  w <- ipcw_weights(cc, "time", "event", ~ age + stage, times = 3, method = "cox")
  d <- cc
  d$cens <- 1L - d$event
  fit <- survival::coxph(survival::Surv(time, cens) ~ age + stage, data = d)
  for (i in c(which(cc$time > 3)[1], which(cc$time <= 3 & cc$event == 1)[1])) {
    sf <- survival::survfit(fit, newdata = d[i, ])
    s <- if (cc$time[i] > 3) 3 else cc$time[i]
    gi <- if (cc$time[i] > 3) {
      stats::stepfun(sf$time, c(1, sf$surv), right = FALSE)(s)
    } else {
      stats::stepfun(sf$time, c(1, sf$surv), right = TRUE)(s)
    }
    expect_equal(w[i], 1 / gi, tolerance = 1e-6)
  }
  expect_true(all(w[cc$time <= 3 & cc$event == 0] == 0))
})

test_that("NA, negative and non-finite weights are refused everywhere", {
  cc <- cohort_cc()
  for (bad in list(c(NA, 1), c(-1, 1), c(Inf, 1))) {
    d <- cc
    d$w <- 1
    d$w[1:2] <- bad
    expect_error(mi_cox(d, surv_f(), weights = "w"), "finite, non-negative")
    expect_error(mi_model(d, event ~ treated, family = "logistic", weights = "w"),
                 "finite, non-negative")
    expect_error(mi_km(d, surv_f(), weights = "w"), "finite, non-negative")
    expect_error(mi_rmst(d, surv_f(), tau = 2, weights = "w"), "finite, non-negative")
    expect_error(combine_weights(d$w, rep(1, nrow(d))), "finite, non-negative")
    expect_error(mi_trim_weights(d$w), "finite, non-negative")
  }
  d <- cc
  d$w <- 0
  expect_error(mi_cox(d, surv_f(), weights = "w"), "All weights are zero")
  d$w <- "a"
  expect_error(mi_km(d, surv_f(), weights = "w"), "numeric")
  # On imputed data the message names the imputation.
  imp <- cohort_imp()
  imp2 <- imp
  imp2$data$w <- c(NA, rep(1, nrow(imp2$data) - 1))
  imp2$method <- c(imp2$method, w = "")
  imp2$where <- cbind(imp2$where, w = FALSE)
  imp2$imp$w <- imp2$imp$treated
  imp2$nmis <- c(imp2$nmis, w = 0L)
  expect_error(mi_cox(imp2, surv_f(), weights = "w"), "imputation 1")
})
