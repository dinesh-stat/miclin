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
