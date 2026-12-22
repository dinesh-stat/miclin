ipcw_data <- function() {
  miclin_cohort[, c("id", "age", "stage", "treated", "time", "event")]
}

test_that("ipcw_split() splits follow-up into start-stop intervals", {
  d <- ipcw_data()
  long <- ipcw_split(d, "time", "event", times = c(1, 2, 5), id = "id")
  expect_identical(names(long)[1:4], c("id", "tstart", "time", "event"))
  expect_true("ipcw" %in% names(long))
  expect_equal(sum(long$event), sum(d$event))
  by_id <- split(long, long$id)
  ok <- vapply(by_id, function(p) {
    p <- p[order(p$tstart), ]
    orig <- d[d$id == p$id[1], ]
    all(p$tstart[-1] == p$time[-nrow(p)]) && p$tstart[1] == 0 &&
      p$time[nrow(p)] == orig$time && sum(p$event) == orig$event &&
      (orig$event == 0 || p$event[nrow(p)] == 1)
  }, logical(1))
  expect_true(all(ok))
  # without id a row-number id is added
  long2 <- ipcw_split(d[, -1], "time", "event", times = 2)
  expect_identical(names(long2)[1], ".id")
})

test_that("Kaplan-Meier weights leave the Kaplan-Meier curve unchanged", {
  d <- ipcw_data()
  long <- ipcw_split(d, "time", "event", id = "id")
  fw <- survival::survfit(survival::Surv(tstart, time, event) ~ treated, data = long,
                          weights = ipcw, id = id)
  f0 <- survival::survfit(survival::Surv(time, event) ~ treated, data = d)
  s_w <- summary(fw, times = c(1, 3, 5))$surv
  s_0 <- summary(f0, times = c(1, 3, 5))$surv
  expect_equal(s_w, s_0, tolerance = 1e-8)
  expect_true(all(long$ipcw >= 1))
})

test_that("Cox weights match the fixed-horizon weights at the event times", {
  d <- ipcw_data()
  expect_warning(long <- ipcw_split(d, "time", "event", formula = ~ age + stage,
                                    method = "cox", id = "id"),
                 "largest censoring weight")
  fixed <- ipcw_weights(d, "time", "event", formula = ~ age + stage, method = "cox",
                        times = max(d$time))
  ev_rows <- long[long$event == 1, ]
  expect_equal(ev_rows$ipcw, fixed[match(ev_rows$id, d$id)])
  st <- ipcw_split(d, "time", "event", formula = ~ age + stage, method = "cox",
                   id = "id", stabilize = TRUE, times = c(2, 4))
  expect_lt(abs(mean(st$ipcw) - 1), 0.2)
})

test_that("Cox weights correct for censoring that depends on a covariate", {
  # Censoring depends on x, which also drives the event: the naive
  # Kaplan-Meier curve is biased; the IPCW curve agrees with the curve
  # standardized over x (both consistent for the marginal survival).
  n <- 4000
  withr::with_seed(1, {
    x <- stats::rbinom(n, 1, 0.5)
    t_event <- stats::rexp(n, ifelse(x == 1, 0.6, 0.1))
    t_cens <- stats::rexp(n, ifelse(x == 1, 0.02, 0.3))
  })
  d <- data.frame(x = x, time = pmin(t_event, t_cens),
                  event = as.integer(t_event <= t_cens))
  naive <- summary(survival::survfit(survival::Surv(time, event) ~ 1, data = d),
                   times = 2)$surv
  sk <- summary(survival::survfit(survival::Surv(time, event) ~ x, data = d),
                times = 2)$surv
  standardized <- sum(sk * c(mean(x == 0), mean(x == 1)))
  long <- suppressWarnings(ipcw_split(d, "time", "event", formula = ~x, method = "cox"))
  fw <- survival::survfit(survival::Surv(tstart, time, event) ~ 1, data = long,
                          weights = ipcw, id = .id)
  adj <- summary(fw, times = 2)$surv
  expect_gt(abs(naive - standardized), 0.02)
  expect_lt(abs(adj - standardized), 0.005)
})

test_that("ipcw_split() validates its input", {
  d <- ipcw_data()
  expect_error(ipcw_split(d, "time", "event", formula = ~ nope, method = "cox"), "not found")
  expect_warning(ipcw_split(d, "time", "event", formula = ~ age, times = 2), "ignores")
  expect_error(ipcw_split(d, "time", "event", times = "a"), "cut points")
  d2 <- d
  d2$ipcw <- 1
  expect_error(ipcw_split(d2, "time", "event"), "already has")
  d3 <- d
  d3$time[1] <- NA
  expect_error(ipcw_split(d3, "time", "event"), "non-negative")
  d4 <- d
  d4$age[1] <- NA
  expect_error(ipcw_split(d4, "time", "event", formula = ~ age, method = "cox"),
               "fully observed")
  expect_error(ipcw_split(d, "time", "event", start = c("a", "b")), "single column")
  d5 <- d[, -1]
  d5$.id <- 1
  expect_error(ipcw_split(d5, "time", "event"), "give")
})

test_that("ipcw_split() summarises, truncates and warns about extreme weights (V9)", {
  set.seed(5)
  n <- 400
  d <- data.frame(id = seq_len(n), x = stats::rnorm(n))
  ct <- stats::rexp(n, exp(1.2 * d$x))
  et <- stats::rexp(n, 0.1)
  d$time <- pmin(ct, et, 10)
  d$event <- as.integer(et <= pmin(ct, 10))
  expect_warning(long <- ipcw_split(d, "time", "event", formula = ~x, method = "cox",
                                    id = "id", stabilize = TRUE),
                 "largest censoring weight")
  s <- attr(long, "ipcw_summary")
  expect_named(s, c("min", "mean", "median", "q99", "max"))
  expect_equal(s[["max"]], max(long$ipcw))
  tr <- suppressWarnings(ipcw_split(d, "time", "event", formula = ~x, method = "cox",
                                    id = "id", stabilize = TRUE, trim = 0.95))
  cap <- attr(tr, "ipcw_trim")
  expect_equal(max(tr$ipcw), cap)
  expect_equal(cap, unname(stats::quantile(long$ipcw[long$ipcw > 0], 0.95)))
  expect_error(ipcw_split(d, "time", "event", trim = 2), "upper quantile")
  cc <- miclin_cohort[, c("id", "time", "event")]
  expect_no_warning(ipcw_split(cc, "time", "event", id = "id"))
  expect_no_warning(ipcw_split(d, "time", "event", formula = ~x, method = "cox",
                               id = "id", stabilize = TRUE, trim = 0.9))
})
