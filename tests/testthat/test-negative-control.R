nc_data <- function() {
  d <- cohort_cc()
  withr::with_seed(21, {
    for (k in 1:3) {
      rate <- exp(-4 + 0.03 * d$age + 0.4 * (d$diabetes == "Yes"))
      d[[paste0("nc_time", k)]] <- pmin(stats::rexp(nrow(d), rate), 8)
      d[[paste0("nc_event", k)]] <- as.integer(d[[paste0("nc_time", k)]] < 8)
    }
  })
  d
}

nc_formulas <- function() {
  list(nc1 = survival::Surv(nc_time1, nc_event1) ~ treated,
       nc2 = survival::Surv(nc_time2, nc_event2) ~ treated,
       nc3 = survival::Surv(nc_time3, nc_event3) ~ treated)
}

test_that("mi_negative_control() repeats the analysis for each outcome", {
  d <- nc_data()
  w <- mi_weight(d, treated ~ age + sex + diabetes + stage)
  expect_warning(nc <- mi_negative_control(w, nc_formulas()), "Only 3")
  est <- nc$estimates
  expect_identical(est$outcome, c("nc1", "nc2", "nc3"))
  ref <- tidy(mi_cox(w, nc_formulas()$nc2))
  expect_equal(est$estimate[2], ref$estimate[ref$term == "treated"])
  expect_equal(est$std.error[2], ref$std.error[ref$term == "treated"])
  expect_identical(est$excludes_null, est$conf.low > 1 | est$conf.high < 1)
  expect_true(all(abs(log(est$estimate)) < 0.5))
  expect_named(nc$null, c("mean", "sd", "se_mean"))
  expect_null(nc$calibrated)
  expect_message(utils::capture.output(print(nc)), "3 negative control")
  expect_s3_class(tidy(nc), "tbl_df")
})

test_that("the empirical null is the maximum likelihood estimate", {
  b <- c(0.1, 0.3, -0.05, 0.2)
  se <- c(0.1, 0.15, 0.12, 0.08)
  emp <- empirical_null(b, se)
  nll <- function(mu, tau) -sum(stats::dnorm(b, mu, sqrt(tau^2 + se^2), log = TRUE))
  best <- nll(emp[["mean"]], emp[["sd"]])
  expect_lte(best, nll(emp[["mean"]] + 0.01, emp[["sd"]]) + 1e-8)
  expect_lte(best, nll(emp[["mean"]], emp[["sd"]] * 1.05 + 1e-3) + 1e-8)
  # identical estimates with large SEs give a zero between-outcome SD
  emp0 <- empirical_null(c(0.1, 0.1, 0.1), c(0.5, 0.5, 0.5))
  expect_equal(emp0[["mean"]], 0.1, tolerance = 1e-4)
  expect_identical(emp0[["sd"]], 0)
})

test_that("the primary estimate is calibrated with the empirical null", {
  d <- nc_data()
  w <- mi_weight(d, treated ~ age + sex + diabetes + stage)
  primary <- mi_cox(w, survival::Surv(time, event) ~ treated)
  expect_warning(nc <- mi_negative_control(w, nc_formulas(), primary = primary), "Only 3")
  cal <- nc$calibrated
  p <- tidy(primary)
  b <- log(p$estimate[p$term == "treated"])
  se <- sqrt(p$std.error[p$term == "treated"]^2 + nc$null[["sd"]]^2 +
               nc$null[["se_mean"]]^2)
  expect_equal(cal$calibrated, exp(b - nc$null[["mean"]]))
  expect_equal(cal$std.error, se)
  expect_equal(cal$conf.high, exp(b - nc$null[["mean"]] + stats::qnorm(0.975) * se))
  expect_message(utils::capture.output(print(nc)), "Calibrated")
})

test_that("imputed data and other families work", {
  imp <- cohort_imp()
  ev3 <- as.integer(imp$data$event == 1 & imp$data$time <= 3)
  set.seed(3)
  nc_bin <- stats::rbinom(nrow(imp$data), 1, 0.3)
  imp2 <- mice::cbind(imp, data.frame(ev3 = ev3, nc_bin = nc_bin))
  nc <- mi_negative_control(imp2, nc_bin ~ treated + age, family = "logistic",
                            term = "treated")
  expect_identical(nrow(nc$estimates), 1L)
  expect_null(nc$null)
  expect_warning(
    mi_negative_control(imp2, list(a = nc_bin ~ treated), family = "logistic",
                        primary = mi_model(imp2, ev3 ~ treated, family = "logistic"),
                        term = "treated"),
    "three"
  )
})

test_that("mi_negative_control() validates its input", {
  d <- nc_data()
  expect_error(mi_negative_control(d, list("a")), "formulas")
  expect_error(mi_negative_control(d, nc_formulas(), family = c("cox", "cox")), "one per")
  expect_error(mi_negative_control(d, nc_formulas(), family = "finegray"), "must be one of")
  expect_error(mi_negative_control(d, list(nc_event1 ~ treated, nc_time1 ~ treated),
                                   family = c("logistic", "linear")), "separate")
  expect_error(mi_negative_control(d, nc_formulas(), primary = 1), "primary")
  nc <- mi_negative_control(d, list(nc_event1 ~ treated + age), family = "logistic",
                            term = "treated")
  expect_identical(nc$estimates$outcome, "nc_event1")
})

test_that("few controls warn and the calibration keeps the null's uncertainty (V6)", {
  d <- nc_data()
  w <- mi_weight(d, treated ~ age + sex + diabetes + stage)
  primary <- mi_cox(w, survival::Surv(time, event) ~ treated)
  expect_warning(nc <- mi_negative_control(w, nc_formulas(), primary = primary),
                 "Only 3 negative control")
  p <- tidy(primary)
  se_p <- p$std.error[p$term == "treated"]
  expect_gt(nc$calibrated$std.error, se_p)
  expect_gt(nc$null[["se_mean"]], 0)
  emp0 <- empirical_null(c(0.1, 0.1, 0.1), c(0.5, 0.5, 0.5))
  expect_identical(emp0[["sd"]], 0)
  expect_equal(emp0[["se_mean"]], 0.5 / sqrt(3))
})

test_that("an empirical null SD of 0 is never silent, also with 5 controls (V6)", {
  d <- cohort_cc()
  withr::with_seed(22, {
    for (k in 1:5) {
      rate <- exp(-4 + 0.03 * d$age)
      d[[paste0("t", k)]] <- pmin(stats::rexp(nrow(d), rate), 8)
      d[[paste0("e", k)]] <- as.integer(d[[paste0("t", k)]] < 8)
    }
  })
  fs <- lapply(1:5, function(k) {
    stats::as.formula(paste0("survival::Surv(t", k, ", e", k, ") ~ treated"))
  })
  names(fs) <- paste0("nc", 1:5)
  w <- suppressMessages(mi_weight(d, treated ~ age + sex + diabetes + stage))
  ws <- capture_warnings(nc <- mi_negative_control(w, fs))
  if (nc$null[["sd"]] == 0) {
    expect_true(any(grepl("SD is estimated as 0", ws)))
  } else {
    expect_false(any(grepl("Only", ws)))
  }
  # the decision itself, with a null whose SD is 0 and 6 controls
  emp <- empirical_null(rep(0.1, 6), rep(0.5, 6))
  expect_identical(emp[["sd"]], 0)
  expect_warning(warn_empirical_null(emp, 6L), "SD is estimated as 0")
  expect_warning(warn_empirical_null(emp, 3L), "Only 3")
  expect_no_warning(warn_empirical_null(c(mean = 0, sd = 0.1, se_mean = 0.05), 6L))
})
