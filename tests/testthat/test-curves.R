km_f <- function() survival::Surv(time, event) ~ treated

# Pooled curve values at `times`, ordered like summary.survfit(): by
# stratum, then time (last step at or before each time).

test_that("complete-data KM equals survfit", {
  cc <- cohort_cc()
  km <- mi_km(cc, km_f())
  expect_s3_class(km, "mi_curve")
  ref <- summary(survival::survfit(km_f(), data = cc), times = c(1, 3))
  got <- curve_at_times(km, c(1, 3))
  expect_equal(got$estimate, ref$surv, tolerance = 1e-8)
  expect_message(print(km), "Kaplan-Meier")
})

test_that("weighted KM equals survfit with the same weights", {
  cc <- cohort_cc()
  w <- mi_weight(cc, ps_formula())
  cc$w <- w$weights
  km <- mi_km(cc, km_f(), weights = "w")
  ref <- summary(survival::survfit(km_f(), data = cc, weights = w, robust = TRUE),
                 times = c(1, 3, 5))
  got <- curve_at_times(km, c(1, 3, 5))
  expect_equal(got$estimate, ref$surv, tolerance = 1e-8)
  kw <- mi_km(w, km_f())
  expect_equal(curve_at_times(kw, c(1, 3, 5))$estimate, ref$surv, tolerance = 1e-8)
  expect_true(kw$weighted)
})

test_that("pooled KM over identical copies equals the single KM", {
  cc <- cohort_cc()[, c("time", "event", "treated", "age")]
  imp <- suppressWarnings(mice::mice(cc, m = 2, printFlag = FALSE, seed = 1))
  pooled <- mi_km(imp, km_f())
  single <- mi_km(cc, km_f())
  a <- curve_at_times(pooled, c(1, 3, 5))
  b <- curve_at_times(single, c(1, 3, 5))
  expect_equal(pooled$m, 2)
  expect_equal(a$estimate, b$estimate, tolerance = 1e-8)
  # No between-imputation variance: the interval is the single-data
  # interval with the normal quantile replaced by a t quantile on the
  # Barnard-Rubin degrees of freedom, (n / (n + 2)) * (n - 1) for n
  # patients in the group (complete-data df n - 1).
  n <- as.numeric(table(cc$treated))[match(b$strata, unique(b$strata))]
  df <- n / (n + 2) * (n - 1)
  ratio <- stats::qt(0.975, df) / stats::qnorm(0.975)
  q0 <- log(-log(b$estimate))
  lo <- exp(-exp(q0 + (log(-log(b$conf.low)) - q0) * ratio))
  hi <- exp(-exp(q0 + (log(-log(b$conf.high)) - q0) * ratio))
  expect_equal(a$conf.low, lo, tolerance = 1e-6)
  expect_equal(a$conf.high, hi, tolerance = 1e-6)
})

test_that("tbl_km shows survival at the requested times and a p-value", {
  cc <- cohort_cc()
  tb <- tbl_km(mi_km(cc, km_f()), times = c(1, 3, 5))
  expect_s3_class(tb, "tbl_curve")
  expect_s3_class(tb, "gtsummary")
  expect_true(all(c("stat_1", "stat_2", "stat_3") %in% names(tb$table_body)))
  expect_true("p.value" %in% names(tb$table_body))
  lr <- survival::survdiff(km_f(), data = cc)
  expect_equal(tb$table_body$p.value[1],
               stats::pchisq(lr$chisq, 1, lower.tail = FALSE), tolerance = 1e-8)
  # Survival and its log-log interval at each time, by hand from survfit.
  sf <- summary(survival::survfit(km_f(), data = cc, conf.type = "log-log"),
                times = c(1, 3, 5))
  est <- curve_at_times(mi_km(cc, km_f()), c(1, 3, 5))
  expect_equal(est$estimate, sf$surv, tolerance = 1e-8)
  expect_equal(est$conf.low, sf$lower, tolerance = 1e-6)
  expect_equal(est$conf.high, sf$upper, tolerance = 1e-6)
  expect_snapshot(snap_layout(tb))

  ti <- tbl_km(mi_km(cohort_wimp(), km_f()), times = c(1, 3))
  expect_match(ti$table_styling$source_note$source_note, "m = 2")
  expect_error(tbl_km(1, times = 1), "mi_km")
})

test_that("CIF equals the Aalen-Johansen estimate", {
  cc <- add_status(cohort_cc())
  ci <- mi_cif(cc, survival::Surv(time, status) ~ treated, cause = "relapse")
  aj <- summary(survival::survfit(survival::Surv(time, status) ~ treated, data = cc),
                times = 3)
  k <- match("relapse", aj$states)
  expect_equal(curve_at_times(ci, 3)$estimate, aj$pstate[, k], tolerance = 1e-8)
  tb <- tbl_cif(ci, times = c(1, 3))
  expect_s3_class(tb, "tbl_curve")
  expect_error(mi_cif(cc, survival::Surv(time, status) ~ treated, cause = "x"),
               "cause")
  expect_error(mi_cif(cohort_cc(), km_f(), cause = "1"), "factor")
  expect_error(tbl_km(ci, times = 1), "tbl_cif")
})

test_that("mi_plot_curve returns a ggplot", {
  skip_if_not_installed("ggplot2")
  p <- mi_plot_curve(mi_km(cohort_cc(), km_f()))
  expect_s3_class(p, "ggplot")
})

test_that("curve functions check their inputs", {
  expect_error(mi_km(1:3, km_f()), "data frame")
  expect_error(mi_km(cohort_cc(), ~ treated), "formula")
  w <- mi_weight(cohort_cc(), ps_formula())
  expect_error(mi_km(w, km_f(), weights = "age"), "cannot be combined")
})

test_that("curve tables use the requested confidence level", {
  km <- mi_km(cohort_cc(), survival::Surv(time, event) ~ treated, conf.level = 0.9)
  tb <- tbl_km(km, times = 3)
  hdr <- tb$table_styling$header$label
  expect_true(any(grepl("90% CI", hdr)))
  expect_false(any(grepl("95% CI", hdr)))
})

test_that("pooling a curve with a survival of 1 in some imputations keeps a CI", {
  r <- pool_cloglog(c(1, 0.98, 0.99), c(0, 0.01, 0.008), 0.95, stats::qnorm(0.975))
  expect_true(all(is.finite(r)))
  expect_true(r[2] <= r[1] && r[1] <= r[3])
  expect_true(r[2] >= 0 && r[3] <= 1)
  expect_equal(pool_cloglog(c(1, 1), c(0, 0), 0.95, 1.96), c(1, 1, 1))
})

test_that("vectorised pooling of curves equals pooling row by row", {
  set.seed(4)
  m <- 5
  s <- matrix(stats::runif(300, 0.05, 0.95), ncol = m)
  se <- matrix(stats::runif(300, 0.01, 0.05), ncol = m)
  s[3, 2] <- NA
  s[4, ] <- 1
  se[5, 1] <- 0
  s[6, ] <- s[6, 1]
  n <- stats::runif(nrow(s), 50, 500)
  n[7] <- Inf
  z <- stats::qnorm(0.975)
  vec <- pool_cloglog_rows(s, se, n, 0.95)
  rowwise <- t(vapply(seq_len(nrow(s)), function(r) {
    pool_cloglog(s[r, ], se[r, ], 0.95, z, n = n[r])
  }, numeric(3)))
  # Identical imputations (row 6, no between-imputation variance): older
  # versions of mice give NaN degrees of freedom there, and pool_cloglog()
  # then uses the normal quantile; pool_cloglog_rows() follows current mice.
  same <- mice::pool.scalar(rep(0.5, 3), rep(0.1, 3), n = 100, k = 1)$df
  rows <- if (is.finite(same)) seq_len(nrow(s)) else -6
  expect_equal(vec[rows, ], rowwise[rows, ], tolerance = 1e-12)
  expect_true(all(is.finite(vec[6, ])))
  one <- pool_cloglog_rows(s[, 1, drop = FALSE], se[, 1, drop = FALSE], n, 0.9)
  ref1 <- t(vapply(seq_len(nrow(s)), function(r) {
    pool_cloglog(s[r, 1], se[r, 1], 0.9, stats::qnorm(0.95), n = n[r])
  }, numeric(3)))
  expect_equal(one, ref1, tolerance = 1e-12)
})
