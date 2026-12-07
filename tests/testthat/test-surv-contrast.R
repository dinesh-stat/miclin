test_that("survival differences match the Kaplan-Meier estimates by hand", {
  cc <- cohort_cc()
  r <- mi_surv_contrast(cc, surv_f(), times = c(1, 3))
  expect_s3_class(r, "mi_surv_contrast")
  sf <- summary(survival::survfit(surv_f(), data = cc), times = c(1, 3))
  s0 <- sf$surv[sf$strata == "treated=0"]
  s1 <- sf$surv[sf$strata == "treated=1"]
  e0 <- sf$std.err[sf$strata == "treated=0"]
  e1 <- sf$std.err[sf$strata == "treated=1"]
  expect_equal(r$time, c(1, 3))
  expect_identical(unique(r$term), "1 vs 0")
  expect_equal(r$estimate, s1 - s0, tolerance = 1e-10)
  expect_equal(r$std.error, sqrt(e0^2 + e1^2), tolerance = 1e-10)
  expect_equal(r$conf.low, r$estimate - stats::qnorm(0.975) * r$std.error, tolerance = 1e-10)
  rr <- mi_surv_contrast(cc, surv_f(), times = 3, measure = "ratio")
  expect_equal(rr$estimate, s1[2] / s0[2], tolerance = 1e-10)
  expect_equal(rr$std.error, sqrt(e1[2]^2 / s1[2]^2 + e0[2]^2 / s0[2]^2), tolerance = 1e-10)
  expect_message(utils::capture.output(print(r)), "Difference in survival")
  expect_s3_class(tidy(r), "tbl_df")
  expect_error(mi_surv_contrast(cc, surv_f(), times = -1), "times")
  expect_error(mi_surv_contrast(cc, survival::Surv(time, event) ~ 1, times = 1), "2 groups")
})

test_that("cumulative incidence differences and pooling over imputations", {
  cc <- add_status(cohort_cc())
  f <- survival::Surv(time, status) ~ treated
  r <- mi_surv_contrast(cc, f, times = 3, type = "cif", cause = "relapse")
  ci <- mi_cif(cc, f, cause = "relapse")
  at <- curve_at_times(ci, 3)
  expect_equal(r$estimate, diff(at$estimate), tolerance = 1e-10)
  wi <- cohort_wimp()
  p <- mi_surv_contrast(wi, surv_f(), times = 3)
  per <- lapply(1:2, function(i) {
    d <- causal_data(wi, i)
    summary(survival::survfit(surv_f(), data = d, weights = weights, robust = TRUE),
            times = 3)
  })
  q <- vapply(per, function(s) s$surv[2] - s$surv[1], numeric(1))
  u <- vapply(per, function(s) sum(s$std.err^2), numeric(1))
  n <- mean(vapply(1:2, function(i) nrow(causal_data(wi, i)), numeric(1)))
  pl <- mice::pool.scalar(q, u, n = n, k = 1)
  expect_equal(p$estimate, pl$qbar, tolerance = 1e-10)
  expect_equal(p$std.error, sqrt(pl$t), tolerance = 1e-10)
  expect_message(utils::capture.output(print(p)), "as fixed")
})
