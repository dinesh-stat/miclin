test_that("complete-data RMST is the area under the Kaplan-Meier curve", {
  cc <- cohort_cc()
  r <- mi_rmst(cc, surv_f(), tau = 4)
  expect_s3_class(r, "mi_rmst")
  expect_identical(r$term, c("RMST 0", "RMST 1", "1 vs 0"))
  area <- function(d, tau) {
    f <- survival::survfit(survival::Surv(time, event) ~ 1, data = d)
    t <- c(0, f$time[f$time < tau], tau)
    s <- c(1, f$surv[f$time < tau])
    sum(diff(t) * s)
  }
  a0 <- area(cc[cc$treated == 0, ], 4)
  a1 <- area(cc[cc$treated == 1, ], 4)
  expect_equal(r$estimate[1:2], c(a0, a1), tolerance = 1e-10)
  expect_equal(r$estimate[3], a1 - a0, tolerance = 1e-10)
  ref <- summary(survival::survfit(surv_f(), data = cc), rmean = 4)$table
  expect_equal(r$std.error[1:2], unname(ref[, "se(rmean)"]), tolerance = 1e-10)
  expect_equal(r$std.error[3], sqrt(sum(ref[, "se(rmean)"]^2)), tolerance = 1e-10)
  expect_equal(r$p.value[3], 2 * stats::pnorm(-abs(r$estimate[3] / r$std.error[3])))
  expect_true(all(is.na(r$p.value[1:2])))
})

test_that("pooled RMST follows Rubin's rules over imputations", {
  wi <- cohort_wimp()
  r <- mi_rmst(wi, surv_f(), tau = 3)
  per <- lapply(1:2, function(i) {
    d <- causal_data(wi, i)
    f <- survival::survfit(surv_f(), data = d, weights = weights, robust = TRUE)
    summary(f, rmean = 3)$table
  })
  q <- vapply(per, function(t) t[2, "rmean"] - t[1, "rmean"], numeric(1))
  u <- vapply(per, function(t) sum(t[, "se(rmean)"]^2), numeric(1))
  pl <- mice::pool.scalar(q, u, n = Inf)
  expect_equal(r$estimate[3], pl$qbar, tolerance = 1e-10)
  expect_equal(r$std.error[3], sqrt(pl$t), tolerance = 1e-10)
  expect_output(print(r), "vs")
  expect_s3_class(tidy(r), "tbl_df")
  overall <- mi_rmst(cohort_cc(), survival::Surv(time, event) ~ 1, tau = 3)
  expect_identical(overall$term, "RMST Overall")
})

test_that("mi_rmst checks tau", {
  cc <- cohort_cc()
  expect_error(mi_rmst(cc, surv_f()), "tau")
  expect_error(mi_rmst(cc, surv_f(), tau = -1), "tau")
  expect_warning(mi_rmst(cc, surv_f(), tau = 100), "beyond")
})
