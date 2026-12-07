test_that("complete-data PH test equals cox.zph", {
  cc <- cohort_cc()
  fit <- mi_cox(cc, survival::Surv(time, event) ~ treated + age)
  ph <- mi_ph_test(fit)
  ref <- survival::cox.zph(fit$fit)$table
  expect_s3_class(ph, "mi_ph_test")
  expect_identical(ph$term, rownames(ref))
  expect_equal(ph$statistic, unname(ref[, "chisq"]), tolerance = 1e-10)
  expect_equal(ph$p.value, unname(ref[, "p"]), tolerance = 1e-10)
  expect_output(print(ph), "GLOBAL")
  expect_s3_class(tidy(ph), "tbl_df")
})

test_that("D2 pooling follows the published formula", {
  d <- c(3.1, 4.5, 2.2, 5.0)
  k <- 2
  m <- length(d)
  r <- (1 + 1 / m) * stats::var(sqrt(d))
  stat <- (mean(d) / k - (m + 1) / (m - 1) * r) / (1 + r)
  df2 <- k^(-3 / m) * (m - 1) * (1 + 1 / r)^2
  p <- pool_d2(d, k)
  expect_equal(p$statistic, stat)
  expect_equal(p$df2, df2)
  expect_equal(p$p.value, stats::pf(stat, k, df2, lower.tail = FALSE))
  # Identical statistics: no between-imputation variance, chi-square / k.
  same <- pool_d2(rep(4, 3), 2)
  expect_equal(same$statistic, 2)
  expect_equal(same$p.value, stats::pchisq(4, 2, lower.tail = FALSE))
})

test_that("pooled PH test pools each term and reports the share below 0.05", {
  fit <- mi_cox(cohort_imp(), survival::Surv(time, event) ~ treated + age + bmi)
  ph <- mi_ph_test(fit)
  per <- attr(ph, "per_imputation")
  expect_identical(ph$term, c("treated", "age", "bmi", "GLOBAL"))
  expect_equal(nrow(per), 2L * 4L)
  b <- per[per$term == "bmi", ]
  ref <- pool_d2(b$chisq, b$df[1])
  expect_equal(ph$p.value[ph$term == "bmi"], ref$p.value)
  expect_equal(ph$share_p_below_05[ph$term == "bmi"], mean(b$p < 0.05))
  expect_equal(ph$df1[ph$term == "GLOBAL"], 3)
  expect_true(all(ph$p.value >= 0 & ph$p.value <= 1))
  expect_message(utils::capture.output(print(ph)), "D2")
})

test_that("PH test works for weighted and Fine-Gray models and checks input", {
  wfit <- mi_cox(cohort_wimp(), surv_f())
  expect_s3_class(mi_ph_test(wfit), "mi_ph_test")
  fg <- mi_finegray(add_status(cohort_cc()), survival::Surv(time, status) ~ treated,
                    cause = "relapse")
  expect_identical(mi_ph_test(fg)$term, c("treated", "GLOBAL"))
  lin <- mi_model(cohort_cc(), age ~ treated, family = "linear")
  expect_error(mi_ph_test(lin), "Cox or Fine-Gray")
  expect_error(mi_ph_test(1), "Cox or Fine-Gray")
})
