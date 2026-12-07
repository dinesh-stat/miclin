test_that("E-values match VanderWeele and Ding's example", {
  # RR 3.9 (1.8 to 8.7): E-values 7.26 and 3.0 (Ann Intern Med 2017).
  e <- mi_evalue(3.9, 1.8, 8.7, type = "RR")
  expect_s3_class(e, "mi_evalue")
  expect_equal(e$evalue_estimate, 3.9 + sqrt(3.9 * 2.9))
  expect_equal(round(e$evalue_estimate, 2), 7.26)
  expect_equal(e$evalue_ci, 1.8 + sqrt(1.8 * 0.8))
  expect_equal(round(e$evalue_ci, 1), 3.0)
})

test_that("protective effects, null-crossing intervals and conversions", {
  e <- mi_evalue(0.5, 0.3, 0.8, type = "RR")
  expect_equal(e$evalue_estimate, 2 + sqrt(2))
  expect_equal(e$evalue_ci, 1.25 + sqrt(1.25 * 0.25))
  expect_equal(mi_evalue(1.3, 0.9, 1.8, type = "RR")$evalue_ci, 1)
  # Common outcome: OR -> sqrt(OR); HR -> (1 - 0.5^sqrt(HR)) / (1 - 0.5^sqrt(1/HR)).
  eo <- mi_evalue(4, 2, 8, type = "OR")
  expect_equal(eo$rr, 2)
  expect_equal(eo$evalue_estimate, 2 + sqrt(2))
  hr <- 0.6
  rr <- (1 - 0.5^sqrt(hr)) / (1 - 0.5^sqrt(1 / hr))
  eh <- mi_evalue(hr, 0.5, 0.7, type = "HR")
  expect_equal(eh$rr, rr)
  expect_equal(eh$evalue_estimate, 1 / rr + sqrt(1 / rr * (1 / rr - 1)))
  # Rare outcome: the HR is used as a risk ratio.
  er <- mi_evalue(hr, 0.5, 0.7, type = "HR", rare = TRUE)
  expect_equal(er$evalue_estimate, 1 / hr + sqrt(1 / hr * (1 / hr - 1)))
  expect_equal(er$evalue_ci, 1 / 0.7 + sqrt(1 / 0.7 * (1 / 0.7 - 1)))
  # A non-null reference.
  expect_equal(mi_evalue(2, 1.5, 3, type = "RR", true = 2)$evalue_estimate, 1)
})

test_that("mi_evalue takes the treatment row of a model", {
  fit <- mi_cox(cohort_wimp(), surv_f())
  e <- mi_evalue(fit)
  td <- tidy(fit)
  expect_identical(e$type, "HR")
  expect_identical(e$term, "treated")
  expect_equal(e$estimate, td$estimate[td$term == "treated"], tolerance = 1e-10)
  expect_message(utils::capture.output(print(e)), "E-value")
  lfit <- mi_model(cohort_cc(), event ~ treated, family = "logistic")
  expect_identical(mi_evalue(lfit)$type, "OR")
  expect_error(mi_evalue(mi_model(cohort_cc(), age ~ treated, family = "linear")),
               "linear")
  expect_error(mi_evalue(2), "type")
  expect_error(mi_evalue(-1, type = "RR"), "positive")
  expect_error(mi_evalue(2, type = "XX"), "type")
})

test_that("mi_evalue never falls back to another term", {
  cc <- cohort_cc()
  cc$arm <- factor(ifelse(cc$treated == 1, "Yes", "No"), levels = c("No", "Yes"))
  # A model whose first term is not the treatment, with a factor treatment
  # (coefficient "armYes").
  fit <- mi_model(cc, survival::Surv(time, event) ~ age + arm, family = "cox")
  fit$treatment <- "arm"
  e <- mi_evalue(fit)
  expect_identical(e$term, "armYes")
  td <- tidy(fit)
  expect_equal(e$estimate, td$estimate[td$term == "armYes"], tolerance = 1e-12)
  expect_identical(mi_evalue(fit, term = "age")$term, "age")
  # A misspelled term is an error, not the first term.
  expect_error(mi_evalue(fit, term = "agee"), "matches no model term")
  # A prefix matching several terms is an error.
  fit3 <- mi_model(cc, survival::Surv(time, event) ~ treated + stage, family = "cox")
  expect_error(mi_evalue(fit3, term = "stage"), "several model terms")
  fit3$treatment <- NULL
  expect_error(mi_evalue(fit3), "no stored treatment")
})
