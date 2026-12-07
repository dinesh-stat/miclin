test_that("zero events stop models with a clear message and warn for curves", {
  z <- cohort_cc()
  z$event <- 0
  expect_error(mi_cox(z, surv_f()), "no events")
  expect_error(mi_model(z, event ~ treated, family = "logistic"), "no events")
  expect_warning(mi_km(z, surv_f()), "no events")
  imp <- cohort_imp()
  imp2 <- imp
  imp2$data$event <- 0
  expect_error(mi_cox(imp2, surv_f()), "no events in imputation 1")
})

test_that("an empty cause level is caught", {
  s <- cohort_cc()
  s$status <- factor(ifelse(s$event == 1, "relapse", "censor"),
                     levels = c("censor", "relapse", "death"))
  f <- survival::Surv(time, status) ~ treated
  expect_error(mi_finegray(s, f, cause = "death"), "no events of cause \"death\"")
  expect_warning(mi_cif(s, f, cause = "death"), "no events of cause")
  expect_s3_class(mi_finegray(s, f, cause = "relapse"), "mi_single")
})

test_that("m = 1 works and says there is no between-imputation variance", {
  imp1 <- suppressMessages(mi_impute(miclin_cohort, treatment = "treated",
                                     time = "time", event = "event", id = "id",
                                     m_rule = "fixed", m = 1, seed = 1))
  expect_message(fit <- mi_cox(imp1, surv_f()), "no\\s+between-imputation variance")
  expect_s3_class(fit, "mi_single")
  expect_true(fit$imputed)
  ref <- survival::coxph(surv_f(), data = mice::complete(imp1, 1))
  expect_equal(unname(stats::coef(fit$fit)), unname(stats::coef(ref)))
  expect_message(utils::capture.output(print(fit)), "One imputation")
  tb <- gtsummary::tbl_regression(fit)
  expect_match(tb$table_styling$source_note$source_note, "single imputation")
  r <- mi_rmst(imp1, surv_f(), tau = 3)
  expect_equal(attr(r, "m"), 1L)
  expect_true(all(is.finite(r$std.error)))
  km <- mi_km(imp1, surv_f())
  expect_message(utils::capture.output(print(km)), "One imputation")
  # Convergence cannot be assessed with one chain: never reported as a pass.
  chk <- mi_check(imp1)
  expect_false(chk$assessable)
  expect_true(all(is.na(chk$convergence$rhat_mean)))
  expect_message(utils::capture.output(print(chk)), "not assessable")
  expect_message(utils::capture.output(print(imp1)), "not assessable")
  expect_message(warn_check(chk), "not assessable")
  expect_true(mi_check(cohort_imp())$assessable)
})

test_that("mi_impute states m, its reason and a run-time estimate", {
  expect_message(
    mi_impute(miclin_cohort, treatment = "treated", time = "time", event = "event",
              id = "id", m_rule = "fixed", m = 2, seed = 1, check = FALSE),
    "m = 2 imputations with maxit = 10 \\(fixed by the user\\)"
  )
  md <- list(pilot_seconds = 2, pilot_m = 20)
  expect_equal(m_runtime_estimate(md, m = 40, maxit = 10), 2 * 2 * 2)
  expect_null(m_runtime_estimate(list(pilot_m = NA), 5, 10))
  expect_identical(prettyunits_secs(30), "30 seconds")
  expect_identical(prettyunits_secs(600), "10 minutes")
  expect_identical(prettyunits_secs(7200), "2 hours")
})

test_that("weighted results say the weights are treated as fixed", {
  wi <- cohort_wimp()
  fit <- mi_cox(wi, surv_f())
  tb <- gtsummary::tbl_regression(fit)
  expect_match(tb$table_styling$source_note$source_note,
               "treat the estimated weights as fixed and ignore the estimation of the propensity score")
  expect_match(mi_report(fit), "treat the estimated weights as fixed")
  expect_message(utils::capture.output(print(fit)), "as fixed")
  m <- mi_cox(mi_match(cohort_cc(), ps_formula()), surv_f())
  expect_match(mi_report(m), "matching weights as fixed .* and the matching")
  expect_match(curve_note(mi_km(wi, surv_f()), FALSE), "as fixed")
  expect_identical(fixed_weights_note("none"), "")
  expect_match(mi_report(mi_cox(cohort_imp(), surv_f())), "Barnard-Rubin degrees of freedom")
  expect_match(curve_note(mi_km(cohort_imp(), surv_f()), FALSE), "Barnard-Rubin")
})

test_that("missing counts are footnoted as coming from the original data", {
  d <- make_toy()[, c("trt", "x_cont", "x_binf")]
  imp <- mice::mice(d, m = 2, maxit = 1, printFlag = FALSE, seed = 1)
  tb <- tbl_summary_mi(imp, by = "trt")
  note <- tb$table_styling$source_note$source_note
  expect_match(note, "Unknown = number missing in the original data, before imputation")
  expect_match(note, "percentages are of all patients")
  tb_no <- tbl_summary_mi(imp, by = "trt", missing = "no")
  expect_no_match(tb_no$table_styling$source_note$source_note, "Unknown")
})

test_that("dot formulas are refused for the propensity score", {
  expect_error(mi_weight(cohort_cc(), treated ~ .), "not allowed")
  expect_false(exists("plot_km", envir = asNamespace("miclin"), inherits = FALSE))
  expect_true(is.function(mi_plot_curve))
})
