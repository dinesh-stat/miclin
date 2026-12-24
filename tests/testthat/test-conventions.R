# Lower-priority findings of the independent review.

source_notes <- function(tb) paste(unlist(tb$table_styling$source_note), collapse = " ")

test_that("empty factor levels are not shown as 0 (0%) rows (C4)", {
  imp <- cohort_imp()
  imp$data$smoking <- factor(imp$data$smoking,
                             levels = c(levels(imp$data$smoking), "empty"))
  tb <- tbl_summary_mi(imp, by = "treated", include = "smoking")
  expect_false("empty" %in% tb$table_body$label)
  expect_true("Never" %in% tb$table_body$label)
  cc <- cohort_cc()
  cc$smoking <- factor(cc$smoking, levels = c(levels(cc$smoking), "empty"))
  expect_false("empty" %in% tbl_summary_mi(cc, include = "smoking")$table_body$label)
  # V7: the empty rows can be kept
  keep <- tbl_summary_mi(imp, by = "treated", include = "smoking", keep_empty_levels = TRUE)
  expect_true("empty" %in% keep$table_body$label)
  expect_true("empty" %in% tbl_summary_mi(cc, include = "smoking",
                                          keep_empty_levels = TRUE)$table_body$label)
  expect_error(tbl_summary_mi(cc, keep_empty_levels = NA), "keep_empty_levels")
  # the old argument still works, with a deprecation warning
  expect_warning(old <- tbl_summary_mi(cc, include = "smoking", drop_empty_levels = FALSE),
                 class = "miclin_deprecated")
  expect_true("empty" %in% old$table_body$label)
  expect_warning(dropped <- tbl_summary_mi(cc, include = "smoking", drop_empty_levels = TRUE),
                 class = "miclin_deprecated")
  expect_false("empty" %in% dropped$table_body$label)
  expect_error(suppressWarnings(tbl_summary_mi(cc, drop_empty_levels = NA)), "drop_empty_levels")
  expect_error(tbl_summary_mi(cc, include = "smoking", keep_empty_levels = TRUE,
                              drop_empty_levels = TRUE), "disagree")
  expect_no_error(suppressWarnings(tbl_summary_mi(cc, include = "smoking", keep_empty_levels = TRUE,
                                                  drop_empty_levels = FALSE)))
})

test_that("table footnotes state the denominator, rounding and suppression (D1-D3)", {
  imp <- cohort_imp()
  tb <- tbl_summary_mi(imp, by = "treated", include = c("smoking", "bmi"))
  expect_match(source_notes(tb), "percentages are of all patients")
  expect_match(source_notes(tb), "rounded half up")
  expect_match(source_notes(tb), "no small-cell suppression")
  ob <- tbl_summary_mi(imp, by = "treated", include = c("smoking", "bmi"),
                       show = "observed")
  expect_match(source_notes(ob), "Unknown excluded")
  expect_match(source_notes(ob), "rounded half up")
  expect_identical(gtsummary::style_percent(0.125, digits = 0), "13")
})

test_that("the KM table footnote names the confidence interval type (F9-ci)", {
  cc <- cohort_cc()
  km <- mi_km(cc, survival::Surv(time, event) ~ treated)
  expect_match(source_notes(tbl_km(km, times = 2)),
               "complementary log-log scale, with Greenwood standard errors")
  w <- suppressMessages(mi_weight(cc, treated ~ age + sex))
  kw <- mi_km(w, survival::Surv(time, event) ~ treated)
  expect_match(source_notes(tbl_km(kw, times = 2)), "robust \\(infinitesimal jackknife\\)")
})

test_that("the model header states the tie method (S7)", {
  fit <- mi_cox(cohort_cc(), survival::Surv(time, event) ~ treated, ties = "breslow")
  expect_identical(fit$ties, "breslow")
  msgs <- capture_messages(utils::capture.output(print(fit)))
  expect_true(any(grepl("Ties: breslow method", msgs)))
  lfit <- mi_model(cohort_cc(), event ~ treated, family = "logistic")
  msgs <- capture_messages(utils::capture.output(print(lfit)))
  expect_false(any(grepl("Ties", msgs)))
})

test_that("the treated_level hint does not single out one value (T4-hint)", {
  cc <- cohort_cc()
  cc$arm <- ifelse(cc$treated == 1, "B", "A")
  err <- tryCatch(mi_weight(cc, arm ~ age), error = function(e) conditionMessage(e))
  expect_match(err, "one of")
  expect_match(err, "\"A\"")
  expect_match(err, "\"B\"")
})
