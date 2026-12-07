test_that("tbl_compare_cc_mi shows complete-case and pooled estimates side by side", {
  imp <- cohort_imp()
  f <- survival::Surv(time, event) ~ treated + bmi
  tb <- tbl_compare_cc_mi(imp, f)
  expect_s3_class(tb, "tbl_compare_cc_mi")
  expect_s3_class(tb, "tbl_merge")
  d <- imp$data
  cc <- d[stats::complete.cases(d[c("time", "event", "treated", "bmi")]), ]
  ref <- survival::coxph(f, data = cc)
  row <- tb$table_body[tb$table_body$variable == "bmi" & tb$table_body$row_type == "label", ]
  expect_equal(row$estimate_1, unname(exp(stats::coef(ref))["bmi"]), tolerance = 1e-8)
  mi <- mi_cox(imp, f)
  expect_equal(row$estimate_2, tidy(mi)$estimate[tidy(mi)$term == "bmi"], tolerance = 1e-10)
  sp <- unlist(tb$table_styling$spanning_header$spanning_header)
  expect_true(any(grepl(paste0("n = ", nrow(cc)), sp, fixed = TRUE)))
  expect_true(any(grepl("m = 2, n = 1,000", sp, fixed = TRUE)))
  expect_equal(tb$fits$complete_cases$n, nrow(cc))
  expect_match(tb$table_styling$source_note$source_note, "complete cases")
})

test_that("tbl_compare_cc_mi repeats the weighting on the complete cases", {
  wi <- cohort_wimp()
  tb <- tbl_compare_cc_mi(wi, surv_f(), include = "treated")
  d <- cohort_imp()$data
  vars <- c("time", "event", all.vars(ps_formula()))
  cc <- d[stats::complete.cases(d[vars]), ]
  ref <- mi_cox(mi_weight(cc, ps_formula()), surv_f())
  expect_equal(tb$table_body$estimate_1[1], tidy(ref)$estimate, tolerance = 1e-8)
  expect_equal(nrow(tb$table_body), 1L)
  expect_match(tb$table_styling$source_note$source_note, "after weighting")
  expect_error(tbl_compare_cc_mi(cohort_cc(), surv_f()), "imputed data")
})
