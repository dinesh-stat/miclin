test_that("tbl_regression methods give classed tables with a source note", {
  wi <- cohort_wimp()
  fit <- mi_cox(wi, surv_f())
  tb <- gtsummary::tbl_regression(fit, show_fmi = TRUE)
  expect_s3_class(tb, "tbl_regression")
  expect_true(all(c("fmi", "lambda") %in% names(tb$table_body)))
  note <- tb$table_styling$source_note$source_note
  expect_match(note, "pooled over m = 2 imputations")
  expect_match(note, "weighting within imputations \\(ATE\\)")
  # Rubin's rules by hand from the per-imputation weighted Cox models.
  per <- lapply(1:2, function(i) {
    d <- causal_data(wi, i)
    survival::coxph(surv_f(), data = d, weights = weights, robust = TRUE)
  })
  q <- vapply(per, stats::coef, numeric(1))
  u <- vapply(per, function(f) stats::vcov(f)[1, 1], numeric(1))
  tot <- mean(u) + (1 + 1 / 2) * stats::var(q)
  row <- tb$table_body[tb$table_body$variable == "treated", ]
  expect_equal(row$estimate, exp(mean(q)), tolerance = 1e-8)
  expect_equal(row$std.error, sqrt(tot), tolerance = 1e-8)
  expect_equal(row$lambda, (1 + 1 / 2) * stats::var(q) / tot, tolerance = 1e-8)
  expect_snapshot(snap_layout(tb))

  cc <- cohort_cc()
  ts <- gtsummary::tbl_regression(mi_cox(cc, surv_f()))
  expect_s3_class(ts, "tbl_regression")
  expect_match(ts$table_styling$source_note$source_note, "complete data")
})

test_that("tbl_cox_compare stacks the treatment rows with labels", {
  imp <- cohort_imp()
  crude <- mi_cox(imp, surv_f())
  iptw <- mi_cox(cohort_wimp(), surv_f())
  tb <- tbl_cox_compare(Crude = crude, `IPTW (ATE)` = iptw)
  expect_s3_class(tb, "tbl_stack")
  expect_identical(unique(tb$table_body$groupname_col), c("Crude", "IPTW (ATE)"))
  expect_true(all(tb$table_body$variable == "treated"))
  tb2 <- tbl_cox_compare(crude, iptw, labels = c("A", "B"))
  expect_identical(unique(tb2$table_body$groupname_col), c("A", "B"))
  expect_error(tbl_cox_compare(crude, 1), "mi_cox")
})

test_that("pooled table estimates equal the exponentiated pooled summary", {
  imp <- cohort_imp()
  fit <- mi_cox(imp, survival::Surv(time, event) ~ treated + age)
  tb <- gtsummary::tbl_regression(fit)
  s <- summary(fit$pooled, conf.int = TRUE, exponentiate = TRUE)
  rows <- tb$table_body[tb$table_body$row_type == "label", ]
  k <- match(rows$variable, as.character(s$term))
  expect_equal(rows$estimate, s$estimate[k], tolerance = 1e-10)
  expect_equal(rows$conf.low, s$conf.low[k], tolerance = 1e-10)
  expect_equal(rows$conf.high, s$conf.high[k], tolerance = 1e-10)
  expect_equal(rows$p.value, s$p.value[k], tolerance = 1e-10)
  expect_false("fmi" %in% tb$table_styling$header$column[!tb$table_styling$header$hide])
  expect_match(tb$table_styling$source_note$source_note,
               "no matching or weighting")
})

test_that("Fine-Gray tables say SHR and linear models are not exponentiated", {
  cc <- add_status(cohort_cc())
  fg <- mi_finegray(cc, survival::Surv(time, status) ~ treated, cause = "relapse")
  tb <- gtsummary::tbl_regression(fg)
  hdr <- tb$table_styling$header
  expect_identical(hdr$label[hdr$column == "estimate"], "**SHR**")
  expect_match(tb$table_styling$source_note$source_note, "Fine-Gray; cause relapse")
  lin <- mi_model(cohort_cc(), age ~ treated, family = "linear")
  tl <- gtsummary::tbl_regression(lin)
  est <- tl$table_body$estimate[tl$table_body$variable == "treated"]
  expect_equal(est, unname(stats::coef(lin$fit)[["treated"]]), tolerance = 1e-10)
})

test_that("tables from miclin models merge with tbl_merge", {
  imp <- cohort_imp()
  t1 <- gtsummary::tbl_regression(mi_cox(imp, surv_f()))
  t2 <- gtsummary::tbl_regression(mi_cox(cohort_wimp(), surv_f()))
  m <- gtsummary::tbl_merge(list(t1, t2), tab_spanner = c("Crude", "IPTW"))
  expect_s3_class(m, "tbl_merge")
  expect_true(all(c("estimate_1", "estimate_2") %in% names(m$table_body)))
})
