test_that("missing counts by arm equal a hand count", {
  vars <- c("age", "bmi", "smoking", "egfr", "crp")
  t1 <- mi_missing_table(miclin_cohort, by = "treated", include = vars)
  expect_s3_class(t1, "tbl_summary")
  tb <- t1$table_body
  for (v in vars) {
    for (a in 0:1) {
      n <- sum(is.na(miclin_cohort[[v]][miclin_cohort$treated == a]))
      expect_equal(tb[[paste0("stat_", a + 1)]][tb$variable == v],
                   paste0(n, " (", gtsummary::style_percent(n / sum(miclin_cohort$treated == a)),
                          "%)"))
    }
  }
  expect_true("stat_0" %in% names(tb))
  # complete variables can be dropped
  t2 <- mi_missing_table(miclin_cohort, by = "treated", include = vars, drop_complete = TRUE)
  expect_false("age" %in% t2$table_body$variable)
})

test_that("patterns are counted and grouped", {
  vars <- c("bmi", "smoking", "egfr", "crp")
  t1 <- mi_missing_table(miclin_cohort, by = "treated", include = vars, pattern = TRUE,
                         max_patterns = 3)
  expect_s3_class(t1, "tbl_stack")
  miss <- is.na(miclin_cohort[vars])
  pat <- apply(miss, 1, function(r) if (!any(r)) "None (complete)" else paste(vars[r], collapse = ", "))
  top <- names(sort(table(pat), decreasing = TRUE))[1:3]
  tb <- t1$table_body
  rows <- tb[tb$variable == "pattern" & tb$row_type == "level", ]
  expect_equal(rows$label, c(top, "Other patterns"))
  n_complete <- sum(pat == "None (complete)")
  expect_equal(rows$stat_0[rows$label == "None (complete)"],
               paste0(n_complete, " (", gtsummary::style_percent(n_complete / nrow(miclin_cohort)), "%)"))
})

test_that("mids, no grouping and a missing group are handled", {
  imp <- cohort_imp()
  t1 <- mi_missing_table(imp, include = c("bmi", "crp"))
  expect_equal(t1$table_body$stat_0[t1$table_body$variable == "bmi"],
               paste0(sum(is.na(imp$data$bmi)), " (",
                      gtsummary::style_percent(mean(is.na(imp$data$bmi))), "%)"))
  d <- miclin_cohort
  d$arm <- ifelse(d$treated == 1, "A", "B")
  d$arm[1:5] <- NA
  t2 <- mi_missing_table(d, by = "arm", include = c("bmi"))
  expect_true(any(grepl("Unknown", unlist(t2$table_styling$header$label))))
  expect_error(mi_missing_table(d, by = "nope"), "nope")
  expect_error(mi_missing_table(d, include = "age", drop_complete = TRUE), "No variable")
  expect_error(mi_missing_table(1:3), "data frame")
  expect_error(mi_missing_table(d, pattern = NA), "pattern")
})
