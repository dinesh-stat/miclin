# gtsummary::tbl_svysummary() fails on its own with cards >= 0.9.0 and
# cardx < 0.3.3 (a cards/cardx incompatibility, not a miclin bug); skip
# only then. tbl_summary_mi() gives an informative error in that case,
# tested below.
skip_if_svy_stack_broken <- function() {
  if (svy_stack_broken()) skip("cardx < 0.3.3 with cards >= 0.9.0: tbl_svysummary() fails")
}

test_that("a weighted table with weights of 1 equals the unweighted table", {
  skip_if_not_installed("survey")
  skip_if_svy_stack_broken()
  cc <- cohort_cc()
  w <- mi_weight(cc, ps_formula())
  w$weights <- rep(1, nrow(cc))
  incl <- c("age", "sex", "stage")
  tw <- tbl_summary_mi(w, by = "treated", include = incl)
  tu <- tbl_summary_mi(cc, by = "treated", include = incl)
  expect_s3_class(tw, "tbl_svysummary")
  expect_equal(tw$table_body$stat_1, tu$table_body$stat_1)
  expect_equal(tw$table_body$stat_2, tu$table_body$stat_2)
})

test_that("weighted n is the sum of weights averaged over imputations", {
  skip_if_not_installed("survey")
  skip_if_svy_stack_broken()
  wi <- cohort_wimp()
  tb <- tbl_summary_mi(wi, by = "treated", include = "age")
  sums <- vapply(1:2, function(i) {
    d <- causal_data(wi, i)
    sum(d$weights[d$treated == 1])
  }, numeric(1))
  n1 <- tb$table_styling$header$modify_stat_n[tb$table_styling$header$column == "stat_2"]
  expect_equal(n1, mean(sums), tolerance = 1e-8)
  expect_match(tb$table_styling$source_note$source_note, "m = 2")
})

test_that("show = 'both' adds before and after spanners", {
  skip_if_not_installed("survey")
  skip_if_svy_stack_broken()
  cc <- cohort_cc()
  w <- mi_weight(cc, ps_formula())
  tb <- tbl_summary_mi(w, by = "treated", include = c("age", "sex"),
                       show = "both")
  sp <- unlist(tb$table_styling$spanning_header$spanning_header)
  expect_true(any(grepl("Before", sp)))
  expect_true(any(grepl("After weighting", sp)))
})

test_that("add_smd_mi equals cobalt's SMDs", {
  skip_if_not_installed("survey")
  skip_if_svy_stack_broken()
  cc <- cohort_cc()
  w <- mi_weight(cc, ps_formula())
  tb <- add_smd_mi(tbl_summary_mi(w, by = "treated", include = c("age", "bmi")))
  bt <- cobalt::bal.tab(strip_mi_causal(w), stats = "mean.diffs",
                        binary = "std", un = TRUE)$Balance
  rows <- tb$table_body[tb$table_body$row_type == "label", ]
  expect_equal(rows$smd[rows$variable == "age"], bt["age", "Diff.Adj"],
               tolerance = 1e-8)
  expect_equal(rows$smd[rows$variable == "bmi"], bt["bmi", "Diff.Adj"],
               tolerance = 1e-8)

  wi <- cohort_wimp()
  ti <- add_smd_mi(tbl_summary_mi(wi, by = "treated", include = "age"))
  bi <- cobalt::bal.tab(strip_mi_causal(wi), stats = "mean.diffs",
                        binary = "std", un = TRUE)$Balance.Across.Imputations
  ri <- ti$table_body[ti$table_body$row_type == "label", ]
  expect_equal(ri$smd[ri$variable == "age"], bi["age", "Mean.Diff.Adj"],
               tolerance = 1e-8)
})

test_that("add_p_mi refuses weighted tables", {
  skip_if_not_installed("survey")
  skip_if_svy_stack_broken()
  wi <- cohort_wimp()
  tb <- tbl_summary_mi(wi, by = "treated", include = "age")
  expect_error(add_p_mi(tb), "does not test")
})

test_that("a broken cards/cardx pair is detected", {
  expect_true(svy_stack_broken(package_version("0.9.0"), package_version("0.3.1")))
  expect_false(svy_stack_broken(package_version("0.9.0"), package_version("0.3.3")))
  expect_false(svy_stack_broken(package_version("0.8.1"), package_version("0.3.1")))
  skip_if_not(svy_stack_broken())
  expect_error(check_svy_stack(), "cardx")
})
