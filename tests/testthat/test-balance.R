test_that("ESS is positive and at most n in each arm", {
  cc <- cohort_cc()
  w <- mi_weight(cc, ps_formula())
  e <- mi_ess(w)
  expect_named(e, c("imputation", "arm", "n", "n_kept", "ess"))
  expect_true(all(e$ess > 0 & e$ess <= e$n + 1e-8))
  ei <- mi_ess(cohort_wimp())
  expect_true("mean" %in% ei$imputation)
  expect_true(all(ei$ess > 0 & ei$ess <= ei$n + 1e-8))
})

test_that("mi_balance and tbl_balance give one row per covariate", {
  cc <- cohort_cc()
  w <- mi_weight(cc, ps_formula())
  b <- mi_balance(w)
  expect_s3_class(b, "mi_balance")
  tb <- tbl_balance(b)
  expect_s3_class(tb, "tbl_balance")
  expect_s3_class(tb, "gtsummary")
  bal <- b$Balance[b$Balance$Type != "Distance", ]
  expect_equal(nrow(tb$table_body), nrow(bal))
  expect_true(all(c("smd_un", "smd_adj", "balanced") %in% names(tb$table_body)))

  bi <- tbl_balance(mi_balance(cohort_wimp()))
  expect_true("smd_max" %in% names(bi$table_body))
  expect_snapshot(gtsummary::as_kable(tb))
})

test_that("ESS uses the matching weights with ratio and replacement", {
  cc <- cohort_cc()
  m2 <- mi_match(cc, ps_formula(), ratio = 2, replace = TRUE)
  e <- mi_ess(m2)
  d <- MatchIt::match_data(m2)
  kish <- tapply(d$weights, d$treated, function(v) sum(v)^2 / sum(v^2))
  expect_equal(e$ess, unname(as.numeric(kish)), tolerance = 1e-8)
  expect_equal(e$n_kept, as.numeric(table(d$treated)))
  fit <- mi_cox(m2, survival::Surv(time, event) ~ treated)
  expect_match(fit$variance, "clustered on patients")
})

test_that("mi_balance equals cobalt::bal.tab on complete data", {
  cc <- cohort_cc()
  w <- mi_weight(cc, ps_formula())
  b <- mi_balance(w)
  expect_s3_class(b, "mi_balance")
  expect_identical(attr(b, "mi_causal_info")$estimand, "ATE")
  ref <- cobalt::bal.tab(strip_mi_causal(w), stats = "mean.diffs",
                         binary = "std", un = TRUE)$Balance
  expect_equal(b$Balance["age", "Diff.Adj"], ref["age", "Diff.Adj"], tolerance = 1e-10)
  expect_equal(b$Balance["age", "Diff.Un"], ref["age", "Diff.Un"], tolerance = 1e-10)
  expect_error(mi_balance(cc), "mi_match|mi_weight")
})

test_that("tbl_balance summarises imputations and applies the threshold", {
  wi <- cohort_wimp()
  b <- mi_balance(wi)
  tb <- tbl_balance(b)
  across <- b$Balance.Across.Imputations
  across <- across[across$Type != "Distance", ]
  expect_equal(nrow(tb$table_body), nrow(across))
  expect_equal(tb$table_body$smd_adj, across$Mean.Diff.Adj, tolerance = 1e-10)
  expect_equal(tb$table_body$smd_max,
               pmax(abs(across$Min.Diff.Adj), abs(across$Max.Diff.Adj)),
               tolerance = 1e-10)
  strict <- tbl_balance(b, threshold = 1e-6)
  expect_true(any(strict$table_body$balanced == "No"))
  expect_s3_class(tbl_balance(wi), "tbl_balance")
})

test_that("mi_love_plot returns a ggplot", {
  skip_if_not_installed("ggplot2")
  w <- mi_weight(cohort_cc(), ps_formula())
  expect_s3_class(mi_love_plot(w), "ggplot")
  expect_s3_class(mi_love_plot(mi_balance(w)), "ggplot")
  expect_s3_class(mi_love_plot(cohort_wimp()), "ggplot")
})
