test_that("mi_weight on a data frame returns a classed weightit object", {
  cc <- cohort_cc()
  w <- mi_weight(cc, ps_formula())
  expect_s3_class(w, "weightit")
  expect_s3_class(w, "mi_causal")
  info <- attr(w, "mi_causal_info")
  expect_identical(info$estimand, "ATE")
  expect_true(info$stabilize)
  expect_identical(info$treatment, "treated")
})

test_that("mi_weight checks the treatment and estimand", {
  cc <- cohort_cc()
  bad <- cc
  bad$treated[1] <- NA
  expect_error(mi_weight(bad, ps_formula()), "missing")
  bad <- cc
  bad$treated <- sample(1:3, nrow(bad), replace = TRUE)
  expect_error(mi_weight(bad, ps_formula()), "binary|two")
  expect_error(mi_weight(cc, ps_formula(), estimand = "XYZ"), "estimand")
  expect_error(mi_weight(cc, ps_formula(), estimand = "ATT", stabilize = TRUE),
               "only available")
  expect_error(mi_weight(1:3, ps_formula()), "data frame")
  expect_error(mi_match(1:3, ps_formula()), "data frame")
})

test_that("restrict sets weights to 0 outside the bounds", {
  cc <- cohort_cc()
  w <- mi_weight(cc, ps_formula(), restrict = c(0.2, 0.8))
  out <- w$ps < 0.2 | w$ps > 0.8
  expect_true(any(out))
  expect_true(all(w$weights[out] == 0))
  expect_true(all(w$weights[!out] > 0))
  a <- crump_alpha(w$ps)
  expect_true(a >= 0 && a < 0.5)
  expect_error(crump_alpha(c(0, 0.5)), "strictly")
})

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

test_that("matching on a data frame keeps matched rows and subclasses", {
  cc <- cohort_cc()
  mm <- mi_match(cc, ps_formula(), caliper = 0.2)
  expect_s3_class(mm, "matchit")
  d <- causal_data(mm, 1)
  expect_true(all(d$weights > 0))
  expect_true("subclass" %in% names(d))
  e <- mi_ess(mm)
  expect_true(all(e$ess <= e$n))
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

test_that("a weighted table with weights of 1 equals the unweighted table", {
  skip_if_not_installed("survey")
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
  wi <- cohort_wimp()
  tb <- tbl_summary_mi(wi, by = "treated", include = "age")
  expect_error(add_p_mi(tb), "does not test")
})

test_that("ps_recommend picks the method with the best balance", {
  # Strong confounding by a skewed covariate: exact balancing (ebal) beats
  # a logistic propensity score on the maximum SMD.
  set.seed(11)
  n <- 400
  d <- data.frame(x1 = stats::rexp(n), x2 = stats::rnorm(n))
  d$trt <- stats::rbinom(n, 1, stats::plogis(-0.5 + 0.8 * d$x1^2 + 0.5 * d$x2))
  rec <- ps_recommend(d, trt ~ x1 + x2, methods = c("glm", "ebal"),
                      min_ess = 0.05)
  expect_s3_class(rec, "ps_recommendation")
  expect_identical(attr(rec, "recommended"), "weighting: ebal")
  expect_equal(rec$rank, seq_len(nrow(rec)))
  expect_true(rec$max_smd[1] <= rec$max_smd[2])
  expect_message(utils::capture.output(print(rec)), "Recommended")
  tb <- tbl_ps_recommend(rec)
  expect_s3_class(tb, "gtsummary")
  expect_equal(nrow(tb$table_body), 2L)
  expect_error(tbl_ps_recommend(data.frame()), "ps_recommend")
})

test_that("ps_recommend reports when no method keeps enough patients", {
  cc <- cohort_cc()
  rec <- ps_recommend(cc, treated ~ age + stage, methods = "glm", min_ess = 1.01)
  expect_true(is.na(attr(rec, "recommended")))
  expect_match(attr(rec, "reason"), "No method")
})

test_that("mi_report describes the analysis", {
  imp <- cohort_imp()
  wi <- cohort_wimp()
  fit <- mi_cox(wi, survival::Surv(time, event) ~ treated)
  r <- mi_report(imp, wi, fit)
  expect_s3_class(r, "mi_report")
  expect_match(r, "m = 2")
  expect_match(r, "average treatment effect")
  expect_match(r, "Rubin")
  expect_output(print(r), "imputation")
  expect_error(mi_report(), "at least one")
  expect_error(mi_report(1), "Cannot describe")
})
