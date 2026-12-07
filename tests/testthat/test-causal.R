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

test_that("a `.` in the propensity score formula is refused", {
  cc <- cohort_cc()[, c("treated", "age", "time", "event")]
  expect_error(mi_weight(cc, treated ~ .), "not allowed")
  expect_error(mi_match(cc, treated ~ .), "not allowed")
  expect_error(mi_weight(cohort_imp(), treated ~ .), "not allowed")
})

test_that("matching keeps every treated patient by default and reports a caliper loss", {
  cc <- cohort_cc()
  mm <- mi_match(cc, ps_formula())
  expect_null(attr(mm, "mi_causal_info")$caliper)
  expect_equal(target_dropped(mm), 0)
  expect_identical(estimand_label(mm), "ATT")
  mc <- mi_match(cc, ps_formula(), caliper = 0.01)
  k <- target_dropped(mc)
  expect_gt(k, 0)
  expect_match(estimand_label(mc), "ATT in the matched treated")
  fit <- mi_cox(mc, survival::Surv(time, event) ~ treated)
  expect_match(pooled_note(fit), "without a match within the caliper")
  expect_match(mi_report(mc), "no match within the caliper")
})

test_that("restricted weighting is labelled a partial ATE with its bounds", {
  cc <- cohort_cc()
  w <- mi_weight(cc, ps_formula(), restrict = c(0.3, 0.7))
  rs <- restrict_summary(w)
  expect_equal(c(rs$lo, rs$hi), c(0.3, 0.7))
  expect_equal(rs$n_excluded, sum(w$ps < 0.3 | w$ps > 0.7))
  expect_match(estimand_label(w), "partial ATE")
  fit <- mi_cox(w, survival::Surv(time, event) ~ treated)
  expect_equal(fit$fit$n, sum(w$weights > 0))
  expect_match(pooled_note(fit), "partial ATE")
  expect_match(mi_report(w), "partial average treatment effect")
  # Restriction survives trimming.
  wt <- mi_weight(cc, ps_formula(), restrict = c(0.3, 0.7), trim = 0.99)
  expect_false(is.null(restrict_summary(wt)))
  km <- mi_km(w, survival::Surv(time, event) ~ treated)
  expect_s3_class(km, "mi_curve")
})

test_that("imputed matching works through mi_model and mi_ess", {
  mi <- mi_match(cohort_imp(), ps_formula())
  e <- mi_ess(mi)
  expect_true("mean" %in% e$imputation)
  expect_true(all(e$ess <= e$n + 1e-8))
  fit <- mi_cox(mi, survival::Surv(time, event) ~ treated)
  expect_s3_class(fit, "mi_pooled")
  expect_identical(fit$design, "matching")
  expect_match(fit$variance, "matched sets")
})

test_that("ATO weighting runs end to end", {
  wo <- mi_weight(cohort_imp(), ps_formula(), estimand = "ATO")
  fit <- mi_cox(wo, survival::Surv(time, event) ~ treated)
  expect_match(pooled_note(fit), "ATO")
  km <- mi_km(wo, survival::Surv(time, event) ~ treated)
  expect_s3_class(tbl_km(km, times = 3), "tbl_curve")
})
