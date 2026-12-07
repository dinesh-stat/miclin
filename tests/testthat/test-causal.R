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
