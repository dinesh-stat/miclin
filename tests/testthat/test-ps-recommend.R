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

test_that("ps_recommend measures ATT share against the treated group", {
  cc <- cohort_cc()
  rec <- ps_recommend(cc, ps_formula(), type = "matching", methods = "nearest",
                      estimand = "ATT")
  n_t <- sum(cc$treated == 1)
  expect_equal(rec$ess_share, min(rec$ess / (2 * n_t), 1), tolerance = 1e-8)
  expect_gt(rec$ess_share, 0.9)
})
