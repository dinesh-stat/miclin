test_that("numeric weights are truncated at quantiles or fixed values", {
  w <- c(0, 0.5, 1, 1.2, 2, 30)
  t1 <- mi_trim_weights(w, at = c(0.2, 0.8))
  pos <- w > 0
  b <- stats::quantile(w[pos], c(0.2, 0.8), names = FALSE)
  expect_equal(as.numeric(t1), c(0, pmin(pmax(w[pos], b[1]), b[2])))
  s <- attr(t1, "mi_trim")
  expect_equal(s$n_trimmed, 2L)
  expect_equal(s$max_before, 30)
  expect_equal(s$max_after, b[2])
  expect_equal(s$ess_before, sum(w)^2 / sum(w^2))
  expect_gt(s$ess_after, s$ess_before)
  t2 <- mi_trim_weights(w, at = c(NA, 5), type = "fixed")
  expect_equal(as.numeric(t2), c(0, 0.5, 1, 1.2, 2, 5))
  expect_error(mi_trim_weights(w, at = 0.9), "two bounds")
  expect_error(mi_trim_weights(w, at = c(0.1, 2)), "between 0 and 1")
  expect_error(mi_trim_weights(w, at = c(0.9, 0.1)), "lower bound")
  expect_error(mi_trim_weights(c(-1, 1)), "non-negative")
  expect_error(mi_trim_weights("a"), "mi_weight")
})

test_that("weighting objects are truncated in each imputation", {
  wi <- cohort_wimp()
  tw <- mi_trim_weights(wi, at = c(0.05, 0.95))
  expect_s3_class(tw, "wimids")
  for (i in 1:2) {
    w <- wi$models[[i]]$weights
    b <- stats::quantile(w[w > 0], c(0.05, 0.95), names = FALSE)
    expect_equal(tw$models[[i]]$weights, pmin(pmax(w, b[1]), b[2]))
    d <- causal_data(tw, i)
    expect_equal(d$weights, unname(tw$models[[i]]$weights))
  }
  s <- attr(tw, "mi_trim")
  expect_equal(nrow(s), 4L)
  e <- mi_ess(tw)
  expect_equal(e$ess[e$imputation == "1" & e$arm == "1"],
               s$ess_after[s$imputation == "1" & s$arm == "1"], tolerance = 1e-10)
  expect_identical(attr(tw, "mi_causal_info")$truncate$at, c(0.05, 0.95))
  expect_match(mi_report(tw), "truncated at the 5th and 95th percentiles")
  fit <- mi_cox(tw, surv_f())
  expect_s3_class(fit, "mi_pooled")
  # Complete data, with restriction: zero weights stay zero.
  w <- mi_weight(cohort_cc(), ps_formula(), restrict = c(0.2, 0.8))
  tc <- mi_trim_weights(w, at = c(0.01, 0.99))
  expect_true(all(tc$weights[w$weights == 0] == 0))
  expect_equal(causal_data(tc, 1)$weights, unname(tc$weights))
  expect_match(mi_report(mi_trim_weights(w, at = c(NA, 3), type = "fixed")),
               "truncated above at 3")
})
