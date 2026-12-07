test_that("numeric weights are truncated above by default, below only on request", {
  w <- c(0, 0.5, 1, 1.2, 2, 30)
  pos <- w > 0
  t1 <- mi_trim_weights(w, upper = 0.8)
  b <- stats::quantile(w[pos], 0.8, names = FALSE)
  expect_equal(as.numeric(t1), c(0, pmin(w[pos], b)))
  s <- attr(t1, "mi_trim")
  expect_equal(s$n_trimmed, 1L)
  expect_true(is.na(s$lower))
  expect_equal(s$max_before, 30)
  expect_equal(s$max_after, b)
  expect_equal(s$ess_before, sum(w)^2 / sum(w^2))
  expect_gt(s$ess_after, s$ess_before)
  t2 <- mi_trim_weights(w, upper = 0.8, lower = 0.2)
  b2 <- stats::quantile(w[pos], c(0.2, 0.8), names = FALSE)
  expect_equal(as.numeric(t2), c(0, pmin(pmax(w[pos], b2[1]), b2[2])))
  t3 <- mi_trim_weights(w, upper = 5, type = "fixed")
  expect_equal(as.numeric(t3), c(0, 0.5, 1, 1.2, 2, 5))
  # Default: the 99th percentile, upper only.
  expect_equal(as.numeric(mi_trim_weights(w)),
               c(0, pmin(w[pos], stats::quantile(w[pos], 0.99, names = FALSE))))
  expect_error(mi_trim_weights(w, upper = 2), "between 0 and 1")
  expect_error(mi_trim_weights(w, upper = 0.5, lower = 0.9), "below")
  expect_error(mi_trim_weights(w, upper = NULL), "Give")
  expect_error(mi_trim_weights(w, upper = c(0.1, 0.9)), "single number")
  expect_error(mi_trim_weights(c(-1, 1)), "non-negative")
  expect_error(mi_trim_weights(c(NA, 1)), "missing")
  expect_error(mi_trim_weights(c(Inf, 1)), "non-finite")
  expect_error(mi_trim_weights("a"), "mi_weight")
  expect_error(mi_trim_weights(w, arm = 1:2), "same length")
})

test_that("quantile bounds are computed within each treatment arm", {
  w <- c(1, 2, 3, 100, 10, 20, 30, 40)
  arm <- rep(c("a", "b"), each = 4)
  t1 <- mi_trim_weights(w, upper = 0.5, arm = arm)
  ba <- stats::quantile(w[1:4], 0.5, names = FALSE)
  bb <- stats::quantile(w[5:8], 0.5, names = FALSE)
  expect_equal(as.numeric(t1), c(pmin(w[1:4], ba), pmin(w[5:8], bb)))
  s <- attr(t1, "mi_trim")
  expect_equal(s$upper, c(ba, bb))
  # Pooled bounds differ.
  t2 <- mi_trim_weights(w, upper = 0.5, arm = arm, by_arm = FALSE)
  expect_equal(as.numeric(t2), pmin(w, stats::quantile(w, 0.5, names = FALSE)))
})

test_that("weighting objects are truncated in each imputation and arm", {
  wi <- cohort_wimp()
  tw <- mi_trim_weights(wi, upper = 0.95)
  expect_s3_class(tw, "wimids")
  for (i in 1:2) {
    w <- wi$models[[i]]$weights
    tr <- wi$models[[i]]$treat
    expected <- w
    for (a in unique(tr)) {
      k <- tr == a & w > 0
      expected[k] <- pmin(w[k], stats::quantile(w[k], 0.95, names = FALSE))
    }
    expect_equal(tw$models[[i]]$weights, expected)
    d <- causal_data(tw, i)
    expect_equal(d$weights, unname(tw$models[[i]]$weights))
  }
  s <- attr(tw, "mi_trim")
  expect_equal(nrow(s), 4L)
  e <- mi_ess(tw)
  expect_equal(e$ess[e$imputation == "1" & e$arm == "1"],
               s$ess_after[s$imputation == "1" & s$arm == "1"], tolerance = 1e-10)
  expect_identical(attr(tw, "mi_causal_info")$truncate$upper, 0.95)
  expect_match(mi_report(tw),
               "truncated above at the 95th percentile of each treatment arm")
  fit <- mi_cox(tw, surv_f())
  expect_s3_class(fit, "mi_pooled")
  # Complete data, with restriction: zero weights stay zero.
  w <- mi_weight(cohort_cc(), ps_formula(), restrict = c(0.2, 0.8))
  tc <- mi_trim_weights(w, upper = 0.99, lower = 0.01)
  expect_true(all(tc$weights[w$weights == 0] == 0))
  expect_equal(causal_data(tc, 1)$weights, unname(tc$weights))
  expect_match(mi_report(mi_trim_weights(w, upper = 3, type = "fixed")),
               "truncated above at 3")
  expect_match(mi_report(tc), "truncated at the 1st and 99th percentiles")
})

test_that("mi_weight(trim =) and mi_trim_weights() give the same weights", {
  cc <- cohort_cc()
  a <- mi_weight(cc, ps_formula(), trim = 0.9)
  b <- mi_trim_weights(mi_weight(cc, ps_formula()), upper = 0.9)
  expect_equal(a$weights, b$weights)
  expect_identical(attr(a, "mi_causal_info")$truncate,
                   attr(b, "mi_causal_info")$truncate)
  wi <- mi_weight(cohort_imp(), ps_formula(), trim = 0.9)
  wi2 <- mi_trim_weights(cohort_wimp(), upper = 0.9)
  for (i in 1:2) expect_equal(wi$models[[i]]$weights, wi2$models[[i]]$weights)
  expect_match(mi_report(a), "truncated above at the 90th percentile")
  expect_error(mi_weight(cc, ps_formula(), trim = 1.5), "trim")
})
