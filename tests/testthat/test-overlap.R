test_that("the c-statistic and its DeLong SE match a brute-force calculation", {
  withr::with_seed(1, {
    x <- c(stats::rnorm(40, 1), 0.5, 0.5)
    y <- c(stats::rnorm(50), 0.5)
  })
  psi <- outer(x, y, function(a, b) (a > b) + 0.5 * (a == b))
  auc <- mean(psi)
  v10 <- rowMeans(psi)
  v01 <- colMeans(psi)
  se <- sqrt(stats::var(v10) / length(x) + stats::var(v01) / length(y))
  r <- delong_auc(x, y)
  expect_equal(r$auc, auc, tolerance = 1e-12)
  expect_equal(r$se, se, tolerance = 1e-12)
})

test_that("mi_overlap reports c-statistic, support and weights", {
  cc <- cohort_cc()
  w <- mi_weight(cc, ps_formula())
  o <- mi_overlap(w)
  expect_s3_class(o, "mi_overlap")
  ps <- w$ps
  t1 <- cc$treated == 1
  psi <- outer(ps[t1], ps[!t1], function(a, b) (a > b) + 0.5 * (a == b))
  expect_equal(o$cstat$estimate, mean(psi), tolerance = 1e-10)
  expect_equal(o$per_imputation$cstat, mean(psi), tolerance = 1e-10)
  lo <- max(min(ps[t1]), min(ps[!t1]))
  hi <- min(max(ps[t1]), max(ps[!t1]))
  expect_equal(o$per_imputation$pct_outside, mean(ps < lo | ps > hi))
  wt <- o$weights
  expect_equal(wt$max[wt$arm == "1"], max(w$weights[t1]))
  expect_equal(wt$p99[wt$arm == "0"],
               stats::quantile(w$weights[!t1], 0.99, names = FALSE))
  e <- mi_ess(w)
  expect_equal(wt$ess, e$ess[match(wt$arm, e$arm)], tolerance = 1e-10)
  expect_message(utils::capture.output(print(o)), "c-statistic")
  expect_s3_class(tidy(o), "tbl_df")
  expect_error(mi_overlap(cc), "mi_match")
})

test_that("the pooled c-statistic follows Rubin's rules on the logit scale", {
  wi <- cohort_wimp()
  o <- mi_overlap(wi)
  p <- o$per_imputation
  q <- stats::qlogis(p$cstat)
  u <- (p$se / (p$cstat * (1 - p$cstat)))^2
  pl <- mice::pool.scalar(q, u, n = Inf)
  expect_equal(o$cstat$estimate, stats::plogis(pl$qbar), tolerance = 1e-12)
  half <- stats::qt(0.975, pl$df) * sqrt(pl$t)
  expect_equal(o$cstat$conf.low, stats::plogis(pl$qbar - half), tolerance = 1e-12)
  expect_equal(nrow(o$weights), 4L)
  expect_equal(o$m, 2L)
  # Matching uses the matching distance.
  mm <- mi_match(cohort_cc(), ps_formula())
  om <- mi_overlap(mm)
  expect_gt(om$cstat$estimate, 0.5)
})

test_that("mi_overlap agrees with pROC", {
  skip_if_not_installed("pROC")
  cc <- cohort_cc()
  w <- mi_weight(cc, ps_formula())
  o <- mi_overlap(w)
  roc <- pROC::roc(cc$treated, w$ps, direction = "<", quiet = TRUE)
  expect_equal(o$cstat$estimate, as.numeric(pROC::auc(roc)), tolerance = 1e-10)
  expect_equal(o$per_imputation$se, sqrt(pROC::var(roc, method = "delong")),
               tolerance = 1e-8)
})
