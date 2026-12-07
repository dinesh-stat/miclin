test_that("rhat is near 1 for well-mixed chains and large for separated ones", {
  set.seed(1)
  good <- array(rnorm(2 * 20 * 4), dim = c(2, 20, 4),
                dimnames = list(c("a", "b"), NULL, NULL))
  expect_lt(rhat(good, "a"), 1.2)
  bad <- good
  bad["a", , ] <- bad["a", , ] + rep(c(0, 10, 20, 30), each = 20)
  expect_gt(rhat(bad, "a"), 2)
  expect_true(is.na(rhat(good, "zz")))
  expect_true(is.na(rhat(good[, 1:3, , drop = FALSE], "a")))
})

test_that("mi_check reports every imputed variable", {
  d <- make_toy()
  imp <- mi_impute(d, treatment = "trt", id = "id", m_rule = "fixed", m = 3,
                   seed = 3, check = FALSE)
  chk <- mi_check(imp)
  expect_s3_class(chk, "mi_check")
  imputed <- c("x_cont", "x_bin01", "x_binf", "x_nom", "x_ord")
  expect_setequal(chk$convergence$variable, imputed)
  expect_setequal(chk$plausibility$variable, imputed)
  expect_true(all(chk$plausibility$out_of_range[
    chk$plausibility$variable == "x_cont"] == 0))
  expect_type(chk$convergence$flag, "logical")
  expect_error(mi_check(d), "mids")
  expect_output(print(chk), "x_cont")
})

test_that("mi_check flags implausible imputations", {
  d <- make_toy()
  imp <- mi_impute(d, treatment = "trt", id = "id", m_rule = "fixed", m = 2,
                   seed = 3, check = FALSE)
  imp$imp$x_cont[] <- 100
  chk <- mi_check(imp)
  expect_true(chk$plausibility$flag[chk$plausibility$variable == "x_cont"])
  w <- testthat::capture_warnings(warn_check(chk))
  expect_true(any(grepl("differ notably", w)))
})
