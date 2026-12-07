test_that("delta 0 reproduces the standard pooled analysis", {
  imp <- cohort_imp()
  f <- survival::Surv(time, event) ~ treated + bmi
  s <- mi_sensitivity(imp, "bmi", delta = c(-5, 0, 5), formula = f, term = "bmi")
  expect_s3_class(s, "mi_sensitivity")
  ref <- tidy(mi_cox(imp, f))
  expect_equal(s$estimate[s$delta == 0], ref$estimate[ref$term == "bmi"], tolerance = 1e-10)
  expect_equal(s$conf.low[s$delta == 0], ref$conf.low[ref$term == "bmi"], tolerance = 1e-10)
  expect_identical(unique(s$term), "bmi")
  expect_false(isTRUE(all.equal(s$estimate[1], s$estimate[2])))
})

test_that("a continuous shift adds delta to the imputed values only", {
  imp <- cohort_imp()
  d <- mice::complete(imp, 1)
  where <- imp$where[, "bmi"]
  v <- shift_variable(d, "bmi", where, "continuous", 3, character())
  expect_equal(v[where], d$bmi[where] + 3)
  expect_equal(v[!where], d$bmi[!where])
  # Linear model: the shift moves the pooled mean of bmi by delta x share imputed.
  s <- mi_sensitivity(imp, "bmi", delta = c(0, 3), formula = bmi ~ 1, family = "linear")
  expect_equal(diff(s$estimate), 3 * mean(where), tolerance = 1e-10)
})

test_that("a binary shift moves the imputed proportion on the log-odds scale", {
  d <- make_toy(n = 400)
  d$x_binf <- factor(d$x_binf)
  imp <- mice::mice(d[c("x_cont", "x_binf", "x_full", "trt")], m = 2, maxit = 2,
                    printFlag = FALSE, seed = 3)
  where <- imp$where[, "x_binf"]
  dd <- mice::complete(imp, 1)
  preds <- names(which(imp$predictorMatrix["x_binf", ] == 1))
  withr::with_seed(1, {
    up <- shift_variable(dd, "x_binf", where, "binary", 8, preds)
    down <- shift_variable(dd, "x_binf", where, "binary", -8, preds)
  })
  expect_true(mean(up[where] == "b") > 0.95)
  expect_true(mean(down[where] == "b") < 0.05)
  expect_identical(levels(up), levels(dd$x_binf))
  expect_equal(up[!where], dd$x_binf[!where])
  s <- mi_sensitivity(imp, "x_binf", delta = c(-1, 0, 1), formula = trt ~ x_binf,
                      family = "logistic", term = "x_binfb", seed = 2)
  expect_equal(nrow(s), 3L)
  expect_identical(attr(s, "kind"), "binary")
})

test_that("mi_sensitivity prints, tidies, plots and checks input", {
  imp <- cohort_imp()
  s <- mi_sensitivity(imp, "egfr", delta = c(-10, 0), formula = surv_f())
  expect_output(print(s), "delta")
  expect_s3_class(tidy(s), "tbl_df")
  skip_if_not_installed("ggplot2")
  expect_s3_class(plot(s), "ggplot")
  expect_s3_class(ggplot2::autoplot(s), "ggplot")
  expect_error(mi_sensitivity(cohort_cc(), "bmi", 0, surv_f()), "mids")
  expect_error(mi_sensitivity(imp, "nope", 0, surv_f()), "one column")
  expect_error(mi_sensitivity(imp, "age", 0, surv_f()), "no imputed")
  expect_error(mi_sensitivity(imp, "smoking", 0, surv_f()), "numeric or binary")
  expect_error(mi_sensitivity(imp, "bmi", "a", surv_f()), "numeric vector")
  expect_error(mi_sensitivity(imp, "bmi", 0, surv_f(), term = "zzz"), "not a model term")
})
