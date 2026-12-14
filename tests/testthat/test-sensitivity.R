test_that("delta 0 is exactly the standard pooled analysis", {
  imp <- cohort_imp()
  f <- survival::Surv(time, event) ~ treated + bmi
  s <- mi_sensitivity(imp, "bmi", delta = c(-5, 0, 5), formula = f, term = "bmi")
  expect_s3_class(s, "mi_sensitivity")
  ref <- tidy(mi_cox(imp, f))
  expect_identical(s$estimate[s$delta == 0], ref$estimate[ref$term == "bmi"])
  expect_identical(s$conf.low[s$delta == 0], ref$conf.low[ref$term == "bmi"])
  expect_identical(unique(s$term), "bmi")
  expect_false(isTRUE(all.equal(s$estimate[1], s$estimate[2])))
})

test_that("shifted imputations reuse the seed and settings of x", {
  imp <- cohort_imp()
  # With delta 0 the re-imputation reproduces x exactly (common random
  # numbers), so nonzero deltas differ from x only by the shift.
  same <- shifted_imputation(imp, "bmi", "continuous", 0, attr(imp, "mi_seed"))
  expect_identical(same$imp$bmi, imp$imp$bmi)
  expect_identical(same$imp$egfr, imp$imp$egfr)
  up <- shifted_imputation(imp, "bmi", "continuous", 3, attr(imp, "mi_seed"))
  expect_s3_class(up, "mi_mids")
  expect_false(identical(up$imp$bmi, imp$imp$bmi))
  # Observed values are untouched and the shift is passed through post.
  expect_equal(mice::complete(up, 1)$bmi[!is.na(imp$data$bmi)],
               imp$data$bmi[!is.na(imp$data$bmi)])
  # The shift is a literal in the post command, so mice before 3.20.0
  # (which has no `post.globals`) can run it.
  expect_match(up$post[["bmi"]], "imp[[j]][, i] + 3", fixed = TRUE)
  expect_false("post.globals" %in% names(as.list(up$call)))
  expect_null(up$future)
  frac <- shifted_imputation(imp, "bmi", "continuous", 1 / 3, attr(imp, "mi_seed"))
  expect_match(frac$post[["bmi"]], "0.33333333333333331", fixed = TRUE)
})

test_that("a continuous shift moves the imputed mean by about delta", {
  imp <- cohort_imp()
  s0 <- mean(unlist(imp$imp$bmi))
  up <- shifted_imputation(imp, "bmi", "continuous", 3, attr(imp, "mi_seed"))
  # pmm draws donors near the shifted prediction; the mean moves by roughly 3.
  expect_gt(mean(unlist(up$imp$bmi)) - s0, 1.5)
  where <- is.na(imp$data$bmi)
  s <- mi_sensitivity(imp, "bmi", delta = c(0, 3), formula = bmi ~ 1, family = "linear",
                      term = "(Intercept)")
  expect_equal(nrow(s), 2L)
  expect_gt(diff(s$estimate), 0)
  expect_lt(diff(s$estimate), 3 * mean(where) + 0.5)
})

test_that("a binary shift moves the imputed proportion on the log-odds scale", {
  d <- make_toy(n = 400)
  d$x_binf <- factor(d$x_binf)
  imp <- mice::mice(d[c("x_cont", "x_binf", "x_full", "trt")], m = 2, maxit = 2,
                    printFlag = FALSE, seed = 3)
  where <- is.na(imp$data$x_binf)
  r <- !is.na(imp$data)
  dd <- mice::complete(imp, 1)
  preds <- names(which(imp$predictorMatrix["x_binf", ] == 1))
  wh <- imp$where
  withr::with_seed(1, {
    up <- shift_binary(dd, "x_binf", r, wh, preds, 8)
    down <- shift_binary(dd, "x_binf", r, wh, preds, -8)
  })
  expect_true(mean(up == "b") > 0.95)
  expect_true(mean(down == "b") < 0.05)
  expect_identical(levels(up), levels(dd$x_binf))
  expect_length(up, sum(where))
  s <- mi_sensitivity(imp, "x_binf", delta = c(-2, 0, 2), formula = trt ~ x_binf,
                      family = "logistic", term = "x_binfb")
  expect_equal(nrow(s), 3L)
  expect_identical(attr(s, "kind"), "binary")
  ref <- tidy(mi_model(imp, trt ~ x_binf, family = "logistic"))
  expect_identical(s$estimate[2], ref$estimate[ref$term == "x_binfb"])
  # An incomplete 0/1 number is binary too.
  d2 <- d
  d2$x_binf <- as.integer(d2$x_binf == "b")
  imp2 <- mice::mice(d2[c("x_cont", "x_binf", "x_full", "trt")], m = 2, maxit = 2,
                     printFlag = FALSE, seed = 3)
  s2 <- mi_sensitivity(imp2, "x_binf", delta = c(-3, 3), formula = trt ~ x_binf,
                       family = "logistic", term = "x_binf")
  expect_identical(attr(s2, "kind"), "binary")
  hi <- shifted_imputation(imp2, "x_binf", "binary", 3, 3)
  lo <- shifted_imputation(imp2, "x_binf", "binary", -3, 3)
  expect_match(hi$post[["x_binf"]], "miclin:::shift_binary(data, j, r, where, c(", fixed = TRUE)
  expect_match(lo$post[["x_binf"]], ", -3)", fixed = TRUE)
  expect_true(all(unlist(hi$imp$x_binf) %in% c(0, 1)))
  expect_gt(mean(unlist(hi$imp$x_binf)), mean(unlist(lo$imp$x_binf)))
})

test_that("mi_sensitivity leaves the global random stream alone", {
  imp <- cohort_imp()
  set.seed(42)
  a <- stats::runif(3)
  set.seed(42)
  s <- mi_sensitivity(imp, "egfr", delta = c(-10, 0), formula = surv_f(), seed = 7)
  b <- stats::runif(3)
  expect_identical(a, b)
})

test_that("an analysis function repeats a weighting pipeline for each delta", {
  imp <- cohort_imp()
  ana <- function(i) mi_cox(mi_weight(i, ps_formula()), surv_f())
  s <- mi_sensitivity(imp, "bmi", delta = c(0, 5), analysis = ana)
  expect_identical(unique(s$term), "treated")
  ref <- tidy(ana(imp))
  expect_identical(s$estimate[1], ref$estimate[ref$term == "treated"])
})

test_that("mi_sensitivity prints, tidies, plots and checks input", {
  imp <- cohort_imp()
  s <- mi_sensitivity(imp, "egfr", delta = c(-10, 0), formula = surv_f())
  expect_message(utils::capture.output(print(s)), "delta")
  expect_s3_class(tidy(s), "tbl_df")
  expect_error(mi_sensitivity(cohort_cc(), "bmi", 0, surv_f()), "mids")
  expect_error(mi_sensitivity(imp, "nope", 0, surv_f()), "one column")
  expect_error(mi_sensitivity(imp, "age", 0, surv_f()), "no imputed")
  expect_error(mi_sensitivity(imp, "smoking", 0, surv_f()), "numeric or binary")
  expect_error(mi_sensitivity(imp, "bmi", "a", surv_f()), "numeric vector")
  expect_error(mi_sensitivity(imp, "bmi", 0), "formula")
  expect_error(mi_sensitivity(imp, "bmi", 0, analysis = 1), "function")
  expect_error(mi_sensitivity(imp, "bmi", 0, surv_f(), term = "zzz"), "matches no model term")
  skip_if_not_installed("ggplot2")
  expect_s3_class(plot(s), "ggplot")
  expect_s3_class(ggplot2::autoplot(s), "ggplot")
})

test_that("shifted imputations keep mice's future setting", {
  skip_on_cran()
  skip_if_not("future" %in% names(formals(mice::mice)))
  skip_if_not_installed("future")
  d <- miclin_cohort[1:200, c("bmi", "age", "sex")]
  fx <- suppressWarnings(mice::mice(d, m = 2, maxit = 2, printFlag = FALSE, seed = 4,
                                    future = TRUE))
  same <- shifted_imputation(fx, "bmi", "continuous", 0, 4)
  expect_false(is.null(same$future))
  expect_identical(same$imp$bmi, fx$imp$bmi)
})
