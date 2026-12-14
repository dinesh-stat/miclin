fake_sens <- function(delta, est, lo, hi) {
  data.frame(delta = delta, term = "treated", estimate = est, conf.low = lo,
             conf.high = hi, p.value = NA_real_)
}

test_that("find_tipping() interpolates where the CI reaches the null", {
  # hazard ratios: significant at 0, upper limit reaches 1 between 10 and 20
  r <- fake_sens(c(-20, -10, 0, 10, 20), est = c(0.6, 0.65, 0.7, 0.78, 0.9),
                 lo = c(0.5, 0.55, 0.6, 0.65, 0.75),
                 hi = c(0.7, 0.8, 0.85, 0.95, 1.1))
  tp <- find_tipping(r, ratio = TRUE)
  above <- tp$tipping$delta[tp$tipping$direction == "above" &
                              tp$tipping$criterion == "significance"]
  f1 <- log(0.95)
  f2 <- log(1.1)
  expect_equal(above, 10 - f1 * 10 / (f2 - f1))
  expect_true(is.na(tp$tipping$delta[tp$tipping$direction == "below" &
                                       tp$tipping$criterion == "significance"]))
  expect_true(all(is.na(tp$tipping$delta[tp$tipping$criterion == "estimate"])))
  expect_identical(tp$significant, c(TRUE, TRUE, TRUE, TRUE, FALSE))
  # differences: not significant at 0, becomes significant below; estimate crosses 0
  d <- fake_sens(c(-2, -1, 0, 1), est = c(-1.5, -0.6, 0.2, 0.5),
                 lo = c(-2.5, -1.4, -0.6, -0.3), hi = c(-0.5, 0.2, 1, 1.3))
  tp2 <- find_tipping(d, ratio = FALSE)
  below <- tp2$tipping[tp2$tipping$direction == "below", ]
  expect_equal(below$delta[below$criterion == "significance"], -1 - 0.2 * (-1) / (-0.5 - 0.2))
  expect_equal(below$delta[below$criterion == "estimate"], 0 - 0.2 * (-1) / (-0.6 - 0.2))
  expect_identical(tp2$null, 0)
})

test_that("mi_tipping_point() runs the sensitivity analysis over the grid", {
  imp <- cohort_imp()
  f <- survival::Surv(time, event) ~ treated + egfr
  tp <- mi_tipping_point(imp, "egfr", delta = c(-30, 30), formula = f, term = "egfr")
  expect_s3_class(tp, "mi_tipping_point")
  expect_identical(tp$results$delta, c(-30, 0, 30))
  ref <- tidy(mi_cox(imp, f))
  expect_equal(tp$results$estimate[2], ref$estimate[ref$term == "egfr"])
  expect_identical(nrow(tp$tipping), 4L)
  expect_true(is.logical(tp$results$significant))
  expect_message(utils::capture.output(print(tp)), "Tipping-point")
  expect_s3_class(tidy(tp), "tbl_df")
  skip_if_not_installed("ggplot2")
  expect_s3_class(plot(tp), "ggplot")
})

test_that("shifting one arm changes only that arm's imputed values", {
  imp <- cohort_imp()
  tr <- imp$data$treated == 1
  wh <- imp$where[, "egfr"]
  mask <- as.integer(tr[wh])
  a <- shifted_imputation(imp, "egfr", "continuous", 50, seed = 2026, mask = mask)
  b <- shifted_imputation(imp, "egfr", "continuous", 0, seed = 2026, mask = mask)
  diff <- as.matrix(a$imp$egfr) - as.matrix(b$imp$egfr)
  treated_rows <- tr[wh]
  expect_gt(mean(diff[treated_rows, ]), 35)
  expect_lt(abs(mean(diff[!treated_rows, ])), 10)
})

test_that("mi_tipping_point() shifts one arm and validates input", {
  imp <- cohort_imp()
  f <- survival::Surv(time, event) ~ treated + egfr
  tp <- mi_tipping_point(imp, "egfr", delta = c(-20, 20), formula = f, arm = 1)
  expect_identical(tp$treatment, "treated")
  expect_identical(attr(tp$results, "shifted"), "subset")
  expect_message(utils::capture.output(print(tp)), "treated = 1")
  expect_error(mi_tipping_point(cohort_cc(), "egfr", c(-1, 1), formula = f), "mids")
  expect_error(mi_tipping_point(imp, "egfr", 5, formula = f), "grid")
  expect_error(mi_tipping_point(imp, "egfr", c(-1, 1), formula = f, arm = 3), "arm")
  expect_error(mi_tipping_point(imp, "egfr", c(-1, 1), formula = f, arm = 1,
                                treatment = "nope"), "treatment")
  expect_error(mi_sensitivity(imp, "egfr", 1, formula = f, shift_where = TRUE),
               "one value per row")
  expect_error(mi_sensitivity(imp, "egfr", 1, formula = f,
                              shift_where = rep(FALSE, nrow(imp$data))),
               "selects none")
})

test_that("root_between() handles flat segments", {
  expect_identical(root_between(0, 1, 2, 2), 1)
  expect_equal(root_between(0, 2, -1, 1), 1)
})
