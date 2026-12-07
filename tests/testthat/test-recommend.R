test_that("methods follow the documented rules", {
  plan <- mi_recommend(make_toy(), treatment = "trt", time = "time",
                       event = "event", id = "id", m_rule = "white")
  expect_s3_class(plan, "mi_plan")
  meth <- plan$method
  expect_equal(meth[["x_cont"]], "pmm")
  expect_equal(meth[["x_bin01"]], "pmm")
  expect_equal(meth[["x_binf"]], "logreg")
  expect_equal(meth[["x_nom"]], "polyreg")
  expect_equal(meth[["x_ord"]], "polr")
  for (v in c("x_full", "trt", "time", "event", "id", ".nelson_aalen")) {
    expect_equal(meth[[v]], "", info = v)
  }
})

test_that("predictor matrix includes outcome information and drops id/time", {
  plan <- mi_recommend(make_toy(), treatment = "trt", time = "time",
                       event = "event", id = "id", m_rule = "white")
  pm <- plan$predictorMatrix
  imputed <- names(plan$method)[plan$method != ""]
  expect_true(all(pm[imputed, "trt"] == 1))
  expect_true(all(pm[imputed, "event"] == 1))
  expect_true(all(pm[imputed, ".nelson_aalen"] == 1))
  expect_true(all(pm[, "time"] == 0))
  expect_true(all(pm[, "id"] == 0))
  expect_true(all(pm["x_full", ] == 0))
})

test_that("sparse categories and overrides", {
  d <- make_toy()
  d$x_nom <- as.character(d$x_nom)
  d$x_nom[which(!is.na(d$x_nom))[1:3]] <- "rare"
  plan <- mi_recommend(d, treatment = "trt", id = "id", m_rule = "white",
                       method_overrides = c(x_cont = "norm"))
  expect_equal(plan$method[["x_nom"]], "cart")
  expect_equal(plan$method[["x_cont"]], "norm")
  expect_equal(plan$reasons$reason[plan$reasons$variable == "x_cont"],
               "user override")
  expect_true("x_nom" %in% plan$flags$converted_to_factor)
})

test_that("many predictors relative to rows switches to cart", {
  d <- make_toy(n = 40)
  plan <- mi_recommend(d, treatment = "trt", id = "id", m_rule = "white")
  expect_true(plan$flags$high_dim)
  expect_equal(plan$method[["x_cont"]], "cart")
})

test_that("m rules", {
  d <- make_toy()
  frac <- mean(!stats::complete.cases(d))
  p_white <- mi_recommend(d, treatment = "trt", id = "id", m_rule = "white")
  expect_equal(p_white$m, m_rule_white(frac))

  p_fixed <- mi_recommend(d, treatment = "trt", id = "id",
                          m_rule = "fixed", m = 3)
  expect_equal(p_fixed$m, 3L)
  expect_match(p_fixed$m_details$note, "below the White rule")

  # No outcome: von Hippel falls back to White.
  p_vh <- mi_recommend(d, treatment = "trt", id = "id")
  expect_equal(p_vh$m_details$rule, "white")

  p_surv <- mi_recommend(d, treatment = "trt", time = "time",
                         event = "event", id = "id", pilot_m = 5, seed = 1)
  expect_equal(p_surv$m_details$rule, "von_hippel")
  expect_true(p_surv$m_details$fmi > 0 && p_surv$m_details$fmi < 1)
  expect_true(p_surv$m >= 5 && p_surv$m <= 100)
})

test_that("input validation gives clear errors", {
  d <- make_toy()
  expect_error(mi_recommend(d, treatment = "nope"), "not found")
  expect_error(mi_recommend(d, time = "time"), "both")
  expect_error(mi_recommend(d, m_rule = "fixed"), "is required")
  d2 <- d
  d2$trt[1] <- NA
  expect_error(mi_recommend(d2, treatment = "trt"), "must be complete")
  d3 <- d
  d3$event[1] <- 2
  expect_error(mi_recommend(d3, time = "time", event = "event"), "0/1")
  expect_error(mi_recommend(d, method_overrides = "pmm"), "named")
})

test_that("dates are kept but not used", {
  d <- make_toy()
  d$visit <- as.Date("2020-01-01") + seq_len(nrow(d))
  plan <- mi_recommend(d, treatment = "trt", id = "id", m_rule = "white")
  expect_equal(plan$method[["visit"]], "")
  expect_true(all(plan$predictorMatrix[, "visit"] == 0))
  expect_equal(plan$flags$dates_ignored, "visit")
})

test_that("plan prints", {
  plan <- mi_recommend(make_toy(), treatment = "trt", time = "time",
                       event = "event", id = "id", m_rule = "white")
  expect_snapshot(print(plan))
})
