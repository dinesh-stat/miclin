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
  d3$event[1] <- -1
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
  expect_snapshot(print(plan), transform = mask_numbers)
})

test_that("the default predictor matrix is congenial: all variables predict", {
  plan <- mi_recommend(miclin_cohort, treatment = "treated", time = "time",
                       event = "event", id = "id", m_rule = "white")
  pm <- plan$predictorMatrix
  expect_identical(plan$predictor_details$rule, "all")
  # bmi is imputed from every analysis variable, including those quickpred
  # used to drop.
  for (v in c("age", "sex", "stage", "smoking", "egfr", "crp", "diabetes",
              "treated", "event", ".nelson_aalen")) {
    expect_identical(pm["bmi", v], 1L, info = v)
  }
  expect_identical(pm["bmi", "bmi"], 0L)
  expect_true(all(pm[, c("time", "id")] == 0))
  imputed <- names(plan$method)[plan$method != ""]
  others <- setdiff(colnames(pm), c("time", "id"))
  for (v in imputed) expect_true(all(pm[v, setdiff(others, v)] == 1), info = v)
  # quickpred on request still drops weak predictors, but never the forced
  # covariates.
  qp <- mi_recommend(miclin_cohort, treatment = "treated", time = "time",
                     event = "event", id = "id", m_rule = "white",
                     predictors = "quickpred", mincor = 0.5,
                     covariates = c("sex", "stage"))
  expect_identical(qp$predictor_details$rule, "quickpred")
  q <- qp$predictorMatrix
  expect_true(all(q[imputed, c("sex", "stage", "treated", "event", ".nelson_aalen")] == 1))
  expect_lt(sum(q), sum(pm))
  expect_error(mi_recommend(miclin_cohort, treatment = "treated", time = "time",
                            event = "event", id = "id", covariates = "time"),
               "must not include")
})

test_that("wide data switch to quickpred automatically", {
  d <- make_toy()
  extra <- withr::with_seed(5, as.data.frame(matrix(stats::rnorm(nrow(d) * 30), nrow(d))))
  d <- cbind(d, extra)
  plan <- mi_recommend(d, treatment = "trt", time = "time", event = "event",
                       id = "id", m_rule = "white", covariates = "x_full")
  expect_identical(plan$predictor_details$rule, "quickpred")
  expect_match(plan$predictor_details$reason, "> 25")
  imputed <- names(plan$method)[plan$method != ""]
  expect_true(all(plan$predictorMatrix[imputed, c("x_full", "trt", "event")] == 1))
  all_plan <- mi_recommend(d, treatment = "trt", time = "time", event = "event",
                           id = "id", m_rule = "white", predictors = "all")
  expect_identical(all_plan$predictor_details$rule, "all")
})

test_that("mi_impute forces covariates into a given plan and takes maxit", {
  plan <- mi_recommend(miclin_cohort, treatment = "treated", time = "time",
                       event = "event", id = "id", m_rule = "fixed", m = 2,
                       predictors = "quickpred", mincor = 0.9)
  imp <- suppressWarnings(mi_impute(miclin_cohort, plan, covariates = c("sex", "crp"),
                                    maxit = 3, seed = 1, check = FALSE))
  imputed <- names(imp$method)[imp$method != ""]
  expect_true(all(imp$predictorMatrix[imputed, c("sex", "treated", "event", ".nelson_aalen")] == 1))
  expect_true(all(imp$predictorMatrix[setdiff(imputed, "crp"), "crp"] == 1))
  expect_equal(imp$iteration, 3)
  expect_identical(attr(imp, "mi_plan")$roles$covariates, c("sex", "crp"))
  expect_error(mi_impute(miclin_cohort, plan, covariates = "zzz", seed = 1), "not in the plan")
  expect_error(mi_impute(miclin_cohort, plan, maxit = 0, seed = 1), "maxit")
})
