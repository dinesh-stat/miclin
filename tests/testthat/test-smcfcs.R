sm_plan <- function() {
  suppressMessages(mi_recommend(miclin_cohort, treatment = "treated", time = "time",
                                event = "event", id = "id", m_rule = "fixed", m = 2))
}

sm_imp <- function() {
  if (is.null(causal_cache$sm_imp)) {
    causal_cache$sm_imp <- suppressMessages(suppressWarnings(mi_impute(
      miclin_cohort, sm_plan(), engine = "smcfcs", maxit = 3, seed = 7, check = FALSE,
      smformula = survival::Surv(time, event) ~ treated + age + bmi + stage + egfr +
        smoking + crp
    )))
  }
  causal_cache$sm_imp
}

test_that("engine = 'smcfcs' imputes with smcfcs and returns a mids", {
  skip_if_not_installed("smcfcs")
  imp <- sm_imp()
  expect_s3_class(imp, "mi_mids")
  expect_true(mice::is.mids(imp))
  expect_identical(imp$m, 2L)
  expect_identical(attr(imp, "mi_engine"), "smcfcs")
  done <- mi_complete(imp, action = 1)
  expect_false(anyNA(done[, c("bmi", "smoking", "egfr", "crp")]))
  expect_false(".nelson_aalen" %in% names(imp$data))
  # observed values are kept
  obs <- !is.na(miclin_cohort$bmi)
  expect_equal(done$bmi[obs], miclin_cohort$bmi[obs])
  info <- attr(imp, "mi_smcfcs")
  expect_identical(unname(info$method[c("bmi", "smoking")]), c("norm", "mlogit"))
  expect_identical(info$smtype, "coxph")
  # downstream analysis works and recovers the simulated effect roughly
  fit <- mi_cox(imp, survival::Surv(time, event) ~ treated + age + bmi + stage + egfr)
  hr <- summary(fit)$HR[summary(fit)$term == "treated"]
  expect_gt(hr, 0.55)
  expect_lt(hr, 0.9)
  expect_match(mi_report(imp), "smcfcs")
  w <- mi_weight(imp, treated ~ age + bmi + stage + egfr)
  expect_s3_class(mi_cox(w, survival::Surv(time, event) ~ treated), "mi_pooled")
  expect_message(utils::capture.output(print(imp)), "2 imputations of 1000 rows")
  expect_error(mi_sensitivity(imp, "egfr", delta = 0,
                              formula = survival::Surv(time, event) ~ treated),
               "smcfcs")
})

test_that("smcfcs imputations are reproducible and leave the RNG alone", {
  skip_if_not_installed("smcfcs")
  run <- function() suppressMessages(suppressWarnings(mi_impute(
    miclin_cohort, sm_plan(), engine = "smcfcs", maxit = 2, seed = 11, check = FALSE,
    smformula = survival::Surv(time, event) ~ treated + age + bmi + egfr
  )))
  set.seed(3)
  a <- run()
  after <- stats::runif(1)
  set.seed(3)
  expect_identical(stats::runif(1), after)
  b <- run()
  expect_identical(mi_complete(a, 1), mi_complete(b, 1))
})

test_that("mi_check() says why smcfcs convergence is not assessable", {
  skip_if_not_installed("smcfcs")
  chk <- mi_check(sm_imp())
  expect_false(chk$assessable)
  expect_false(chk$chains)
  expect_message(suppressWarnings(warn_check(chk)), "no chain statistics")
})

test_that("smcfcs works with a linear substantive model", {
  skip_if_not_installed("smcfcs")
  d <- miclin_cohort[, c("id", "age", "bmi", "egfr", "treated", "crp")]
  d$crp[is.na(d$crp)] <- stats::median(d$crp, na.rm = TRUE)
  plan <- suppressMessages(mi_recommend(d, treatment = "treated", outcome = "crp",
                                        id = "id", m_rule = "fixed", m = 2))
  imp <- suppressMessages(suppressWarnings(mi_impute(
    d, plan, engine = "smcfcs", smformula = crp ~ treated + age + bmi + egfr,
    smtype = "lm", maxit = 2, seed = 1, check = FALSE)))
  expect_false(anyNA(mi_complete(imp, 2)$bmi))
  expect_identical(attr(imp, "mi_smcfcs")$smtype, "lm")
})

test_that("engine = 'smcfcs' validates its input", {
  skip_if_not_installed("smcfcs")
  plan <- sm_plan()
  f <- survival::Surv(time, event) ~ treated + age
  expect_error(mi_impute(miclin_cohort, plan, engine = "smcfcs", seed = 1), "smformula")
  expect_error(mi_impute(miclin_cohort, plan, engine = "smcfcs", smformula = f,
                         parallel = TRUE, seed = 1), "parallel")
  expect_error(suppressMessages(mi_impute(miclin_cohort, plan, engine = "smcfcs",
                                          smformula = f, smtype = "lm", seed = 1)),
               "coxph")
  expect_error(suppressMessages(mi_impute(miclin_cohort, plan, engine = "smcfcs",
                                          smformula = age ~ treated, seed = 1)),
               "smtype")
  p2 <- plan
  p2$method["bmi"] <- "cart"
  expect_error(suppressMessages(mi_impute(miclin_cohort, p2, engine = "smcfcs",
                                          smformula = f, seed = 1)),
               "cart")
  expect_error(suppressMessages(mi_impute(miclin_cohort, plan, engine = "smcfcs",
                                          smformula = bmi ~ treated, smtype = "lm",
                                          seed = 1)),
               "fully observed")
})

test_that("substantive-model covariates stay in the smcfcs covariate models", {
  vars <- c("time", "event", "age", "bmi", "egfr", "region")
  pred <- matrix(0L, 6, 6, dimnames = list(vars, vars))
  pred["bmi", "region"] <- 1L
  todo <- stats::setNames(vars %in% c("bmi", "egfr"), vars)
  out <- force_sm_predictors(pred, survival::Surv(time, event) ~ age + bmi + egfr,
                             c("time", "event"), todo)
  expect_identical(unname(out["bmi", c("age", "egfr", "region", "bmi")]), c(1L, 1L, 1L, 0L))
  expect_identical(unname(out["egfr", c("age", "bmi")]), c(1L, 1L))
  expect_identical(sum(out[c("time", "event", "age", "region"), ]), 0L)
  expect_identical(sum(out[, c("time", "event")]), 0L)

  skip_if_not_installed("smcfcs")
  plan <- sm_plan()
  plan$predictorMatrix["bmi", c("age", "egfr")] <- 0L
  imp <- suppressMessages(suppressWarnings(mi_impute(
    miclin_cohort, plan, engine = "smcfcs", maxit = 1, seed = 7, check = FALSE,
    smformula = survival::Surv(time, event) ~ treated + age + bmi + egfr
  )))
  used <- attr(imp, "mi_smcfcs")$predictorMatrix
  expect_identical(unname(used["bmi", c("treated", "age", "egfr")]), c(1L, 1L, 1L))
})
