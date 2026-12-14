passive_data <- function() {
  d <- miclin_cohort
  d$age_egfr <- d$age * d$egfr
  d
}

passive_plan <- function(d = passive_data()) {
  suppressMessages(mi_recommend(d, treatment = "treated", time = "time",
                                event = "event", id = "id", m_rule = "fixed", m = 2))
}

test_that("mi_passive() sets the method, predictors and visit sequence", {
  plan <- mi_passive(passive_plan(), age_egfr = ~ age * egfr)
  expect_identical(plan$method[["age_egfr"]], "~I(age * egfr)")
  pm <- plan$predictorMatrix
  expect_true(all(pm[c("age", "egfr"), "age_egfr"] == 0))
  expect_true(all(pm["age_egfr", ] == 0))
  vs <- plan$visitSequence
  expect_gt(match("age_egfr", vs), match("egfr", vs))
  expect_identical(plan$passive, list(age_egfr = c("age", "egfr")))
  r <- plan$reasons[plan$reasons$variable == "age_egfr", ]
  expect_match(r$reason, "passive")
  # an expression already wrapped in I() is kept as it is
  p2 <- mi_passive(passive_plan(), age_egfr = ~ I(age * egfr))
  expect_identical(p2$method[["age_egfr"]], "~I(age * egfr)")
})

test_that("passive variables stay consistent with their components", {
  d <- passive_data()
  plan <- mi_passive(passive_plan(d), age_egfr = ~ age * egfr)
  imp <- suppressMessages(mi_impute(d, plan, seed = 4, check = FALSE,
                                    covariates = c("age", "egfr", "age_egfr")))
  for (i in 1:2) {
    done <- mi_complete(imp, action = i)
    expect_false(anyNA(done$age_egfr))
    expect_equal(done$age_egfr, done$age * done$egfr)
  }
  expect_true(all(imp$predictorMatrix["egfr", "age_egfr"] == 0))
  expect_match(mi_report(imp), "passive imputation")
})

test_that("a body mass index is recomputed from imputed weight and height", {
  withr::local_seed(5)
  n <- 300
  d <- data.frame(id = seq_len(n), height = stats::rnorm(n, 170, 10),
                  weight = stats::rnorm(n, 75, 12), trt = stats::rbinom(n, 1, 0.5))
  d$weight[sample(n, 40)] <- NA
  d$height[sample(n, 30)] <- NA
  d$bmi <- d$weight / (d$height / 100)^2
  plan <- suppressMessages(mi_recommend(d, treatment = "trt", id = "id",
                                        m_rule = "fixed", m = 2))
  plan <- mi_passive(plan, bmi = ~ weight / (height / 100)^2)
  imp <- suppressMessages(mi_impute(d, plan, seed = 1, check = FALSE))
  done <- mi_complete(imp, action = 2)
  expect_equal(done$bmi, done$weight / (done$height / 100)^2)
})

test_that("mi_passive() validates its input", {
  plan <- passive_plan()
  expect_error(mi_passive(list(), x = ~ age), "mi_plan")
  expect_error(mi_passive(plan), "at least one")
  expect_error(mi_passive(plan, ~ age), "named")
  expect_error(mi_passive(plan, age_egfr = "age * egfr"), "one-sided")
  expect_error(mi_passive(plan, nope = ~ age * egfr), "not a column")
  expect_error(mi_passive(plan, treated = ~ age), "cannot be passive")
  expect_error(mi_passive(plan, age_egfr = ~ age * nope), "not in the plan")
  expect_error(mi_passive(plan, age_egfr = ~ age_egfr + 1), "itself")
  expect_error(mi_passive(plan, age_egfr = ~ 1), "no columns")
  expect_warning(mi_passive(plan, age = ~ I(egfr * 2)), "no missing values")
})

test_that("cyclic passive definitions are refused", {
  expect_error(passive_visit_sequence(c(a = "~I(b)", b = "~I(a)"),
                                      list(a = "b", b = "a")),
               "cycle")
  expect_identical(passive_visit_sequence(c(x = "pmm", a = "~I(b)", b = "~I(x)"),
                                          list(a = "b", b = "x")),
                   c("x", "b", "a"))
})
