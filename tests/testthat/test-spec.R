spec_example <- function(impute = NULL) {
  mi_spec(
    impute = impute,
    design = list(type = "weight", formula = treated ~ age + sex + diabetes + stage),
    table = list(by = "treated", include = c("age", "sex", "stage")),
    analyses = list(
      hr = list(fn = "mi_cox", formula = survival::Surv(time, event) ~ treated),
      rmst = list(fn = "mi_rmst", formula = survival::Surv(time, event) ~ treated, tau = 3),
      boot = list(fn = "mi_bootstrap", formula = survival::Surv(time, event) ~ treated,
                  method = "bootstrap", R = 20)
    ),
    seed = 2026
  )
}

test_that("a run equals the steps done by hand and is reproducible", {
  skip_on_cran()
  cc <- cohort_cc()
  spec <- spec_example()
  set.seed(7)
  before <- .Random.seed
  run <- suppressMessages(mi_run(spec, cc))
  expect_identical(.Random.seed, before)
  expect_s3_class(run, "mi_run")
  w <- mi_weight(cc, treated ~ age + sex + diabetes + stage)
  expect_equal(tidy(run$results$hr), tidy(mi_cox(w, survival::Surv(time, event) ~ treated)))
  expect_equal(run$results$rmst$estimate,
               mi_rmst(w, survival::Surv(time, event) ~ treated, tau = 3)$estimate)
  b <- mi_bootstrap(w, survival::Surv(time, event) ~ treated, method = "bootstrap", R = 20,
                    seed = 2026)
  expect_equal(tidy(run$results$boot), tidy(b))
  expect_s3_class(run$table, "gtsummary")
  expect_s3_class(run$balance, "mi_balance")
  run2 <- suppressMessages(mi_run(spec, cc))
  expect_equal(tidy(run2$results$boot), tidy(run$results$boot))
  expect_true(all(c("R", "miclin", "WeightIt") %in% names(run$versions)))
  expect_message(utils::capture.output(print(run)), "Analysis specification")
  # a stored spec gives the same run
  f <- withr::local_tempfile(fileext = ".rds")
  saveRDS(spec, f)
  run3 <- suppressMessages(mi_run(readRDS(f), cc))
  expect_equal(tidy(run3$results$hr), tidy(run$results$hr))
})

test_that("the imputation step uses the seed", {
  skip_on_cran()
  spec <- mi_spec(
    impute = list(treatment = "treated", time = "time", event = "event", id = "id",
                  m_rule = "fixed", m = 2, check = FALSE),
    design = list(type = "match", formula = treated ~ age + sex + bmi),
    analyses = list(km = list(fn = "mi_km", formula = survival::Surv(time, event) ~ treated)),
    seed = 11
  )
  run <- suppressMessages(mi_run(spec, miclin_cohort))
  imp <- suppressMessages(mi_impute(miclin_cohort, treatment = "treated", time = "time",
                                    event = "event", id = "id", m_rule = "fixed", m = 2,
                                    check = FALSE, seed = 11))
  expect_equal(mice::complete(run$imputed, 2), mice::complete(imp, 2))
  expect_s3_class(run$results$km, "mi_curve")
  expect_message(print(spec), "mi_impute")
})

test_that("bad specifications are refused", {
  expect_error(mi_spec(analyses = list(list(fn = "mi_cox"))), "named list")
  expect_error(mi_spec(analyses = list(a = list(fn = "system"))), "not a miclin")
  expect_error(mi_spec(analyses = list(a = list(formula = 1))), "needs")
  expect_error(mi_spec(design = list(type = "other", formula = a ~ b)), "type")
  expect_error(mi_spec(design = list(type = "weight")), "formula")
  expect_error(mi_spec(seed = -1), "seed")
  expect_error(mi_run(list(), cohort_cc()), "mi_spec")
})
