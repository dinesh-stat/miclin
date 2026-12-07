test_that("tidy() of a pooled model equals the pooled summary", {
  fit <- mi_cox(cohort_imp(), survival::Surv(time, event) ~ treated + age)
  td <- tidy(fit)
  expect_s3_class(td, "tbl_df")
  expect_named(td, c("term", "estimate", "std.error", "statistic", "df",
                     "p.value", "conf.low", "conf.high", "fmi"))
  s <- summary(fit$pooled, conf.int = TRUE, exponentiate = TRUE)
  expect_equal(td$estimate, s$estimate, tolerance = 1e-10)
  expect_equal(td$conf.low, s$conf.low, tolerance = 1e-10)
  expect_equal(td$std.error, s$std.error, tolerance = 1e-10)
  # Log scale and another confidence level.
  tl <- tidy(fit, exponentiate = FALSE, conf.level = 0.9)
  s9 <- summary(fit$pooled, conf.int = TRUE, conf.level = 0.9)
  expect_equal(tl$estimate, s9$estimate, tolerance = 1e-10)
  expect_equal(tl$conf.high, s9$conf.high, tolerance = 1e-10)
  expect_false("conf.low" %in% names(tidy(fit, conf.int = FALSE)))
})

test_that("tidy() of a complete-data model equals the model's own estimates", {
  cc <- cohort_cc()
  fit <- mi_cox(cc, survival::Surv(time, event) ~ treated + age)
  td <- tidy(fit)
  ref <- survival::coxph(survival::Surv(time, event) ~ treated + age, data = cc)
  expect_equal(td$estimate, unname(exp(stats::coef(ref))), tolerance = 1e-8)
  expect_equal(td$std.error, unname(sqrt(diag(stats::vcov(ref)))), tolerance = 1e-8)
  expect_equal(td$p.value, unname(summary(ref)$coefficients[, "Pr(>|z|)"]),
               tolerance = 1e-8)
  expect_equal(td$conf.low, unname(summary(ref)$conf.int[, "lower .95"]),
               tolerance = 1e-8)
  lin <- mi_model(cc, age ~ treated, family = "linear")
  ci <- stats::confint(stats::lm(age ~ treated, data = cc))
  expect_equal(tidy(lin)$conf.low, unname(ci[, 1]), tolerance = 1e-8)
})

test_that("glance() describes the fit", {
  wi <- cohort_wimp()
  g <- glance(mi_cox(wi, surv_f()))
  expect_equal(nrow(g), 1L)
  expect_identical(g$family, "cox")
  expect_equal(g$m, 2)
  expect_identical(g$design, "weighting")
  expect_identical(g$estimand, "ATE")
  expect_identical(g$method, "glm")
  expect_equal(g$n, nrow(cohort_imp()$data))
  expect_gt(g$nevent, 0)
  cc <- cohort_cc()
  gs <- glance(mi_cox(cc, surv_f()))
  expect_equal(gs$n, nrow(cc))
  expect_equal(gs$nevent, sum(cc$event))
})

test_that("tidy() of a balance summarises SMDs over imputations", {
  b <- mi_balance(cohort_wimp())
  td <- tidy(b)
  expect_true(all(c("variable", "sample", "smd_mean", "smd_median", "smd_min",
                    "smd_max", "var_ratio", "ks") %in% names(td)))
  across <- b$Balance.Across.Imputations
  across <- across[across$Type != "Distance", ]
  adj <- td[td$sample == "Adjusted", ]
  un <- td[td$sample == "Unadjusted", ]
  expect_equal(adj$smd_mean, across$Mean.Diff.Adj, tolerance = 1e-10)
  expect_equal(adj$smd_min, across$Min.Diff.Adj, tolerance = 1e-10)
  expect_equal(adj$smd_max, across$Max.Diff.Adj, tolerance = 1e-10)
  expect_equal(un$smd_mean, across$Mean.Diff.Un, tolerance = 1e-10)
  per <- vapply(b$Imputation.Balance, function(x) x$Balance["age", "Diff.Adj"], numeric(1))
  expect_equal(adj$smd_median[adj$variable == "age"], stats::median(per), tolerance = 1e-10)
  g <- glance(b)
  expect_equal(g$m, 2L)
  expect_equal(g$max_abs_smd_adjusted, max(abs(per), abs(across$Min.Diff.Adj),
                                           abs(across$Max.Diff.Adj)), tolerance = 1e-10)
  expect_equal(glance(b, threshold = 1e-6)$n_unbalanced, nrow(across))
})

test_that("tidy() of a curve gives the pooled curve by group", {
  km <- mi_km(cohort_cc(), surv_f())
  td <- tidy(km)
  expect_equal(nrow(td), nrow(km$curves))
  expect_setequal(unique(td$strata), c("0", "1"))
  expect_equal(td$estimate, km$curves$estimate)
  g <- glance(km)
  expect_identical(g$type, "km")
  expect_equal(g$groups, 2L)
})

test_that("tbl_regression still works alongside the tidiers", {
  fit <- mi_cox(cohort_imp(), surv_f())
  tb <- gtsummary::tbl_regression(fit)
  expect_equal(tb$table_body$estimate[tb$table_body$variable == "treated"][1],
               tidy(fit)$estimate[1], tolerance = 1e-10)
})
