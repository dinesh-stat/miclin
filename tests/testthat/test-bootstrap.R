test_that("M-estimation reproduces WeightIt's coxph_weightit on complete data", {
  skip_if_old_weightit()
  cc <- cohort_cc()
  w <- mi_weight(cc, ps_formula())
  fit <- mi_bootstrap(w, surv_f())
  expect_s3_class(fit, "mi_pooled")
  expect_true(fit$bootstrap)
  expect_identical(fit$variance_method, "mestimation")
  ref <- WeightIt::coxph_weightit(surv_f(), data = causal_data(w, 1, all = TRUE),
                                  weightit = w)
  td <- tidy(fit, exponentiate = FALSE)
  expect_equal(td$estimate, unname(stats::coef(ref)), tolerance = 1e-10)
  expect_equal(td$std.error, unname(sqrt(diag(stats::vcov(ref)))), tolerance = 1e-10)
  # The point estimate is close to that of the usual weighted Cox model
  # (coxph_weightit() handles tied times slightly differently).
  usual <- tidy(mi_cox(w, surv_f()), exponentiate = FALSE)
  expect_equal(td$estimate, usual$estimate, tolerance = 1e-2)
  # Logistic models use glm_weightit().
  lg <- mi_bootstrap(w, event ~ treated, family = "logistic")
  ref2 <- WeightIt::glm_weightit(event ~ treated, data = causal_data(w, 1, all = TRUE),
                                 weightit = w, family = stats::binomial())
  expect_equal(tidy(lg, exponentiate = FALSE)$std.error,
               unname(sqrt(diag(stats::vcov(ref2)))), tolerance = 1e-10)
})

test_that("M-estimation results are pooled over imputations by Rubin's rules", {
  skip_if_old_weightit()
  wi <- cohort_wimp()
  fit <- mi_bootstrap(wi, surv_f())
  per <- lapply(1:2, function(i) {
    WeightIt::coxph_weightit(surv_f(), data = causal_data(wi, i, all = TRUE),
                             weightit = wi$models[[i]])
  })
  q <- vapply(per, stats::coef, numeric(1))
  u <- vapply(per, function(f) stats::vcov(f)[1, 1], numeric(1))
  tot <- mean(u) + 1.5 * stats::var(q)
  td <- tidy(fit, exponentiate = FALSE)
  expect_equal(td$estimate, mean(q), tolerance = 1e-10)
  expect_equal(td$std.error, sqrt(tot), tolerance = 1e-10)
  tb <- gtsummary::tbl_regression(fit)
  note <- tb$table_styling$source_note$source_note
  expect_match(note, "M-estimation")
  expect_match(note, "pooled over m = 2")
  expect_no_match(note, "as fixed")
  expect_match(mi_report(fit), "M-estimation")
  expect_no_match(mi_report(fit), "as fixed")
})

test_that("the bootstrap redoes matching in each resample and is reproducible", {
  cc <- cohort_cc()
  mm <- mi_match(cc, ps_formula())
  expect_error(mi_bootstrap(mm, surv_f(), method = "mestimation"), "matching")
  set.seed(99)
  a0 <- stats::runif(1)
  set.seed(99)
  expect_message(b1 <- mi_bootstrap(mm, surv_f(), R = 20, seed = 11), "matching")
  expect_identical(stats::runif(1), a0)
  b2 <- suppressMessages(mi_bootstrap(mm, surv_f(), R = 20, seed = 11))
  expect_identical(tidy(b1), tidy(b2))
  expect_identical(b1$variance_method, "bootstrap")
  expect_equal(b1$R, 20)
  td <- tidy(b1, exponentiate = FALSE)
  usual <- tidy(mi_cox(mm, surv_f()), exponentiate = FALSE)
  expect_equal(td$estimate, usual$estimate, tolerance = 1e-8)
  expect_true(td$std.error > 0 && td$std.error < 1)
  expect_match(mi_report(b1), "bootstrap standard errors \\(20 resamples")
  # One resample by hand: resample with the stored seed, rematch, refit.
  seeds <- withr::with_seed(11, sample.int(.Machine$integer.max, 20))
  set.seed(seeds[1])
  db <- cc[sample.int(nrow(cc), replace = TRUE), ]
  rownames(db) <- NULL
  mb <- mi_match(db, ps_formula())
  rb <- survival::coxph(surv_f(), data = MatchIt::match_data(mb, data = db),
                        weights = weights)
  one <- boot_one(mm, 1, causal_info(mm), surv_f(), "cox", seeds[1:2], FALSE)
  expect_equal(unname(one$coef), unname(stats::coef(mi_cox(mm, surv_f())$fit)), tolerance = 1e-8)
  set.seed(seeds[1])
  expect_equal(unname(outcome_coef(redo_ps(cc[sample.int(nrow(cc), replace = TRUE), ], causal_info(mm)),
                                   surv_f(), "cox")$coef), unname(stats::coef(rb)), tolerance = 1e-8)
})

test_that("truncated weights fall back to the bootstrap and parallel gives the same", {
  cc <- cohort_cc()
  w <- mi_weight(cc, treated ~ age + sex + diabetes + stage, trim = 0.95)
  expect_error(mi_bootstrap(w, surv_f(), method = "mestimation"), "truncated")
  expect_message(b <- mi_bootstrap(w, surv_f(), R = 10, seed = 3), "truncated")
  expect_identical(b$variance_method, "bootstrap")
  skip_if_not_installed("future.apply")
  skip_on_cran()
  bp <- suppressMessages(mi_bootstrap(w, surv_f(), R = 10, seed = 3, parallel = TRUE))
  expect_equal(tidy(bp), tidy(b))
})

test_that("bootstrap on imputed weighting pools bootstrap variances", {
  skip_on_cran()
  wi <- cohort_wimp()
  b <- mi_bootstrap(wi, surv_f(), method = "bootstrap", R = 10, seed = 5)
  expect_equal(b$m, 2L)
  expect_equal(b$pooled$pooled$m, 2L)
  p <- b$pooled$pooled
  expect_equal(p$t, p$ubar + (1 + 1 / 2) * p$b, tolerance = 1e-12)
  expect_error(mi_bootstrap(wi, surv_f(), R = 1), "R")
  expect_error(mi_bootstrap(cohort_cc(), surv_f()), "mi_match")
})

test_that("M-estimation standard errors are not the fixed-weight ones and match a bootstrap", {
  skip_on_cran()
  skip_if_old_weightit()
  cc <- cohort_cc()
  w <- mi_weight(cc, ps_formula())
  d <- causal_data(w, 1, all = TRUE)
  d$.w_fixed <- w$weights
  # Fixed-weight robust standard errors.
  fixed_cox <- sqrt(stats::vcov(survival::coxph(surv_f(), data = d, weights = .w_fixed,
                                                robust = TRUE))[1, 1])
  fixed_lg <- sqrt(stats::vcov(WeightIt::glm_weightit(event ~ treated, data = d,
                                                      weights = d$.w_fixed,
                                                      family = stats::binomial(),
                                                      vcov = "HC0"))[2, 2])
  cox <- tidy(mi_bootstrap(w, surv_f()), exponentiate = FALSE)$std.error
  lg <- tidy(mi_bootstrap(w, event ~ treated, family = "logistic"),
             exponentiate = FALSE)$std.error[2]
  expect_gt(abs(cox / fixed_cox - 1), 0.05)
  expect_gt(abs(lg / fixed_lg - 1), 0.05)
  # A bootstrap written by hand that re-estimates the propensity score.
  boot <- withr::with_seed(1, replicate(400, {
    db <- cc[sample.int(nrow(cc), replace = TRUE), ]
    ps <- stats::fitted(stats::glm(ps_formula(), data = db, family = stats::binomial()))
    db$wt <- ifelse(db$treated == 1, 1 / ps, 1 / (1 - ps))
    c(cox = unname(stats::coef(survival::coxph(surv_f(), data = db, weights = wt))),
      lg = unname(stats::coef(suppressWarnings(
        stats::glm(event ~ treated, data = db, weights = wt, family = stats::binomial())))[2]))
  }))
  expect_equal(cox, stats::sd(boot["cox", ]), tolerance = 0.10)
  expect_equal(lg, stats::sd(boot["lg", ]), tolerance = 0.10)
})

test_that("M-estimation needs WeightIt 2.2.0; auto falls back to the bootstrap", {
  cc <- cohort_cc()
  w <- mi_weight(cc, ps_formula())
  local_mocked_bindings(weightit_version = function() package_version("2.1.0"))
  expect_error(mi_bootstrap(w, surv_f(), method = "mestimation"), "2.2.0")
  expect_message(b <- mi_bootstrap(w, surv_f(), R = 10, seed = 1), "Using the bootstrap")
  expect_identical(b$variance_method, "bootstrap")
  expect_match(b$variance, "bootstrap standard errors")
  expect_no_match(mi_report(b), "M-estimation")
  expect_error(mi_bootstrap(w, event ~ treated, family = "logistic",
                            method = "mestimation"), "2.2.0")
})

test_that("a WeightIt fit without the M-estimation variance is refused", {
  skip_if_old_weightit()
  cc <- cohort_cc()
  w <- mi_weight(cc, ps_formula())
  real <- WeightIt::coxph_weightit
  local_mocked_bindings(coxph_weightit = function(...) {
    f <- real(...)
    f$vcov_type <- "HC0"
    f
  }, .package = "WeightIt")
  expect_error(mi_bootstrap(w, surv_f()), "not the M-estimation variance")
  real_glm <- WeightIt::glm_weightit
  local_mocked_bindings(glm_weightit = function(...) {
    f <- real_glm(...)
    f$vcov_type <- NULL
    f
  }, .package = "WeightIt")
  expect_error(mi_bootstrap(w, event ~ treated, family = "logistic"), "unrecorded")
})
