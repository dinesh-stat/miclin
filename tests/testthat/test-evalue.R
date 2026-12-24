test_that("E-values match VanderWeele and Ding's example", {
  # RR 3.9 (1.8 to 8.7): E-values 7.26 and 3.0 (Ann Intern Med 2017).
  e <- mi_evalue(3.9, 1.8, 8.7, type = "RR")
  expect_s3_class(e, "mi_evalue")
  expect_equal(e$evalue_estimate, 3.9 + sqrt(3.9 * 2.9))
  expect_equal(round(e$evalue_estimate, 2), 7.26)
  expect_equal(e$evalue_ci, 1.8 + sqrt(1.8 * 0.8))
  expect_equal(round(e$evalue_ci, 1), 3.0)
})

test_that("protective effects, null-crossing intervals and conversions", {
  e <- mi_evalue(0.5, 0.3, 0.8, type = "RR")
  expect_equal(e$evalue_estimate, 2 + sqrt(2))
  expect_equal(e$evalue_ci, 1.25 + sqrt(1.25 * 0.25))
  expect_equal(mi_evalue(1.3, 0.9, 1.8, type = "RR")$evalue_ci, 1)
  # Common outcome: OR -> sqrt(OR); HR -> (1 - 0.5^sqrt(HR)) / (1 - 0.5^sqrt(1/HR)).
  eo <- mi_evalue(4, 2, 8, type = "OR")
  expect_equal(eo$rr, 2)
  expect_equal(eo$evalue_estimate, 2 + sqrt(2))
  hr <- 0.6
  rr <- (1 - 0.5^sqrt(hr)) / (1 - 0.5^sqrt(1 / hr))
  eh <- mi_evalue(hr, 0.5, 0.7, type = "HR")
  expect_equal(eh$rr, rr)
  expect_equal(eh$evalue_estimate, 1 / rr + sqrt(1 / rr * (1 / rr - 1)))
  # Rare outcome: the HR is used as a risk ratio.
  er <- mi_evalue(hr, 0.5, 0.7, type = "HR", rare = TRUE)
  expect_equal(er$evalue_estimate, 1 / hr + sqrt(1 / hr * (1 / hr - 1)))
  expect_equal(er$evalue_ci, 1 / 0.7 + sqrt(1 / 0.7 * (1 / 0.7 - 1)))
  # A non-null reference.
  expect_equal(mi_evalue(2, 1.5, 3, type = "RR", true = 2)$evalue_estimate, 1)
})

test_that("mi_evalue takes the treatment row of a model", {
  fit <- mi_cox(cohort_wimp(), surv_f())
  e <- mi_evalue(fit)
  td <- tidy(fit)
  expect_identical(e$type, "HR")
  expect_identical(e$term, "treated")
  expect_equal(e$estimate, td$estimate[td$term == "treated"], tolerance = 1e-10)
  expect_message(utils::capture.output(print(e)), "E-value")
  lfit <- mi_model(cohort_cc(), event ~ treated, family = "logistic")
  expect_identical(mi_evalue(lfit, term = "treated")$type, "OR")
  expect_error(mi_evalue(mi_model(cohort_cc(), age ~ treated, family = "linear"),
                         term = "treated"),
               "linear")
  expect_error(mi_evalue(2), "type")
  expect_error(mi_evalue(-1, type = "RR"), "positive")
  expect_error(mi_evalue(2, type = "XX"), "type")
})

test_that("mi_evalue never falls back to another term", {
  cc <- cohort_cc()
  cc$arm <- factor(ifelse(cc$treated == 1, "Yes", "No"), levels = c("No", "Yes"))
  # A model whose first term is not the treatment, with a factor treatment
  # (coefficient "armYes").
  fit <- mi_model(cc, survival::Surv(time, event) ~ age + arm, family = "cox")
  fit$treatment <- "arm"
  e <- mi_evalue(fit)
  expect_identical(e$term, "armYes")
  td <- tidy(fit)
  expect_equal(e$estimate, td$estimate[td$term == "armYes"], tolerance = 1e-12)
  expect_identical(mi_evalue(fit, term = "age")$term, "age")
  # A misspelled term is an error, not the first term.
  expect_error(mi_evalue(fit, term = "agee"), "matches no model term")
  # A prefix matching several terms is an error.
  fit3 <- mi_model(cc, survival::Surv(time, event) ~ treated + stage, family = "cox")
  expect_error(mi_evalue(fit3, term = "stage"), "several model terms")
  fit3$treatment <- NULL
  expect_error(mi_evalue(fit3), "no stored treatment")
})

test_that("the default term is the declared treatment, never the first variable (F5)", {
  cc <- cohort_cc()
  # first variable is age, not the treatment: no silent default
  fit <- mi_model(cc, event ~ age + treated, family = "logistic")
  expect_true(is.na(fit$treatment))
  expect_error(mi_evalue(fit), "no stored treatment")
  expect_identical(mi_evalue(fit, term = "treated")$term, "treated")
  expect_error(tbl_cox_compare(fit), "include")
  # the treatment declared in mi_impute() is used wherever it is in the formula
  imp <- cohort_imp()
  expect_identical(attr(imp, "mi_plan")$roles$treatment, "treated")
  fit2 <- mi_cox(imp, survival::Surv(time, event) ~ age + treated)
  expect_identical(fit2$treatment, "treated")
  expect_identical(mi_evalue(fit2)$term, "treated")
  # a declared treatment that is not in the formula is not used
  fit3 <- mi_cox(imp, survival::Surv(time, event) ~ age)
  expect_true(is.na(fit3$treatment))
  # after weighting the treatment is that of mi_weight()
  w <- mi_weight(cc, treated ~ age + sex + diabetes + stage)
  expect_identical(mi_cox(w, survival::Surv(time, event) ~ treated)$treatment, "treated")
})

test_that("mi_sensitivity() needs term without a declared treatment (F5)", {
  imp <- cohort_imp()
  plain <- mice::mice(imp$data[c("age", "bmi", "treated", "egfr")], m = 2, maxit = 1,
                      printFlag = FALSE, seed = 1)
  expect_error(mi_sensitivity(plain, "bmi", delta = 1, formula = treated ~ bmi + age,
                              family = "logistic"), "Give `term`")
})

test_that("E-values for risk differences convert with the reference risk", {
  e <- mi_evalue(-0.08, -0.14, -0.02, type = "RD", p0 = 0.27)
  expect_equal(e$rr, (0.27 - 0.08) / 0.27)
  skip_if_not_installed("EValue")
  ref <- EValue::evalues.RR((0.27 - 0.08) / 0.27, (0.27 - 0.14) / 0.27, (0.27 - 0.02) / 0.27)
  expect_equal(e$evalue_estimate, unname(ref["E-values", "point"]))
  expect_equal(e$evalue_ci, unname(ref["E-values", "upper"]))
  expect_equal(mi_evalue(0.05, -0.01, 0.1, type = "RD", p0 = 0.2)$evalue_ci, 1)
  # the point E-value equals EValue::evalues.RD() on a 2 x 2 table; its
  # interval differs, because here the reference risk is treated as known
  n11 <- 90; n10 <- 110; n01 <- 60; n00 <- 140
  p1 <- n11 / (n11 + n10)
  p0 <- n01 / (n01 + n00)
  rd <- EValue::evalues.RD(n11, n10, n01, n00)
  expect_equal(mi_evalue(p1 - p0, type = "RD", p0 = p0)$evalue_estimate, rd$est.Evalue,
               tolerance = 1e-6)
  expect_error(mi_evalue(-0.08, type = "RD"), "p0")
  expect_error(mi_evalue(-0.3, type = "RD", p0 = 0.2), "between 0 and 1")
})

test_that("E-values for mean differences match EValue::evalues.MD", {
  skip_if_not_installed("EValue")
  e <- mi_evalue(0.5, 0.5 - 1.96 * 0.2, 0.5 + 1.96 * 0.2, type = "MD", sd = 1)
  ref <- EValue::evalues.MD(0.5, 0.2)
  expect_equal(e$evalue_estimate, unname(ref["E-values", "point"]))
  # EValue rounds 0.91 * 1.96 to 1.78
  expect_equal(e$evalue_ci, unname(ref["E-values", "lower"]), tolerance = 5e-3)
  # unstandardized: the SD rescales
  e2 <- mi_evalue(1, 1 - 1.96 * 0.4, 1 + 1.96 * 0.4, type = "MD", sd = 2)
  expect_equal(e2$evalue_estimate, e$evalue_estimate)
  expect_error(mi_evalue(1, type = "MD"), "sd")
})

test_that("E-values for survival contrasts and RMST differences", {
  cc <- cohort_cc()
  w <- mi_weight(cc, treated ~ age + sex + diabetes + stage)
  sc <- mi_surv_contrast(w, survival::Surv(time, event) ~ treated, times = c(1, 3))
  e <- mi_evalue(sc)
  expect_equal(nrow(e), 2)
  km <- mi_km(w, survival::Surv(time, event) ~ treated)
  p0 <- 1 - summary(km$fits[[1]], times = 3)$surv[1]
  rd <- -sc$estimate[2]
  expect_equal(e$rr[2], (p0 + rd) / p0, tolerance = 1e-8)
  expect_equal(e$type, c("RD", "RD"))
  # a non-null survival difference is read as minus that risk difference
  et <- mi_evalue(sc, true = 0.02)
  e_true <- (p0 - 0.02) / p0
  expect_equal(et$evalue_estimate[2], {
    r <- e$rr[2] / e_true
    if (r < 1) r <- 1 / r
    r + sqrt(r * (r - 1))
  })
  sub <- e[, c("term", "rr")]
  expect_output(print(sub), "rr")
  r <- suppressMessages(mi_rmst(w, survival::Surv(time, event) ~ treated, tau = 3))
  er <- mi_evalue(r)
  sds <- attr(r, "sd")
  expect_length(sds, 2)
  # the SD is that of min(T, tau) in each group
  d <- causal_data(w, 1)
  f0 <- survival::survfit(survival::Surv(time, event) ~ 1, data = d[d$treated == 0, ],
                          weights = weights)
  expect_equal(unname(sds[1]), unname(restricted_sd(f0, 3)), tolerance = 1e-8)
  k <- grep(" vs ", r$term)
  expect_equal(er$rr, exp(0.91 * r$estimate[k] / sqrt(mean(sds^2))))
  expect_message(utils::capture.output(print(er)), "mean difference")
  cif <- add_status(cc)
  sr <- mi_surv_contrast(cif, survival::Surv(time, status) ~ treated, times = 3,
                         type = "cif", cause = "relapse", measure = "ratio")
  expect_equal(mi_evalue(sr)$type, "RR")
  expect_error(mi_evalue(mi_surv_contrast(cc, survival::Surv(time, event) ~ treated,
                                          times = 3, measure = "ratio")), "difference")
})
