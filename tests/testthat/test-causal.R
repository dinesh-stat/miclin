test_that("mi_weight on a data frame returns a classed weightit object", {
  cc <- cohort_cc()
  w <- mi_weight(cc, ps_formula())
  expect_s3_class(w, "weightit")
  expect_s3_class(w, "mi_causal")
  info <- attr(w, "mi_causal_info")
  expect_identical(info$estimand, "ATE")
  expect_true(info$stabilize)
  expect_identical(info$treatment, "treated")
})

test_that("mi_weight checks the treatment and estimand", {
  cc <- cohort_cc()
  bad <- cc
  bad$treated[1] <- NA
  expect_error(mi_weight(bad, ps_formula()), "missing")
  bad <- cc
  bad$treated <- stats::rnorm(nrow(bad))
  expect_error(mi_weight(bad, ps_formula()), "binary|two")
  bad$treated <- sample(1:3, nrow(bad), replace = TRUE)
  expect_error(mi_match(bad, ps_formula()), "binary")
  expect_error(mi_weight(cc, ps_formula(), estimand = "XYZ"), "estimand")
  expect_error(mi_weight(cc, ps_formula(), estimand = "ATT", stabilize = TRUE),
               "only available")
  expect_error(mi_weight(1:3, ps_formula()), "data frame")
  expect_error(mi_match(1:3, ps_formula()), "data frame")
})

test_that("restrict sets weights to 0 outside the bounds", {
  cc <- cohort_cc()
  w <- mi_weight(cc, ps_formula(), restrict = c(0.2, 0.8))
  out <- w$ps < 0.2 | w$ps > 0.8
  expect_true(any(out))
  expect_true(all(w$weights[out] == 0))
  expect_true(all(w$weights[!out] > 0))
  a <- crump_alpha(w$ps)
  expect_true(a >= 0 && a < 0.5)
  expect_error(crump_alpha(c(0, 0.5)), "strictly")
})

test_that("matching on a data frame keeps matched rows and subclasses", {
  cc <- cohort_cc()
  mm <- mi_match(cc, ps_formula(), caliper = 0.2)
  expect_s3_class(mm, "matchit")
  d <- causal_data(mm, 1)
  expect_true(all(d$weights > 0))
  expect_true("subclass" %in% names(d))
  e <- mi_ess(mm)
  expect_true(all(e$ess <= e$n))
})

test_that("a `.` in the propensity score formula is refused", {
  cc <- cohort_cc()[, c("treated", "age", "time", "event")]
  expect_error(mi_weight(cc, treated ~ .), "not allowed")
  expect_error(mi_match(cc, treated ~ .), "not allowed")
  expect_error(mi_weight(cohort_imp(), treated ~ .), "not allowed")
})

test_that("matching keeps every treated patient by default and reports a caliper loss", {
  cc <- cohort_cc()
  mm <- mi_match(cc, ps_formula())
  expect_null(attr(mm, "mi_causal_info")$caliper)
  expect_equal(target_dropped(mm), 0)
  expect_identical(estimand_label(mm), "ATT")
  mc <- mi_match(cc, ps_formula(), caliper = 0.01)
  k <- target_dropped(mc)
  expect_gt(k, 0)
  expect_match(estimand_label(mc), "ATT in the matched treated")
  fit <- mi_cox(mc, survival::Surv(time, event) ~ treated)
  expect_match(pooled_note(fit), "without a match within the caliper")
  expect_match(mi_report(mc), "no match within the caliper")
})

test_that("restricted weighting is labelled a partial ATE with its bounds", {
  cc <- cohort_cc()
  w <- mi_weight(cc, ps_formula(), restrict = c(0.3, 0.7))
  rs <- restrict_summary(w)
  expect_equal(c(rs$lo, rs$hi), c(0.3, 0.7))
  expect_equal(rs$n_excluded, sum(w$ps < 0.3 | w$ps > 0.7))
  expect_match(estimand_label(w), "partial ATE")
  fit <- mi_cox(w, survival::Surv(time, event) ~ treated)
  expect_equal(fit$fit$n, sum(w$weights > 0))
  expect_match(pooled_note(fit), "partial ATE")
  expect_match(mi_report(w), "partial average treatment effect")
  # Restriction survives trimming.
  wt <- mi_weight(cc, ps_formula(), restrict = c(0.3, 0.7), trim = 0.99)
  expect_false(is.null(restrict_summary(wt)))
  km <- mi_km(w, survival::Surv(time, event) ~ treated)
  expect_s3_class(km, "mi_curve")
})

test_that("imputed matching works through mi_model and mi_ess", {
  mi <- mi_match(cohort_imp(), ps_formula())
  e <- mi_ess(mi)
  expect_true("mean" %in% e$imputation)
  expect_true(all(e$ess <= e$n + 1e-8))
  fit <- mi_cox(mi, survival::Surv(time, event) ~ treated)
  expect_s3_class(fit, "mi_pooled")
  expect_identical(fit$design, "matching")
  expect_match(fit$variance, "matched sets")
})

test_that("ATO weighting runs end to end", {
  wo <- mi_weight(cohort_imp(), ps_formula(), estimand = "ATO")
  fit <- mi_cox(wo, survival::Surv(time, event) ~ treated)
  expect_match(pooled_note(fit), "ATO")
  km <- mi_km(wo, survival::Surv(time, event) ~ treated)
  expect_s3_class(tbl_km(km, times = 3), "tbl_curve")
})

test_that("the treated arm is explicit for factor, character and logical treatments", {
  cc <- cohort_cc()
  f <- treated ~ age + sex + diabetes + stage
  ref <- mi_weight(cc, f)
  # Factor with the treated level first: level order must not decide.
  cc$arm <- factor(ifelse(cc$treated == 1, "Active", "Usual"),
                   levels = c("Active", "Usual"))
  fa <- arm ~ age + sex + diabetes + stage
  expect_error(mi_weight(cc, fa), "treated_level")
  expect_message(w <- mi_weight(cc, fa, treated_level = "Active"),
                 "Treated arm")
  expect_equal(w$weights, ref$weights)
  info <- attr(w, "mi_causal_info")
  expect_identical(info$treated, "Active")
  expect_identical(info$control, "Usual")
  expect_identical(sort(unique(info$data$arm)), 0:1)
  expect_match(mi_report(w), "The treated arm was arm = Active")
  # Character and logical treatments.
  cc$arm_chr <- as.character(cc$arm)
  w2 <- suppressMessages(mi_weight(cc, arm_chr ~ age + sex + diabetes + stage,
                                   treated_level = "Active"))
  expect_equal(w2$weights, ref$weights)
  cc$arm_lgl <- cc$treated == 1
  w3 <- suppressMessages(mi_weight(cc, arm_lgl ~ age + sex + diabetes + stage))
  expect_equal(w3$weights, ref$weights)
  # 0/1 coded with 0 as treated flips the arms.
  w4 <- suppressMessages(mi_weight(cc, f, treated_level = 0, estimand = "ATT"))
  w5 <- mi_weight(cc, f, estimand = "ATC")
  expect_equal(w4$weights, w5$weights)
  # Other numeric codings need treated_level.
  cc$arm12 <- cc$treated + 1
  expect_error(mi_weight(cc, arm12 ~ age + sex), "treated_level")
  expect_error(mi_weight(cc, fa, treated_level = "Placebo"), "must be one of")
  # Matching uses the same coding.
  m1 <- suppressMessages(mi_match(cc, fa, treated_level = "Active"))
  m0 <- mi_match(cc, f)
  expect_equal(m1$weights, m0$weights)
  expect_identical(attr(m1, "mi_causal_info")$treated, "Active")
  # ps_recommend passes it on.
  rec <- suppressMessages(ps_recommend(cc, fa, methods = "glm", treated_level = "Active"))
  expect_s3_class(rec, "ps_recommendation")
  expect_error(ps_recommend(cc, fa, methods = "glm"), "treated_level")
})

test_that("treated_level works on imputed data", {
  imp <- cohort_imp()
  imp2 <- imp
  imp2$data$arm <- factor(ifelse(imp2$data$treated == 1, "Yes", "No"),
                          levels = c("Yes", "No"))
  imp2$method <- c(imp2$method, arm = "")
  imp2$where <- cbind(imp2$where, arm = FALSE)
  imp2$imp$arm <- imp2$imp$treated
  imp2$nmis <- c(imp2$nmis, arm = 0L)
  f <- arm ~ age + sex + bmi + diabetes + stage + smoking + egfr + crp
  expect_error(mi_weight(imp2, f), "treated_level")
  w <- suppressMessages(mi_weight(imp2, f, treated_level = "Yes"))
  ref <- cohort_wimp()
  for (i in 1:2) expect_equal(w$models[[i]]$weights, ref$models[[i]]$weights)
  expect_identical(attr(w, "mi_causal_info")$treated, "Yes")
  fit <- mi_cox(w, survival::Surv(time, event) ~ arm)
  expect_identical(tidy(fit)$term, "arm")
  expect_identical(mi_evalue(fit)$term, "arm")
})
