surv_f <- function() survival::Surv(time, event) ~ treated

test_that("pooled mi_cox equals a hand-written loop with mice::pool", {
  wi <- cohort_wimp()
  fit <- mi_cox(wi, surv_f())
  expect_s3_class(fit, "mi_pooled")
  hand <- lapply(1:2, function(i) {
    d <- MatchThem::complete(wi, i)
    survival::coxph(survival::Surv(time, event) ~ treated, data = d,
                    weights = weights, robust = TRUE)
  })
  ref <- mice::pool(mice::as.mira(hand))$pooled
  got <- fit$pooled$pooled
  expect_equal(got$estimate, ref$estimate, tolerance = 1e-8)
  expect_equal(got$ubar, ref$ubar, tolerance = 1e-8)
  expect_equal(got$b, ref$b, tolerance = 1e-8)
  expect_equal(got$df, ref$df, tolerance = 1e-8)
  # The weighted fit uses the robust variance.
  f1 <- fit$fits$analyses[[1]]
  expect_false(is.null(f1$naive.var))
  expect_match(fit$variance, "robust")
})

test_that("single-data mi_cox equals coxph", {
  cc <- cohort_cc()
  fit <- mi_cox(cc, survival::Surv(time, event) ~ treated + age)
  expect_s3_class(fit, "mi_single")
  ref <- survival::coxph(survival::Surv(time, event) ~ treated + age, data = cc)
  expect_equal(unname(stats::coef(fit$fit)), unname(stats::coef(ref)), tolerance = 1e-8)
  expect_equal(unname(stats::vcov(fit$fit)), unname(stats::vcov(ref)), tolerance = 1e-8)
  expect_identical(fit$design, "none")
  expect_match(fit$variance, "model-based")
  s <- summary(fit)
  expect_equal(s$HR, unname(exp(stats::coef(ref))), tolerance = 1e-8)
  expect_output(suppressMessages(print(fit)), "HR")
})

test_that("matched Cox models cluster on the matched sets", {
  cc <- cohort_cc()
  mm <- mi_match(cc, ps_formula(), caliper = 0.2)
  fit <- mi_cox(mm, surv_f())
  expect_identical(fit$design, "matching")
  expect_match(fit$variance, "matched sets")
  d <- MatchIt::match_data(mm)
  ref <- survival::coxph(surv_f(), data = d, weights = weights,
                         cluster = subclass, robust = TRUE)
  expect_equal(unname(stats::vcov(fit$fit)), unname(stats::vcov(ref)), tolerance = 1e-8)
  expect_false(is.null(fit$fit$naive.var))
})

test_that("a plain mids object gives a crude pooled model", {
  imp <- as_plain_mids(cohort_imp())
  expect_identical(class(imp), "mids")
  fit <- mi_cox(imp, surv_f())
  expect_s3_class(fit, "mi_pooled")
  expect_identical(fit$design, "none")
  expect_equal(fit$m, 2)
  expect_message(utils::capture.output(print(fit)), "imputations")
})

test_that("mi_model checks its arguments", {
  cc <- cohort_cc()
  expect_error(mi_cox(1:3, surv_f()), "data frame")
  expect_error(mi_cox(cc, ~ treated), "two-sided")
  expect_error(mi_finegray(cc, surv_f()), "cause")
  w <- mi_weight(cc, ps_formula())
  expect_error(mi_cox(w, surv_f(), weights = "age"), "cannot be combined")
  expect_error(mi_cox(cc, surv_f(), robust = NA), "robust")
})

test_that("Fine-Gray equals survival::finegray + coxph", {
  cc <- add_status(cohort_cc())
  fit <- mi_finegray(cc, survival::Surv(time, status) ~ treated + age,
                     cause = "relapse")
  cc$.id <- seq_len(nrow(cc))
  fg <- survival::finegray(survival::Surv(time, status) ~ ., data = cc,
                           etype = "relapse", id = .id)
  ref <- survival::coxph(survival::Surv(fgstart, fgstop, fgstatus) ~ treated + age,
                         data = fg, weights = fgwt, cluster = .id)
  expect_equal(unname(stats::coef(fit$fit)), unname(stats::coef(ref)), tolerance = 1e-8)
  expect_equal(unname(stats::vcov(fit$fit)), unname(stats::vcov(ref)), tolerance = 1e-8)
  tb <- gtsummary::tbl_regression(fit)
  expect_match(tb$table_styling$header$label[tb$table_styling$header$column == "estimate"],
               "SHR")
  expect_error(mi_finegray(cohort_cc(), survival::Surv(time, event) ~ treated,
                           cause = "1"), "factor")
  expect_error(mi_finegray(cc, survival::Surv(time, status) ~ treated,
                           cause = "nope"), "cause")
})

test_that("glm families match glm and svyglm", {
  cc <- cohort_cc()
  fit <- mi_model(cc, event ~ treated + age, family = "logistic")
  ref <- stats::glm(event ~ treated + age, family = stats::binomial(), data = cc)
  expect_equal(unname(stats::coef(fit$fit)), unname(stats::coef(ref)), tolerance = 1e-8)
  expect_named(summary(fit), c("term", "OR", "conf.low", "conf.high", "p.value"))

  lin <- mi_model(cc, age ~ treated, family = "linear")
  expect_equal(unname(stats::coef(lin$fit)),
               unname(stats::coef(stats::lm(age ~ treated, data = cc))),
               tolerance = 1e-8)
  pois <- mi_model(cc, event ~ treated, family = "poisson")
  expect_identical(names(summary(pois))[2], "RR")

  skip_if_not_installed("survey")
  wi <- cohort_wimp()
  pl <- mi_model(wi, event ~ treated, family = "logistic")
  expect_s3_class(pl, "mi_pooled")
  expect_s3_class(pl$fits$analyses[[1]], "svyglm")
})

test_that("tbl_regression methods give classed tables with a source note", {
  wi <- cohort_wimp()
  fit <- mi_cox(wi, surv_f())
  tb <- gtsummary::tbl_regression(fit, show_fmi = TRUE)
  expect_s3_class(tb, "tbl_regression")
  expect_true(all(c("fmi", "lambda") %in% names(tb$table_body)))
  note <- tb$table_styling$source_note$source_note
  expect_match(note, "pooled over m = 2 imputations")
  expect_match(note, "weighting within imputations \\(ATE\\)")
  expect_snapshot(gtsummary::as_kable(tb))

  cc <- cohort_cc()
  ts <- gtsummary::tbl_regression(mi_cox(cc, surv_f()))
  expect_s3_class(ts, "tbl_regression")
  expect_match(ts$table_styling$source_note$source_note, "complete data")
})

test_that("tbl_cox_compare stacks the treatment rows with labels", {
  imp <- cohort_imp()
  crude <- mi_cox(imp, surv_f())
  iptw <- mi_cox(cohort_wimp(), surv_f())
  tb <- tbl_cox_compare(Crude = crude, `IPTW (ATE)` = iptw)
  expect_s3_class(tb, "tbl_stack")
  expect_identical(unique(tb$table_body$groupname_col), c("Crude", "IPTW (ATE)"))
  expect_true(all(tb$table_body$variable == "treated"))
  tb2 <- tbl_cox_compare(crude, iptw, labels = c("A", "B"))
  expect_identical(unique(tb2$table_body$groupname_col), c("A", "B"))
  expect_error(tbl_cox_compare(crude, 1), "mi_cox")
})
