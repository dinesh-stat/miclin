# Tests added after the independent code review.

fg_status <- function() add_status(cohort_cc())

test_that("matched Fine-Gray uses one id per patient and clusters on the set", {
  cc <- fg_status()
  mm <- mi_match(cc, ps_formula(), caliper = 0.2)
  fit <- mi_finegray(mm, survival::Surv(time, status) ~ treated, cause = "relapse")
  d <- MatchIt::match_data(mm)
  d$.row <- seq_len(nrow(d))
  fg <- survival::finegray(survival::Surv(time, status) ~ ., data = d,
                           etype = "relapse", id = .row)
  fg$fgwt <- fg$fgwt * fg$weights
  ref <- survival::coxph(survival::Surv(fgstart, fgstop, fgstatus) ~ treated,
                         data = fg, weights = fgwt, cluster = subclass)
  expect_equal(unname(stats::coef(fit$fit)), unname(stats::coef(ref)), tolerance = 1e-8)
  expect_equal(unname(stats::vcov(fit$fit)), unname(stats::vcov(ref)), tolerance = 1e-8)
})

test_that("weighted Fine-Gray multiplies the censoring and treatment weights", {
  cc <- fg_status()
  w <- mi_weight(cc, ps_formula())
  fit <- mi_finegray(w, survival::Surv(time, status) ~ treated, cause = "relapse")
  cc$weights <- w$weights
  cc$.row <- seq_len(nrow(cc))
  fg <- survival::finegray(survival::Surv(time, status) ~ ., data = cc,
                           etype = "relapse", id = .row)
  fg$fgwt <- fg$fgwt * fg$weights
  ref <- survival::coxph(survival::Surv(fgstart, fgstop, fgstatus) ~ treated,
                         data = fg, weights = fgwt, cluster = .row)
  expect_equal(unname(stats::coef(fit$fit)), unname(stats::coef(ref)), tolerance = 1e-8)
  expect_equal(unname(stats::vcov(fit$fit)), unname(stats::vcov(ref)), tolerance = 1e-8)
  # Not the unweighted estimate.
  unw <- mi_finegray(cc, survival::Surv(time, status) ~ treated, cause = "relapse")
  expect_false(isTRUE(all.equal(stats::coef(fit$fit), stats::coef(unw$fit))))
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

test_that("ESS uses the matching weights with ratio and replacement", {
  cc <- cohort_cc()
  m2 <- mi_match(cc, ps_formula(), ratio = 2, replace = TRUE)
  e <- mi_ess(m2)
  d <- MatchIt::match_data(m2)
  kish <- tapply(d$weights, d$treated, function(v) sum(v)^2 / sum(v^2))
  expect_equal(e$ess, unname(as.numeric(kish)), tolerance = 1e-8)
  expect_equal(e$n_kept, as.numeric(table(d$treated)))
  fit <- mi_cox(m2, survival::Surv(time, event) ~ treated)
  expect_match(fit$variance, "clustered on patients")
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

test_that("ps_recommend measures ATT share against the treated group", {
  cc <- cohort_cc()
  rec <- ps_recommend(cc, ps_formula(), type = "matching", methods = "nearest",
                      estimand = "ATT")
  n_t <- sum(cc$treated == 1)
  expect_equal(rec$ess_share, min(rec$ess / (2 * n_t), 1), tolerance = 1e-8)
  expect_gt(rec$ess_share, 0.9)
})

test_that("IPCW weights match a hand calculation", {
  x <- data.frame(time = c(1, 2, 3, 3, 4, 5), event = c(1, 0, 1, 0, 0, 1))
  # Censoring Kaplan-Meier (survfit convention): censorings at 2 (5 at
  # risk), 3 (4 at risk) and 4 (2 at risk).
  g <- function(s) {
    out <- 1
    if (s >= 2) out <- out * (1 - 1 / 5)
    if (s >= 3) out <- out * (1 - 1 / 4)
    if (s >= 4) out <- out * (1 - 1 / 2)
    out
  }
  w <- ipcw_weights(x, "time", "event", times = 3)
  # Event at 1: 1/G(1-) = 1. Censored at 2: 0. Event at 3: 1/G(3-) = 1/0.8.
  # Censored at 3: 0. Followed beyond 3: 1/G(3).
  expect_equal(w, c(1, 0, 1 / g(2.999), 0, 1 / g(3), 1 / g(3)))
  expect_warning(ipcw_weights(x, "time", "event", ~ time, times = 3), "ignores")
})

test_that("Cox IPCW equals survfit predictions for each patient", {
  cc <- cohort_cc()
  w <- ipcw_weights(cc, "time", "event", ~ age + stage, times = 3, method = "cox")
  d <- cc
  d$cens <- 1L - d$event
  fit <- survival::coxph(survival::Surv(time, cens) ~ age + stage, data = d)
  for (i in c(which(cc$time > 3)[1], which(cc$time <= 3 & cc$event == 1)[1])) {
    sf <- survival::survfit(fit, newdata = d[i, ])
    s <- if (cc$time[i] > 3) 3 else cc$time[i]
    gi <- if (cc$time[i] > 3) {
      stats::stepfun(sf$time, c(1, sf$surv), right = FALSE)(s)
    } else {
      stats::stepfun(sf$time, c(1, sf$surv), right = TRUE)(s)
    }
    expect_equal(w[i], 1 / gi, tolerance = 1e-6)
  }
  expect_true(all(w[cc$time <= 3 & cc$event == 0] == 0))
})

test_that("curve tables use the requested confidence level", {
  km <- mi_km(cohort_cc(), survival::Surv(time, event) ~ treated, conf.level = 0.9)
  tb <- tbl_km(km, times = 3)
  hdr <- tb$table_styling$header$label
  expect_true(any(grepl("90% CI", hdr)))
  expect_false(any(grepl("95% CI", hdr)))
})

test_that("pooling a curve with a survival of 1 in some imputations keeps a CI", {
  r <- pool_cloglog(c(1, 0.98, 0.99), c(0, 0.01, 0.008), 0.95, stats::qnorm(0.975))
  expect_true(all(is.finite(r)))
  expect_true(r[2] <= r[1] && r[1] <= r[3])
  expect_true(r[2] >= 0 && r[3] <= 1)
  expect_equal(pool_cloglog(c(1, 1), c(0, 0), 0.95, 1.96), c(1, 1, 1))
})

test_that("summary of linear models uses t intervals like confint()", {
  cc <- cohort_cc()
  fit <- mi_model(cc, age ~ treated, family = "linear")
  s <- summary(fit)
  ci <- stats::confint(stats::lm(age ~ treated, data = cc))
  expect_equal(s$conf.low, unname(ci[, 1]), tolerance = 1e-8)
  expect_equal(s$conf.high, unname(ci[, 2]), tolerance = 1e-8)
})

test_that("add_p_mi tests a variable with three or more levels", {
  skip_if_not_installed("mitml")
  skip_on_cran()
  d <- make_toy()[, c("trt", "x_nom", "x_cont")]
  imp <- mice::mice(d, m = 2, maxit = 2, printFlag = FALSE, seed = 1)
  tb <- add_p_mi(tbl_summary_mi(imp, by = "trt", include = "x_nom"))
  p <- tb$table_body$p.value[tb$table_body$variable == "x_nom" &
                               tb$table_body$row_type == "label"]
  expect_true(is.finite(p) && p > 0 && p < 1)
})
