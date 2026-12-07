# Checks against independent implementations in other packages. Each test
# is skipped when its package is not installed.

test_that("mi_cif agrees with cmprsk::cuminc", {
  skip_if_not_installed("cmprsk")
  cc <- add_status(cohort_cc())
  ci <- mi_cif(cc, survival::Surv(time, status) ~ treated, cause = "relapse")
  ref <- cmprsk::cuminc(cc$time, as.integer(cc$status) - 1L, group = cc$treated,
                        cencode = 0)
  times <- c(1, 3, 5)
  tp <- cmprsk::timepoints(ref, times)
  est <- curve_at_times(ci, times)
  strata <- unique(est$strata)
  for (k in 1:2) {
    # cuminc names curves "<group> <cause code>"; relapse is code 1.
    g <- c("0", "1")[k]
    expect_equal(est$estimate[est$strata == strata[k]], unname(tp$est[paste(g, 1), ]),
                 tolerance = 1e-8, info = g)
  }
})

test_that("mi_finegray agrees with cmprsk::crr", {
  skip_if_not_installed("cmprsk")
  cc <- add_status(cohort_cc())
  fit <- mi_finegray(cc, survival::Surv(time, status) ~ treated + age,
                     cause = "relapse", ties = "breslow")
  ref <- cmprsk::crr(cc$time, as.integer(cc$status) - 1L,
                     cov1 = as.matrix(cc[, c("treated", "age")]),
                     failcode = 1, cencode = 0)
  td <- tidy(fit, exponentiate = FALSE)
  expect_equal(td$estimate, unname(ref$coef), tolerance = 1e-4)
  expect_equal(td$std.error, unname(sqrt(diag(ref$var))), tolerance = 1e-2)
})

test_that("mi_evalue agrees with EValue", {
  skip_if_not_installed("EValue")
  e <- mi_evalue(0.70, 0.55, 0.89, type = "HR")
  ref <- EValue::evalues.HR(0.70, 0.55, 0.89, rare = FALSE)
  expect_equal(e$evalue_estimate, unname(ref["E-values", "point"]), tolerance = 1e-6)
  expect_equal(e$evalue_ci, unname(ref["E-values", "upper"]), tolerance = 1e-6)
  e2 <- mi_evalue(3.9, 1.8, 8.7, type = "RR")
  ref2 <- EValue::evalues.RR(3.9, 1.8, 8.7)
  expect_equal(e2$evalue_estimate, unname(ref2["E-values", "point"]), tolerance = 1e-6)
  expect_equal(e2$evalue_ci, unname(ref2["E-values", "lower"]), tolerance = 1e-6)
  e3 <- mi_evalue(2.5, 1.5, 4, type = "OR")
  ref3 <- EValue::evalues.OR(2.5, 1.5, 4, rare = FALSE)
  expect_equal(e3$evalue_estimate, unname(ref3["E-values", "point"]), tolerance = 1e-6)
})

test_that("mi_rmst agrees with survRM2", {
  skip_if_not_installed("survRM2")
  cc <- cohort_cc()
  r <- mi_rmst(cc, surv_f(), tau = 4)
  ref <- survRM2::rmst2(cc$time, cc$event, cc$treated, tau = 4)
  expect_equal(r$estimate[1], unname(ref$RMST.arm0$rmst["Est."]), tolerance = 1e-6)
  expect_equal(r$estimate[2], unname(ref$RMST.arm1$rmst["Est."]), tolerance = 1e-6)
  expect_equal(r$estimate[3], unname(ref$unadjusted.result[1, "Est."]), tolerance = 1e-6)
  # survRM2 uses the Greenwood-type variance without the n/(n-1) factor
  # of survfit(); the two agree closely.
  expect_equal(r$std.error[1], unname(ref$RMST.arm0$rmst["se"]), tolerance = 1e-2)
})
