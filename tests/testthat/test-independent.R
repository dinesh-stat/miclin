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

test_that("mi_gcomp agrees with stdReg2::standardize_glm", {
  skip_if_not_installed("stdReg2")
  cc <- cohort_cc()
  cc$y <- cc$event
  g <- mi_gcomp(cc, y ~ treated + age + sex + stage, treatment = "treated")
  s <- stdReg2::standardize_glm(y ~ treated + age + sex + stage, data = cc,
                                values = list(treated = c(0, 1)), family = "binomial",
                                contrasts = "difference", reference = 0)
  tab <- s$res_contrast[[1]]$est_table
  expect_equal(g$estimate[g$term == "mean_treated"], tab$Estimate[tab$treated == 1], tolerance = 1e-6)
  expect_equal(g$estimate[g$term == "mean_control"], tab$Estimate[tab$treated == 0], tolerance = 1e-6)
  dif <- s$res_contrast[[2]]$est_table
  expect_equal(g$estimate[g$term == "difference"], dif$Estimate[dif$treated == 1], tolerance = 1e-6)
  # stdReg2's sandwich has a small-sample factor; the influence-function SEs
  # agree to within a few percent
  expect_equal(g$std.error[g$term == "difference"], dif$Std.Error[dif$treated == 1],
               tolerance = 0.03)
})

test_that("mi_aipw agrees with the AIPW package (glm nuisance models, no cross-fitting)", {
  skip_on_cran()
  skip_if_not_installed("AIPW")
  skip_if_not_installed("SuperLearner")
  withr::local_package("SuperLearner")
  cc <- cohort_cc()
  cc$y <- cc$event
  W <- as.data.frame(stats::model.matrix(~ age + sex + stage, cc)[, -1])
  o <- withr::with_seed(1, {
    o <- AIPW::AIPW$new(Y = cc$y, A = cc$treated, W = W, Q.SL.library = "SL.glm",
                        g.SL.library = "SL.glm", k_split = 1, verbose = FALSE)
    o$fit()
    o$summary(g.bound = 1e-6)
    o
  })
  res <- o$result
  a <- mi_aipw(cc, y ~ treated + age + sex + stage, ps_formula = treated ~ age + sex + stage,
               trim_ps = 0)
  expect_equal(a$estimate[a$term == "mean_treated"], res["Risk of Exposure", "Estimate"],
               tolerance = 1e-6)
  expect_equal(a$estimate[a$term == "mean_control"], res["Risk of Control", "Estimate"],
               tolerance = 1e-6)
  expect_equal(a$estimate[a$term == "difference"], res["Risk Difference", "Estimate"],
               tolerance = 1e-6)
  # variance of the influence function with n rather than n - 1
  expect_equal(a$std.error[a$term == "difference"], res["Risk Difference", "SE"],
               tolerance = 0.005)
})
