gs_cc <- function() {
  cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
  rownames(cc) <- NULL
  cc
}
gs_f <- function() survival::Surv(time, event) ~ treated + age + sex + stage

test_that("g-computation curves equal hand standardization of the Cox model", {
  cc <- gs_cc()
  g <- mi_gcomp_surv(cc, gs_f(), treatment = "treated", times = c(1, 3), tau = 3)
  expect_s3_class(g, "mi_surv_effect")
  fit <- survival::coxph(gs_f(), data = cc, ties = "breslow", model = TRUE)
  sf <- function(d, lv) {
    nd <- d
    nd$treated <- lv
    survival::survfit(fit, newdata = nd)
  }
  s1 <- sf(cc, 1)
  s0 <- sf(cc, 0)
  at <- function(s, t) mean(summary(s, times = t)$surv)
  est <- g$estimates
  get <- function(term, t) est$estimate[est$term == term & est$time == t]
  expect_equal(get("surv_treated", 1), at(s1, 1), tolerance = 1e-8)
  expect_equal(get("surv_control", 3), at(s0, 3), tolerance = 1e-8)
  expect_equal(get("risk_difference", 3), at(s0, 3) - at(s1, 3), tolerance = 1e-8)
  expect_equal(get("risk_ratio", 3), (1 - at(s1, 3)) / (1 - at(s0, 3)), tolerance = 1e-8)
  # RMST of the averaged step curve
  rm_hand <- function(s, tau) {
    k <- s$time <= tau
    sum(diff(c(0, s$time[k], tau)) * c(1, rowMeans(s$surv)[k]))
  }
  expect_equal(g$rmst$estimate, c(rm_hand(s1, 3), rm_hand(s0, 3),
                                  rm_hand(s1, 3) - rm_hand(s0, 3)), tolerance = 1e-8)
  # ATT: averaged over the treated
  gt <- mi_gcomp_surv(cc, gs_f(), treatment = "treated", times = 2, estimand = "ATT")
  tr <- cc[cc$treated == 1, ]
  expect_equal(gt$estimates$estimate[1:2], c(at(sf(tr, 1), 2), at(sf(tr, 0), 2)),
               tolerance = 1e-8)
  expect_s3_class(tidy(g), "tbl_df")
  expect_message(utils::capture.output(print(g)), "G-computation")
  expect_true(all(c("time", "arm", "estimate") %in% names(g$curves)))
})

test_that("without covariates both estimators give exp(-Nelson-Aalen) by arm", {
  cc <- gs_cc()
  na <- function(lv, t) {
    s <- survival::survfit(survival::Surv(time, event) ~ 1, data = cc[cc$treated == lv, ],
                           ctype = 1)
    exp(-summary(s, times = t)$cumhaz)
  }
  ref <- c(na(1, 1), na(1, 3), na(0, 1), na(0, 3))
  g <- mi_gcomp_surv(cc, survival::Surv(time, event) ~ treated, treatment = "treated",
                     times = c(1, 3), outcome_model = "by_arm")
  expect_equal(g$estimates$estimate[1:4], ref, tolerance = 1e-8)
  # AIPW with a constant propensity score and Kaplan-Meier censoring by arm:
  # the augmentation sums to zero
  a <- mi_aipw_surv(cc, survival::Surv(time, event) ~ treated, ps_formula = treated ~ 1,
                    times = c(1, 3), outcome_model = "by_arm")
  expect_equal(a$estimates$estimate[1:4], ref, tolerance = 1e-8)
})

test_that("influence-function SEs agree with the bootstrap", {
  skip_on_cran()
  cc <- gs_cc()
  ratio_ok <- function(x, y) all(x / y > 0.8 & x / y < 1.25)
  g <- mi_gcomp_surv(cc, gs_f(), treatment = "treated", times = c(1, 3), tau = 3)
  gb <- mi_gcomp_surv(cc, gs_f(), treatment = "treated", times = c(1, 3), tau = 3,
                      se = "bootstrap", R = 150, seed = 1)
  expect_true(ratio_ok(c(g$estimates$std.error, g$rmst$std.error),
                       c(gb$estimates$std.error, gb$rmst$std.error)))
  a <- mi_aipw_surv(cc, gs_f(), ps_formula = treated ~ age + sex + stage,
                    times = c(1, 3), tau = 3)
  ab <- mi_aipw_surv(cc, gs_f(), ps_formula = treated ~ age + sex + stage,
                     times = c(1, 3), tau = 3, se = "bootstrap", R = 150, seed = 1)
  expect_true(ratio_ok(c(a$estimates$std.error, a$rmst$std.error),
                       c(ab$estimates$std.error, ab$rmst$std.error)))
  # bootstrap leaves the session's random numbers alone
  set.seed(9)
  before <- .Random.seed
  invisible(mi_gcomp_surv(cc, gs_f(), treatment = "treated", times = 1, se = "bootstrap",
                          R = 5, seed = 1))
  expect_identical(.Random.seed, before)
})

test_that("AIPW is doubly robust and handles the ATT and a Cox censoring model", {
  set.seed(12)
  n <- 3000
  x <- stats::rnorm(n)
  trt <- stats::rbinom(n, 1, stats::plogis(0.8 * x))
  t_ev <- stats::rexp(n, 0.2 * exp(0.7 * x - 0.5 * trt))
  t_c <- stats::rexp(n, 0.05)
  d <- data.frame(x = x, trt = trt, time = pmin(t_ev, t_c, 6),
                  event = as.integer(t_ev <= pmin(t_c, 6)))
  truth <- function(a) mean(exp(-0.2 * exp(0.7 * x - 0.5 * a) * 3))
  # wrong outcome model (no x), right propensity score
  a <- mi_aipw_surv(d, survival::Surv(time, event) ~ trt, ps_formula = trt ~ x,
                    times = 3)
  expect_lt(abs(a$estimates$estimate[1] - truth(1)), 0.03)
  expect_lt(abs(a$estimates$estimate[2] - truth(0)), 0.03)
  g_wrong <- mi_gcomp_surv(d, survival::Surv(time, event) ~ trt, treatment = "trt",
                           times = 3)
  expect_gt(abs(g_wrong$estimates$estimate[2] - truth(0)), 0.03)
  # ATT and a Cox censoring model run and are close to the truth in the treated
  att_truth <- function(a) mean(exp(-0.2 * exp(0.7 * x[trt == 1] - 0.5 * a) * 3))
  at <- mi_aipw_surv(d, survival::Surv(time, event) ~ trt + x, ps_formula = trt ~ x,
                     times = 3, estimand = "ATT", censoring = "cox")
  expect_lt(abs(at$estimates$estimate[1] - att_truth(1)), 0.03)
  expect_lt(abs(at$estimates$estimate[2] - att_truth(0)), 0.03)
  expect_message(utils::capture.output(print(at)), "Cox")
})

test_that("imputed data are pooled and plots are drawn", {
  imp <- cohort_imp()
  g <- mi_gcomp_surv(imp, survival::Surv(time, event) ~ treated + age + bmi + stage,
                     treatment = "treated", times = 2, tau = 2)
  expect_identical(attr(g, "m"), imp$m)
  expect_true(all(is.finite(g$estimates$std.error)))
  expect_equal(nrow(attr(g, "per_imputation")), imp$m)
  expect_true(all(is.finite(g$estimates$df)))
  skip_if_not_installed("ggplot2")
  expect_s3_class(plot(g), "ggplot")
})

test_that("unsupported input is refused clearly", {
  cc <- gs_cc()
  expect_error(mi_gcomp_surv(cc, gs_f(), treatment = "treated", times = 50), "beyond")
  expect_error(mi_gcomp_surv(cc, gs_f(), treatment = "treated", times = 1, tau = 50),
               "beyond")
  expect_error(mi_gcomp_surv(cc, gs_f(), treatment = "treated", times = -1), "positive")
  expect_error(mi_gcomp_surv(cc, survival::Surv(time, event) ~ treated + strata(sex),
                             treatment = "treated", times = 1), "strata")
  expect_error(mi_gcomp_surv(cc, event ~ treated, treatment = "treated", times = 1), "Surv")
  expect_error(mi_gcomp_surv(cc, survival::Surv(time, event) ~ treated * age,
                             treatment = "treated", times = 1, outcome_model = "by_arm"),
               "interactions")
  cc$arm <- factor(sample(c("a", "b", "c"), nrow(cc), replace = TRUE))
  expect_error(mi_gcomp_surv(cc, survival::Surv(time, event) ~ arm + age, treatment = "arm",
                             treated_level = "a", times = 1), "binary")
  ne <- gs_cc()
  ne$event[ne$treated == 1] <- 0L
  expect_error(mi_gcomp_surv(ne, gs_f(), treatment = "treated", times = 1), "no events")
  w <- suppressMessages(mi_weight(gs_cc(), treated ~ age + sex))
  expect_error(mi_gcomp_surv(w, gs_f(), treatment = "treated", times = 1), "matched or weighted")
  expect_error(mi_aipw_surv(cc, gs_f(), ps_formula = ~ age, times = 1), "ps_formula")
})
