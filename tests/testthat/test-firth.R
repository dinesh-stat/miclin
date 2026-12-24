firth_data <- function(seed = 2, n = 80) {
  set.seed(seed)
  d <- data.frame(a = factor(stats::rbinom(n, 1, 0.3)), x = stats::rnorm(n))
  t_ev <- stats::rexp(n, 0.2 * exp(1.5 * (d$a == "1") + 0.5 * d$x))
  d$time <- pmin(t_ev, 3)
  d$event <- as.integer(t_ev <= 3)
  d$event[d$a == "0"] <- 0L
  d
}
cox_f <- function() survival::Surv(time, event) ~ a + x

test_that("Firth's Cox model equals coxphf and stays finite", {
  skip_if_not_installed("coxphf")
  d <- firth_data()
  f <- mi_cox(d, cox_f(), firth = TRUE, ties = "breslow")
  ref <- coxphf::coxphf(cox_f(), data = d)
  expect_equal(unname(stats::coef(f$fit)), unname(stats::coef(ref)), tolerance = 1e-5)
  expect_equal(unname(sqrt(diag(stats::vcov(f$fit)))), unname(sqrt(diag(ref$var))),
               tolerance = 1e-4)
  expect_true(f$firth)
  expect_true(all(is.finite(tidy(f)$estimate)))
  expect_message(utils::capture.output(print(f)), "Firth")
  # a second data set with events in both groups
  d2 <- firth_data(seed = 5, n = 60)
  d2$event[d2$a == "0"][1:2] <- 1L
  f2 <- mi_cox(d2, cox_f(), firth = TRUE, ties = "breslow")
  r2 <- coxphf::coxphf(cox_f(), data = d2)
  expect_equal(unname(stats::coef(f2$fit)), unname(stats::coef(r2)), tolerance = 1e-5)
})

test_that("case weights equal replicated rows", {
  skip_if_not_installed("coxphf")
  d <- firth_data()
  set.seed(1)
  d$w <- sample(1:3, nrow(d), replace = TRUE)
  f <- mi_cox(d, cox_f(), firth = TRUE, ties = "breslow", weights = "w", robust = FALSE)
  rep_d <- d[rep(seq_len(nrow(d)), d$w), ]
  ref <- coxphf::coxphf(cox_f(), data = rep_d)
  expect_equal(unname(stats::coef(f$fit)), unname(stats::coef(ref)), tolerance = 1e-5)
})

test_that("sparse events suggest Firth, and auto switches to it", {
  d <- firth_data()
  expect_message(suppressWarnings(mi_cox(d, cox_f())), class = "miclin_suggest_firth")
  expect_message(f <- mi_cox(d, cox_f(), firth = "auto"), "Firth")
  expect_true(f$firth)
  # plenty of events: auto keeps the ordinary model
  cc <- cohort_cc()
  g <- mi_cox(cc, survival::Surv(time, event) ~ treated + sex, firth = "auto")
  expect_false(g$firth)
  ref <- survival::coxph(survival::Surv(time, event) ~ treated + sex, data = cc)
  expect_equal(unname(stats::coef(g$fit)), unname(stats::coef(ref)))
})

test_that("Firth fits are pooled over imputations and work with weighting", {
  imp <- cohort_imp()
  f <- mi_cox(imp, survival::Surv(time, event) ~ treated + age, firth = TRUE)
  expect_s3_class(f, "mi_pooled")
  plain <- mi_cox(imp, survival::Surv(time, event) ~ treated + age)
  # with many events the penalty barely moves the estimates
  expect_equal(tidy(f)$estimate, tidy(plain)$estimate, tolerance = 0.02)
  w <- mi_weight(cohort_cc(), treated ~ age + sex + stage)
  fw <- mi_cox(w, survival::Surv(time, event) ~ treated, firth = TRUE)
  expect_true(grepl("robust", fw$variance))
  expect_true(is.finite(tidy(fw)$std.error))
})

test_that("bad firth input is refused", {
  d <- firth_data()
  expect_error(mi_cox(d, cox_f(), firth = "yes"), "firth")
  expect_error(mi_model(d, event ~ a, family = "logistic", firth = TRUE), "Cox models only")
})
