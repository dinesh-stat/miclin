gc_data <- function() {
  d <- cohort_cc()
  d$event3 <- as.integer(d$event == 1 & d$time <= 3)
  d
}

gc_imp <- function() {
  if (is.null(causal_cache$gc_imp)) {
    imp <- cohort_imp()
    ev3 <- as.integer(imp$data$event == 1 & imp$data$time <= 3)
    causal_cache$gc_imp <- mice::cbind(imp, data.frame(event3 = ev3))
  }
  causal_cache$gc_imp
}

f_out <- function() event3 ~ treated + age + sex + diabetes + stage
f_ps <- function() treated ~ age + sex + diabetes + stage

test_that("g-computation with a linear model equals the coefficient, with an HC0 SE", {
  d <- gc_data()
  d$y <- d$age / 10 + 2 * d$treated + stats::rnorm(nrow(d))
  f <- y ~ treated + bmi + diabetes + stage
  g <- mi_gcomp(d, f, treatment = "treated", family = "linear")
  fit <- stats::lm(f, data = d)
  diff <- g[g$term == "difference", ]
  expect_equal(diff$estimate, unname(stats::coef(fit)["treated"]))
  X <- stats::model.matrix(fit)
  bread <- solve(crossprod(X))
  hc0 <- bread %*% crossprod(X * stats::residuals(fit)) %*% bread
  expect_equal(diff$std.error, sqrt(hc0["treated", "treated"]), tolerance = 1e-8)
  expect_identical(g$term, c("mean_treated", "mean_control", "difference", "ratio"))
})

test_that("g-computation with a logistic model standardizes the predictions", {
  d <- gc_data()
  g <- mi_gcomp(d, f_out(), treatment = "treated")
  fit <- stats::glm(f_out(), family = stats::binomial(), data = d)
  p1 <- mean(stats::predict(fit, transform(d, treated = 1), type = "response"))
  p0 <- mean(stats::predict(fit, transform(d, treated = 0), type = "response"))
  expect_equal(g$estimate[g$term == "mean_treated"], p1)
  expect_equal(g$estimate[g$term == "mean_control"], p0)
  expect_equal(g$estimate[g$term == "difference"], p1 - p0)
  expect_equal(g$estimate[g$term == "ratio"], p1 / p0)
  expect_equal(g$estimate[g$term == "odds_ratio"], (p1 / (1 - p1)) / (p0 / (1 - p0)))
  expect_true(all(g$conf.low[3:5] < g$estimate[3:5] & g$estimate[3:5] < g$conf.high[3:5]))
  # ATT averages over the treated only
  gt <- mi_gcomp(d, f_out(), treatment = "treated", estimand = "ATT")
  tr <- d[d$treated == 1, ]
  expect_equal(gt$estimate[1],
               mean(stats::predict(fit, transform(tr, treated = 1), type = "response")))
  expect_equal(gt$estimate[2],
               mean(stats::predict(fit, transform(tr, treated = 0), type = "response")))
  gc <- mi_gcomp(d, f_out(), treatment = "treated", estimand = "ATC")
  expect_equal(attr(gc, "estimand"), "ATC")
})

test_that("influence-function and bootstrap standard errors agree", {
  d <- gc_data()
  g_if <- mi_gcomp(d, f_out(), treatment = "treated")
  g_bs <- mi_gcomp(d, f_out(), treatment = "treated", se = "bootstrap", R = 300, seed = 3)
  expect_equal(g_bs$estimate, g_if$estimate)
  ratio <- g_bs$std.error[3] / g_if$std.error[3]
  expect_gt(ratio, 0.8)
  expect_lt(ratio, 1.25)
  a_if <- mi_aipw(d, f_out(), f_ps())
  a_bs <- mi_aipw(d, f_out(), f_ps(), se = "bootstrap", R = 300, seed = 3)
  ratio <- a_bs$std.error[3] / a_if$std.error[3]
  expect_gt(ratio, 0.75)
  expect_lt(ratio, 1.33)
  # the bootstrap leaves the random number stream alone
  set.seed(9)
  before <- stats::runif(1)
  set.seed(9)
  invisible(mi_gcomp(d, f_out(), treatment = "treated", se = "bootstrap", R = 5, seed = 1))
  expect_identical(stats::runif(1), before)
})

test_that("AIPW matches its estimating equation", {
  d <- gc_data()
  a <- mi_aipw(d, f_out(), f_ps(), trim_ps = 0)
  fit <- stats::glm(f_out(), family = stats::binomial(), data = d)
  e <- stats::fitted(stats::glm(f_ps(), family = stats::binomial(), data = d))
  mu1 <- stats::predict(fit, transform(d, treated = 1), type = "response")
  mu0 <- stats::predict(fit, transform(d, treated = 0), type = "response")
  y <- d$event3
  z <- d$treated
  phi1 <- mu1 + z * (y - mu1) / e
  phi0 <- mu0 + (1 - z) * (y - mu0) / (1 - e)
  expect_equal(a$estimate[3], mean(phi1) - mean(phi0))
  expect_equal(a$std.error[3], sqrt(mean((phi1 - phi0 - mean(phi1 - phi0))^2) / nrow(d)))
  # ATT: observed risk of the treated
  at <- mi_aipw(d, f_out(), f_ps(), estimand = "ATT")
  expect_equal(at$estimate[1], mean(y[z == 1]))
  ac <- mi_aipw(d, f_out(), f_ps(), estimand = "ATC")
  expect_equal(ac$estimate[2], mean(y[z == 0]))
  # with both models reasonable, AIPW and g-computation agree closely
  g <- mi_gcomp(d, f_out(), treatment = "treated")
  expect_lt(abs(a$estimate[3] - g$estimate[3]), 0.02)
})

test_that("estimates are pooled over imputations with Rubin's rules", {
  imp <- gc_imp()
  f <- event3 ~ treated + age + sex + bmi + diabetes + stage + egfr
  g <- mi_gcomp(imp, f, treatment = "treated")
  per <- attr(g, "per_imputation")
  expect_identical(nrow(per), 2L)
  for (i in 1:2) {
    gi <- mi_gcomp(mice::complete(imp, i), f, treatment = "treated")
    expect_equal(per$difference[i], gi$estimate[3])
  }
  expect_equal(g$estimate[3], mean(per$difference))
  expect_gt(g$std.error[3], 0)
  expect_true(is.finite(g$df[3]))
  a <- mi_aipw(imp, f, treated ~ age + sex + bmi + diabetes + stage + egfr,
               estimand = "ATT")
  expect_equal(attr(a, "m"), 2L)
  expect_message(utils::capture.output(print(a)), "2 imputations")
  expect_s3_class(tidy(a), "tbl_df")
})

test_that("poisson outcomes and factor treatments work", {
  d <- gc_data()
  d$arm <- factor(ifelse(d$treated == 1, "new", "standard"))
  expect_message(
    g <- mi_gcomp(d, event3 ~ arm + age + stage, treatment = "arm", family = "poisson",
                  treated_level = "new"),
    "Treated arm"
  )
  expect_identical(attr(g, "treated"), "new")
  expect_false("odds_ratio" %in% g$term)
  expect_message(utils::capture.output(print(g)), "G-computation")
})

test_that("mi_gcomp() and mi_aipw() validate their input", {
  d <- gc_data()
  expect_error(mi_gcomp(d, f_out()), "treatment")
  expect_error(mi_gcomp(d, event3 ~ age, treatment = "treated"), "right of")
  expect_error(mi_gcomp(d, ~ treated, treatment = "treated"), "two-sided")
  expect_error(mi_gcomp(1, f_out(), treatment = "treated"), "data frame")
  w <- mi_weight(d, f_ps())
  expect_error(mi_gcomp(w, f_out(), treatment = "treated"), "matched or weighted")
  expect_error(mi_aipw(d, f_out()), "ps_formula")
  expect_error(mi_aipw(d, f_out(), age ~ sex, treatment = "treated"), "left side")
  expect_error(mi_aipw(d, f_out(), f_ps(), trim_ps = 0.6), "trim_ps")
  expect_error(mi_gcomp(d, f_out(), treatment = "treated", conf.level = 2), "conf.level")
  expect_error(mi_gcomp(cohort_imp(), survival::Surv(time, event) ~ treated + bmi,
                        treatment = "treated", family = "linear"))
  d2 <- d
  d2$age[1] <- NA
  expect_error(mi_gcomp(d2, f_out(), treatment = "treated"), "missing values")
  expect_error(mi_gcomp(d, f_out(), treatment = "treated", se = "bootstrap", R = 1), "R")
})
