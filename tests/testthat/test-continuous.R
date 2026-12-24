dose_data <- function(n = 600, seed = 1) {
  set.seed(seed)
  d <- data.frame(age = stats::rnorm(n, 60, 10), sex = stats::rbinom(n, 1, 0.5))
  d$dose <- 5 + 0.05 * (d$age - 60) + 0.5 * d$sex + stats::rnorm(n)
  d$y <- 2 + 0.6 * d$dose + 0.03 * d$age + stats::rnorm(n)
  d$ev <- stats::rbinom(n, 1, stats::plogis(-3 + 0.4 * d$dose))
  t_ev <- stats::rexp(n, 0.1 * exp(0.3 * d$dose + 0.02 * (d$age - 60)))
  d$time <- pmin(t_ev, 5)
  d$event <- as.integer(t_ev <= 5)
  d
}

test_that("continuous weights equal WeightIt and balance is a weighted correlation", {
  d <- dose_data()
  w <- mi_weight(d, dose ~ age + sex, continuous = TRUE)
  ref <- WeightIt::weightit(dose ~ age + sex, data = d, method = "glm")
  expect_equal(w$weights, ref$weights)
  expect_true(causal_info(w)$continuous)
  b <- mi_balance(w)
  expect_equal(b$Balance[c("age", "sex"), "Diff.Adj"],
               unname(cobalt::col_w_corr(d[c("age", "sex")], treat = d$dose,
                                         weights = w$weights)))
  expect_equal(b$Balance[c("age", "sex"), "Diff.Un"],
               unname(cobalt::col_w_corr(d[c("age", "sex")], treat = d$dose)))
  tb <- gtsummary::as_tibble(tbl_balance(b))
  expect_true(any(grepl("Correlation", names(tb))))
  e <- mi_ess(w)
  expect_equal(e$arm, "all")
  expect_equal(e$ess, sum(w$weights)^2 / sum(w$weights^2))
  skip_if_not_installed("ggplot2")
  p <- mi_love_plot(w)
  expect_match(p$labels$x, "correlation")
  expect_match(paste(unlist(mi_report(w)), collapse = " "), "continuous")
})

test_that("trimming runs over all patients", {
  d <- dose_data()
  w <- mi_weight(d, dose ~ age + sex, continuous = TRUE)
  wt <- mi_weight(d, dose ~ age + sex, continuous = TRUE, trim = 0.95)
  q <- stats::quantile(w$weights, 0.95)
  expect_equal(max(wt$weights), unname(q))
  expect_lt(max(wt$weights), max(w$weights))
  w2 <- mi_trim_weights(w, upper = 0.9)
  expect_equal(max(w2$weights), unname(stats::quantile(w$weights, 0.9)))
})

test_that("imputed data are weighted within imputations", {
  d <- dose_data()
  d$age[sample(nrow(d), 60)] <- NA
  imp <- suppressWarnings(mice::mice(d[c("age", "sex", "dose", "y", "time", "event")], m = 2,
                                     maxit = 2, printFlag = FALSE, seed = 1))
  w <- mi_weight(imp, dose ~ age + sex, continuous = TRUE)
  ref <- WeightIt::weightit(dose ~ age + sex, data = mice::complete(imp, 2), method = "glm")
  expect_equal(w$models[[2]]$weights, ref$weights)
  r <- mi_dose_response(w, y ~ dose, df = 2)
  expect_s3_class(r, "mi_dose_response")
  expect_equal(attr(r, "m"), 2)
  expect_true(all(is.finite(r$std.error)))
  expect_error(mi_weight(imp, dose ~ age + sex, continuous = TRUE, approach = "across"),
               "within")
})

test_that("the dose-response curve equals the weighted outcome models", {
  d <- dose_data()
  w <- mi_weight(d, dose ~ age + sex, continuous = TRUE)
  r <- mi_dose_response(w, y ~ dose, df = 1)
  dd <- causal_data(w, 1)
  des <- survey::svydesign(ids = ~1, weights = ~weights, data = dd)
  g <- survey::svyglm(y ~ dose, design = des)
  pr <- stats::predict(g, newdata = data.frame(dose = r$dose), se.fit = TRUE)
  expect_equal(r$estimate, unname(stats::coef(pr)), tolerance = 1e-8)
  v <- attr(pr, "var")
  se <- if (is.matrix(v)) sqrt(diag(v)) else sqrt(v)
  expect_equal(r$std.error, unname(se), tolerance = 1e-6)
  # the truth E[Y(a)] = 3.8 + 0.6 a is within the intervals
  truth <- 3.8 + 0.6 * r$dose
  expect_true(mean(truth >= r$conf.low & truth <= r$conf.high) > 0.8)
  # spline: the knots are at the quantiles of the dose
  r3 <- mi_dose_response(w, y ~ dose, df = 3)
  expect_equal(attr(r3, "knots"), unname(stats::quantile(d$dose, c(1, 2) / 3)))
  kn <- attr(r3, "knots")
  dd$b <- splines::ns(dd$dose, knots = kn, Boundary.knots = range(d$dose))
  des3 <- survey::svydesign(ids = ~1, weights = ~weights, data = dd)
  g3 <- survey::svyglm(y ~ b, design = des3)
  p3 <- cbind(1, splines::ns(r3$dose, knots = kn, Boundary.knots = range(d$dose))) %*%
    stats::coef(g3)
  expect_equal(r3$estimate, unname(as.numeric(p3)), tolerance = 1e-8)
  # logistic and Cox
  rl <- mi_dose_response(w, ev ~ dose, df = 1)
  gl <- survey::svyglm(ev ~ dose, design = des, family = stats::quasibinomial())
  expect_equal(rl$estimate, unname(stats::plogis(stats::coef(gl)[1] + stats::coef(gl)[2] * rl$dose)),
               tolerance = 1e-8)
  rc <- mi_dose_response(w, survival::Surv(time, event) ~ dose, df = 1, reference = 5)
  cx <- survival::coxph(survival::Surv(time, event) ~ dose, data = dd, weights = weights,
                        robust = TRUE)
  expect_equal(rc$estimate, unname(exp(stats::coef(cx) * (rc$dose - 5))), tolerance = 1e-8)
  expect_equal(rc$std.error, unname(abs(rc$dose - 5) * sqrt(stats::vcov(cx)[1, 1])),
               tolerance = 1e-6)
  expect_message(utils::capture.output(print(rc)), "hazard ratio")
  skip_if_not_installed("ggplot2")
  expect_s3_class(plot(rc), "ggplot")
})

test_that("binary-only analyses and bad input are refused", {
  d <- dose_data()
  w <- mi_weight(d, dose ~ age + sex, continuous = TRUE)
  expect_error(mi_rmst(w, survival::Surv(time, event) ~ dose, tau = 3), "continuous")
  expect_error(mi_km(w, survival::Surv(time, event) ~ dose), "continuous")
  expect_error(tbl_summary_causal(w, by = "dose", include = "age"), "continuous")
  expect_error(mi_weight(d, dose ~ age, continuous = TRUE, estimand = "ATT"), "ATE")
  expect_error(mi_weight(d, dose ~ age, continuous = TRUE, restrict = "crump"), "restrict")
  expect_error(mi_weight(d, dose ~ age, continuous = TRUE, stabilize = FALSE), "stabilized")
  expect_error(mi_weight(d, dose ~ age, continuous = TRUE, treated_level = 1), "treated_level")
  expect_error(mi_weight(d, sex ~ age, continuous = TRUE), "more than two")
  expect_error(mi_weight(d, dose ~ age), "continuous = TRUE")
  bw <- mi_weight(transform(d, a = as.integer(dose > 5)), a ~ age + sex)
  expect_error(mi_dose_response(bw, y ~ a), "continuous = TRUE")
  expect_error(mi_dose_response(w, y ~ age), "outcome ~ dose")
  expect_error(mi_dose_response(w, y ~ dose, dose = 100), "observed range")
  expect_error(mi_dose_response(w, y ~ dose, family = "cox"), "Surv")
})

test_that("the bootstrap redoes the continuous weights", {
  skip_on_cran()
  d <- dose_data(300)
  w <- mi_weight(d, dose ~ age + sex, continuous = TRUE)
  b <- mi_bootstrap(w, y ~ dose, family = "linear", R = 20, seed = 1)
  expect_true(all(is.finite(tidy(b)$std.error)))
})
