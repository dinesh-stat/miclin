# V1: offsets in Poisson outcome models of mi_gcomp() and mi_aipw().

offset_data <- function(n = 800) {
  set.seed(11)
  d <- data.frame(age = stats::rnorm(n, 60, 8))
  d$trt <- stats::rbinom(n, 1, stats::plogis((d$age - 60) / 10))
  d$fu <- stats::runif(n, 0.5, 5)
  d$y <- stats::rpois(n, d$fu * exp(-1 + 0.5 * d$trt + 0.02 * (d$age - 60)))
  d
}

test_that("g-computation and AIPW use the offset of a Poisson model (V1)", {
  d <- offset_data()
  f <- y ~ trt + age + offset(log(fu))
  fit <- stats::glm(f, family = stats::poisson(), data = d)
  hand1 <- mean(stats::predict(fit, transform(d, trt = 1), type = "response"))
  hand0 <- mean(stats::predict(fit, transform(d, trt = 0), type = "response"))
  g <- mi_gcomp(d, f, treatment = "trt", family = "poisson")
  expect_equal(g$estimate[1:3], c(hand1, hand0, hand1 - hand0), tolerance = 1e-8)
  # without the offset the means are per unit time, much smaller
  expect_gt(g$estimate[1], 1.3)
  a <- mi_aipw(d, f, trt ~ age, treatment = "trt", family = "poisson")
  expect_equal(a$estimate[1:2], c(hand1, hand0), tolerance = 0.05)
  # a hand AIPW with the offset
  ps <- stats::fitted(stats::glm(trt ~ age, family = stats::binomial(), data = d))
  m1 <- stats::predict(fit, transform(d, trt = 1), type = "response")
  m0 <- stats::predict(fit, transform(d, trt = 0), type = "response")
  aipw1 <- mean(m1 + d$trt * (d$y - m1) / ps)
  aipw0 <- mean(m0 + (1 - d$trt) * (d$y - m0) / (1 - ps))
  expect_equal(a$estimate[1:2], c(aipw1, aipw0), tolerance = 1e-8)
})

test_that("influence-function SEs with an offset agree with the bootstrap (V1)", {
  skip_on_cran()
  d <- offset_data()
  f <- y ~ trt + age + offset(log(fu))
  g <- mi_gcomp(d, f, treatment = "trt", family = "poisson")
  gb <- mi_gcomp(d, f, treatment = "trt", family = "poisson", se = "bootstrap",
                 R = 300, seed = 1)
  ratio <- g$std.error[1:3] / gb$std.error[1:3]
  expect_true(all(ratio > 0.8 & ratio < 1.25))
  a <- mi_aipw(d, f, trt ~ age, treatment = "trt", family = "poisson")
  ab <- mi_aipw(d, f, trt ~ age, treatment = "trt", family = "poisson", se = "bootstrap",
                R = 300, seed = 1)
  ratio <- a$std.error[1:3] / ab$std.error[1:3]
  expect_true(all(ratio > 0.8 & ratio < 1.25))
})
