med_bin <- function(n = 2000, seed = 1) {
  set.seed(seed)
  A <- stats::rbinom(n, 1, 0.45)
  M <- stats::rbinom(n, 1, stats::plogis(-0.5 + 1.0 * A))
  Y <- stats::rbinom(n, 1, stats::plogis(-1 + 0.5 * A + 0.9 * M + 0.3 * A * M))
  data.frame(A = A, M = M, Y = Y)
}
med_lin <- function(n = 800, seed = 2) {
  set.seed(seed)
  C <- stats::rnorm(n)
  A <- stats::rbinom(n, 1, stats::plogis(C))
  M1 <- 0.5 * A + 0.3 * C + stats::rnorm(n)
  M2 <- 0.4 * A + 0.5 * M1 + stats::rnorm(n)
  Y <- 1 + 0.4 * A + 0.6 * M1 + 0.3 * M2 + 0.2 * C + stats::rnorm(n)
  data.frame(A = A, M1 = M1, M2 = M2, C = C, Y = Y)
}

test_that("weighting equals the mediation formula with saturated models", {
  d <- med_bin()
  w <- mi_mediation(d, "A", "M", "Y", outcome_type = "binary", R = 20, seed = 1)
  EY <- function(a, m) mean(d$Y[d$A == a & d$M == m])
  PM <- function(m, a) mean(d$M[d$A == a] == m)
  f <- function(a, astar) sum(vapply(0:1, function(m) EY(a, m) * PM(m, astar), numeric(1)))
  expect_equal(w$estimate[1:3], c(f(1, 1) - f(0, 0), f(1, 0) - f(0, 0), f(1, 1) - f(1, 0)),
               tolerance = 1e-8)
  expect_identical(w$term, c("total", "direct", "indirect", "proportion_mediated"))
  expect_equal(w$estimate[4], w$estimate[3] / w$estimate[1])
  expect_true(all(is.finite(w$std.error)))
  expect_message(utils::capture.output(print(w)), "weighting")
  expect_s3_class(tidy(w), "tbl_df")
})

test_that("sequential path effects sum to the total and recover the truth", {
  d <- med_lin(n = 20000, seed = 3)
  w <- mi_mediation(d, "A", c("M1", "M2"), "Y", covariates = "C", R = 5, seed = 1)
  est <- stats::setNames(w$estimate, w$term)
  expect_equal(est[["total"]], est[["direct"]] + est[["via_M1"]] + est[["via_M2"]],
               tolerance = 1e-10)
  # truth: direct 0.4, via M1 (and on through M2) 0.5 * (0.6 + 0.5 * 0.3),
  # via M2 only 0.4 * 0.3
  expect_equal(unname(est[c("direct", "via_M1", "via_M2")]), c(0.4, 0.375, 0.12),
               tolerance = 0.15)
})

test_that("the product method equals the regression identity and mediation::mediate", {
  d <- med_lin()
  p <- mi_mediation(d, "A", "M1", "Y", covariates = "C", method = "product", R = 30, seed = 1)
  mm <- stats::lm(M1 ~ A + C, data = d)
  my <- stats::lm(Y ~ A + M1 + C, data = d)
  tot <- stats::coef(stats::lm(Y ~ A + C, data = d))[["A"]]
  est <- stats::setNames(p$estimate, p$term)
  expect_equal(est[["indirect"]], stats::coef(mm)[["A"]] * stats::coef(my)[["M1"]])
  expect_equal(est[["direct"]], stats::coef(my)[["A"]])
  expect_equal(est[["total"]], tot)
  expect_equal(est[["total"]], est[["direct"]] + est[["indirect"]], tolerance = 1e-10)
  # several mediators: the split still adds up
  p2 <- mi_mediation(d, "A", c("M1", "M2"), "Y", covariates = "C", method = "product",
                     R = 10, seed = 1)
  e2 <- stats::setNames(p2$estimate, p2$term)
  expect_equal(e2[["total"]], e2[["direct"]] + e2[["via_M1"]] + e2[["via_M2"]],
               tolerance = 1e-10)
  # simulation standard errors are close to the bootstrap
  ps <- mi_mediation(d, "A", "M1", "Y", covariates = "C", method = "product",
                     se = "simulation", R = 4000, seed = 1)
  pb <- mi_mediation(d, "A", "M1", "Y", covariates = "C", method = "product", R = 300,
                     seed = 1)
  expect_true(all(abs(ps$std.error[2:3] / pb$std.error[2:3] - 1) < 0.25))
  skip_if_not_installed("mediation")
  med <- suppressMessages(mediation::mediate(mm, my, treat = "A", mediator = "M1",
                                             boot = TRUE, sims = 30))
  expect_equal(est[["indirect"]], unname(med$d0), tolerance = 1e-8)
  expect_equal(est[["direct"]], unname(med$z0), tolerance = 1e-8)
})

test_that("survival outcomes use weighted curves or additive hazards", {
  d <- med_lin(n = 600)
  set.seed(4)
  d$time <- stats::rexp(nrow(d), 0.1 * exp(0.2 * d$A + 0.3 * d$M1))
  d$event <- stats::rbinom(nrow(d), 1, 0.8)
  sv <- mi_mediation(d, "A", "M1", "event", covariates = "C", outcome_type = "survival",
                     time = "time", times = c(2, 5), R = 20, seed = 1)
  expect_identical(sort(unique(sv$time)), c(2, 5))
  e5 <- sv[sv$time == 5, ]
  expect_equal(e5$estimate[e5$term == "total"],
               e5$estimate[e5$term == "direct"] + e5$estimate[e5$term == "indirect"],
               tolerance = 1e-10)
  # weights 1 / P(A = a | C) give the weighted Kaplan-Meier risk difference
  p0 <- stats::fitted(stats::glm(A ~ C, family = stats::binomial(), data = d))
  risk <- function(sel, w) {
    f <- survival::survfit(survival::Surv(time, event) ~ 1, data = d[sel, ], weights = w[sel])
    1 - summary(f, times = 5)$surv
  }
  expect_equal(e5$estimate[e5$term == "total"],
               risk(d$A == 1, 1 / p0) - risk(d$A == 0, 1 / (1 - p0)), tolerance = 1e-8)
  sp <- mi_mediation(d, "A", "M1", "event", covariates = "C", method = "product",
                     outcome_type = "survival", time = "time", times = 5, R = 20, seed = 1)
  fa <- survival::aareg(survival::Surv(time, event) ~ A + M1 + C, data = d)
  cum <- function(nm) sum(fa$coefficient[fa$times <= 5, nm])
  a1 <- stats::coef(stats::lm(M1 ~ A + C, data = d))[["A"]]
  es <- stats::setNames(sp$estimate, sp$term)
  expect_equal(es[["direct"]], cum("A"), tolerance = 1e-8)
  expect_equal(es[["indirect"]], a1 * cum("M1"), tolerance = 1e-8)
  expect_message(utils::capture.output(print(sp)), "additive hazards")
  expect_error(mi_mediation(d, "A", "M1", "event", outcome_type = "survival", time = "time",
                            times = 1000), "beyond")
})

test_that("imputed data are pooled and the random stream is kept", {
  d <- med_lin(n = 300)
  d$M1[1:30] <- NA
  imp <- suppressWarnings(mice::mice(d, m = 3, maxit = 2, printFlag = FALSE, seed = 1))
  set.seed(5)
  before <- .Random.seed
  p <- mi_mediation(imp, "A", "M1", "Y", covariates = "C", method = "product", R = 20,
                    seed = 1)
  expect_identical(.Random.seed, before)
  expect_equal(attr(p, "m"), 3)
  expect_true(all(is.finite(p$df[1:3])))
  expect_equal(nrow(attr(p, "per_imputation")), 3L)
})

test_that("a factor exposure gives the same estimates as 0/1 coding", {
  d <- med_lin(n = 300)
  d$grp <- factor(ifelse(d$A == 1, "yes", "no"), levels = c("yes", "no"))
  a <- mi_mediation(d, "A", "M1", "Y", covariates = "C", R = 5, seed = 1)
  b <- mi_mediation(d, "grp", "M1", "Y", covariates = "C", exposed_level = "yes", R = 5,
                    seed = 1)
  expect_equal(b$estimate, a$estimate, tolerance = 1e-10)
  expect_output(print(a[, c("term", "estimate")]), "estimate")
})

test_that("bad input is refused", {
  d <- med_lin(n = 200)
  d$Mf <- factor(d$M1 > 0)
  expect_error(mi_mediation(d, "A", "Mf", "Y", method = "product"), "numeric mediators")
  expect_error(mi_mediation(d, "A", "M1", "Y", se = "simulation"), "simulation")
  expect_error(mi_mediation(d, "A", "M1", "Y", outcome_type = "binary"), "0/1")
  expect_error(mi_mediation(d, "A", "M1", "Y", outcome_type = "survival"), "time")
  expect_error(mi_mediation(d, "A", c("M1", "M1"), "Y"), "distinct")
  d$A3 <- sample(c("a", "b", "c"), nrow(d), TRUE)
  expect_error(mi_mediation(d, "A3", "M1", "Y", exposed_level = "a"), "binary")
})
