ros_match <- function() {
  cc <- cohort_cc()
  set.seed(3)
  cc$y <- cc$age / 10 + 0.8 * cc$treated + stats::rnorm(nrow(cc))
  mi_match(cc, treated ~ age + sex + diabetes + stage)
}
pair_data <- function(mt) {
  d <- causal_data(mt, 1)
  d <- d[d$weights > 0, ]
  d <- d[order(d$subclass, -d$treated), ]
  list(t = d[d$treated == 1, ], c = d[d$treated == 0, ])
}

test_that("continuous bounds equal rbounds::psens", {
  skip_if_not_installed("rbounds")
  mt <- ros_match()
  g <- c(1, 1.5, 2, 3)
  r <- mi_rosenbaum(mt, y ~ treated, gamma = g)
  p <- pair_data(mt)
  ref <- rbounds::psens(p$t$y, p$c$y, Gamma = 3, GammaInc = 0.5)$bounds
  # psens rounds to 4 decimals
  expect_true(all(abs(r$p_upper - ref[ref$Gamma %in% g, "Upper bound"]) <= 5e-5))
  cg <- attr(r, "critical_gamma")
  expect_true(cg > 1)
  # at the critical Gamma the bound equals alpha
  expect_equal(rosenbaum_stat(list(type = "continuous", y1 = p$t$y, y0 = p$c$y))$p(cg), 0.05,
               tolerance = 1e-6)
})

test_that("binary and survival bounds are exact binomial tails", {
  mt <- ros_match()
  p <- pair_data(mt)
  g <- c(1, 1.3, 2)
  r <- mi_rosenbaum(mt, event ~ treated, gamma = g)
  a <- sum(p$t$event == 1 & p$c$event == 0)
  b <- sum(p$t$event == 0 & p$c$event == 1)
  ref <- vapply(g, function(gg) {
    stats::binom.test(max(a, b), a + b, gg / (1 + gg), alternative = "greater")$p.value
  }, numeric(1))
  expect_equal(r$p_upper, ref)
  expect_equal(attr(r, "pairs")$informative, a + b)
  # rbounds::binarysens counts P(X > D); ours is P(X >= D) = theirs at D - 1
  skip_if_not_installed("rbounds")
  s <- mi_rosenbaum(mt, survival::Surv(time, event) ~ treated, gamma = g)
  f1 <- sum(p$t$time < p$c$time & p$t$event == 1)
  f0 <- sum(p$c$time < p$t$time & p$c$event == 1)
  ref2 <- vapply(g, function(gg) {
    stats::binom.test(max(f1, f0), f1 + f0, gg / (1 + gg), alternative = "greater")$p.value
  }, numeric(1))
  expect_equal(s$p_upper, ref2)
  expect_equal(attr(s, "type"), "survival")
})

test_that("the E-value is printed beside, and imputations use the median", {
  mt <- ros_match()
  ev <- mi_evalue(0.7, 0.55, 0.89, type = "HR")
  r <- mi_rosenbaum(mt, survival::Surv(time, event) ~ treated, evalue = ev)
  out <- utils::capture.output(print(r), type = "message")
  expect_true(any(grepl("E-value", out)))
  expect_true(any(grepl("Critical Gamma|Not significant", out)))
  imp <- cohort_imp()
  mi <- mi_match(imp, treated ~ age + sex + stage)
  ri <- mi_rosenbaum(mi, survival::Surv(time, event) ~ treated, gamma = c(1, 2))
  pm <- attr(ri, "per_imputation")
  expect_equal(nrow(pm), 2)
  expect_equal(ri$p_upper, apply(pm, 2, stats::median), ignore_attr = TRUE)
})

test_that("unsupported designs are refused", {
  cc <- cohort_cc()
  w <- mi_weight(cc, treated ~ age + sex)
  expect_error(mi_rosenbaum(w, event ~ treated), "1:1 matching")
  m2 <- suppressWarnings(mi_match(cc, treated ~ age + sex, ratio = 2))
  expect_error(mi_rosenbaum(m2, event ~ treated), "1:1 matching")
  mt <- mi_match(cc, treated ~ age + sex)
  expect_error(mi_rosenbaum(mt, event ~ age), "outcome ~ treated")
  expect_error(mi_rosenbaum(mt, event ~ treated, gamma = 0.5), "at least 1")
  expect_error(mi_rosenbaum(mt, event ~ treated, evalue = 2), "mi_evalue")
})

test_that("one direction is used in every imputation", {
  # two imputations whose observed effects point in opposite directions
  a <- list(type = "binary", y1 = c(rep(1, 12), rep(0, 8)), y0 = c(rep(0, 12), rep(1, 8)))
  b <- list(type = "binary", y1 = c(rep(1, 9), rep(0, 11)), y0 = c(rep(0, 9), rep(1, 11)))
  expect_equal(pair_direction(a), 1)
  expect_equal(pair_direction(b), -1)
  dir <- sign(pair_direction(a) * 4 + pair_direction(b))
  pa <- rosenbaum_stat(a, 1)$p(1)
  pb <- rosenbaum_stat(b, 1)$p(1)
  expect_equal(pa, stats::binom.test(12, 20, alternative = "greater")$p.value)
  # b tested in the same (positive) direction, not its own
  expect_equal(pb, stats::binom.test(9, 20, alternative = "greater")$p.value)
  expect_equal(rosenbaum_stat(b)$p(1), stats::binom.test(11, 20, alternative = "greater")$p.value)
  cont <- list(type = "continuous", y1 = c(3, 1, 5, 2), y0 = c(1, 2, 2, 1))
  flipped <- list(type = "continuous", y1 = cont$y0, y0 = cont$y1)
  expect_equal(rosenbaum_stat(cont, -1)$p(1.5), rosenbaum_stat(flipped, 1)$p(1.5))
})
