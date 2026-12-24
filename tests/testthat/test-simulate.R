test_that("the truth is that of the potential outcomes", {
  d <- mi_simulate(2000, seed = 1, missing = 0)
  tr <- attr(d, "truth")
  expect_equal(tr$hr, 0.7)
  expect_equal(tr$survival$s1, vapply(c(1, 2, 3), function(t) mean(tr$t1 > t), numeric(1)))
  expect_equal(tr$rmst[["difference"]], mean(pmin(tr$t1, 5)) - mean(pmin(tr$t0, 5)))
  # the observed event times are the potential ones of the arm received
  ev <- d$event == 1
  t_obs <- ifelse(d$treated == 1, tr$t1, tr$t0)
  expect_equal(d$time[ev], t_obs[ev])
  expect_true(all(t_obs[!ev] >= d$time[!ev]))
  # the same random numbers: t1 / t0 is the same for every patient
  expect_equal(stats::sd(log(tr$t1 / tr$t0)), 0, tolerance = 1e-10)
  expect_equal(mean(log(tr$t1 / tr$t0)), -log(0.7) / 1.2, tolerance = 1e-10)
  expect_true(max(d$time) <= 5)
})

test_that("a correctly specified Cox model recovers the effect", {
  skip_on_cran()
  est <- vapply(1:4, function(s) {
    d <- mi_simulate(4000, seed = s, missing = 0)
    unname(stats::coef(survival::coxph(survival::Surv(time, event) ~ treated + age + sex +
                                          stage + biomarker, data = d))[1])
  }, numeric(1))
  # four estimates with SE about 0.035 each
  expect_lt(abs(mean(est) - log(0.7)), 0.06)
  # without confounding the crude estimate is unbiased; with it, it is not
  crude <- function(conf) {
    d <- mi_simulate(6000, seed = 9, missing = 0, confounding = conf)
    unname(stats::coef(survival::coxph(survival::Surv(time, event) ~ treated, data = d)))
  }
  expect_gt(crude(1) - log(0.7), 0.15)
  expect_lt(abs(crude(0) - log(0.7)), 0.1)
})

test_that("missing values, competing events and sites", {
  d <- mi_simulate(4000, seed = 2, missing = 0.2)
  expect_equal(mean(is.na(d$biomarker)), 0.2, tolerance = 0.25)
  expect_false(anyNA(d[c("age", "sex", "treated", "time", "event")]))
  # missing at random: depends on the observed age
  expect_gt(mean(d$age[is.na(d$biomarker)]), mean(d$age[!is.na(d$biomarker)]))
  dc <- mi_simulate(4000, seed = 3, competing = 0.2, missing = 0)
  expect_equal(levels(dc$status), c("censor", "event", "competing"))
  expect_equal(mean(dc$status[dc$treated == 0] == "competing"), 0.2, tolerance = 0.2)
  tc <- attr(dc, "truth")
  expect_true(all(tc$survival$difference < 0))
  expect_null(tc$rmst)
  dk <- mi_simulate(500, seed = 4, clusters = 10)
  expect_equal(nlevels(dk$site), 10)
  expect_equal(attr(dk, "settings")$clusters, 10)
})

test_that("the seed reproduces the data and keeps the random stream", {
  set.seed(3)
  before <- .Random.seed
  a <- mi_simulate(300, seed = 5)
  expect_identical(.Random.seed, before)
  b <- mi_simulate(300, seed = 5)
  expect_identical(a, b)
  expect_error(mi_simulate(10), "n")
  expect_error(mi_simulate(100, missing = 0.9), "missing")
  expect_error(mi_simulate(100, times = 10), "follow_up")
  expect_error(mi_simulate(100, confounding = -1), "confounding")
})
