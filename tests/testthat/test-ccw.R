ccw_sim <- function(n, seed = 1, eff = 0) {
  set.seed(seed)
  d <- data.frame(id = seq_len(n), x = stats::rnorm(n))
  # patients with high x start early more often and die sooner; no effect
  # of treatment
  st <- stats::runif(n) < stats::plogis(0.2 + d$x)
  d$treat_time <- ifelse(st, stats::runif(n, 0, 1), NA)
  t0 <- stats::rexp(n, 0.2 * exp(0.7 * d$x))
  # treatment changes the hazard by exp(eff) from its start
  t_ev <- t0
  a <- !is.na(d$treat_time) & t0 > d$treat_time
  t_ev[a] <- d$treat_time[a] + (t0[a] - d$treat_time[a]) * exp(-eff)
  cens <- stats::runif(n, 3, 6)
  d$time <- pmin(t_ev, cens)
  d$event <- as.integer(t_ev <= cens)
  d
}

test_that("clones are built and censored as worked out by hand", {
  d <- data.frame(
    id = 1:6,
    time = c(2.0, 0.3, 2.5, 1.8, 0.6, 3.0),
    event = c(1, 1, 0, 1, 0, 1),
    treat_time = c(0.4, NA, NA, 1.5, 0.8, 0)
  )
  f <- mi_ccw(d, "id", "time", "event", "treat_time", grace = 1, times = 2,
              interval = 0.5, se = "none")
  cl <- f$clones
  nt <- cl[cl$strategy == "no_treat", ]
  tr <- cl[cl$strategy == "treat", ]
  # no_treat: 1 starts at 0.4 -> censored at 0 (start of its interval);
  # 2 dies untreated in grace (both arms); 3 never treated; 4 starts after
  # grace (allowed); 5 is censored at 0.6 before starting at 0.8; 6 starts
  # at 0 -> zero length
  expect_identical(nt$artificial, c(TRUE, FALSE, FALSE, FALSE, FALSE, TRUE))
  expect_equal(nt$end, c(0, 0.3, 2, 1.8, 0.6, 0))
  expect_equal(nt$event, c(0, 1, 0, 1, 0, 0))
  # treat: 1 and 6 started in grace; 2 died in grace; 3 and 4 had not
  # started by 1 -> censored at 1; 5 was censored in grace
  expect_identical(tr$artificial, c(FALSE, FALSE, TRUE, TRUE, FALSE, FALSE))
  expect_equal(tr$end, c(2, 0.3, 1, 1, 0.6, 2))
  expect_equal(tr$event, c(1, 1, 0, 0, 0, 0))
  expect_message(utils::capture.output(print(f)), "clone-censor-weight")
  expect_s3_class(tidy(f), "tbl_df")
})

test_that("the curves equal a weighted Kaplan-Meier with weights built by hand", {
  d <- ccw_sim(400, seed = 2)
  f <- mi_ccw(d, "id", "time", "event", "treat_time", grace = 1, times = c(1, 2, 3),
              interval = 0.5, se = "none")
  g <- seq(0, 3, by = 0.5)
  J <- 6L
  jT <- pmin(ceiling(d$time / 0.5), J)
  ev <- ifelse(d$time > 3, 0, d$event)
  tr <- d$treat_time
  started <- !is.na(tr) & tr <= 1 & tr <= d$time
  jtr <- pmax(1, ceiling(tr / 0.5))
  # no_treat: hazard of starting in intervals 1 and 2 among those at risk
  at_end <- ifelse(started, jtr, jT)
  h <- vapply(1:2, function(l) sum(started & jtr == l) / sum(at_end >= l), numeric(1))
  w0 <- cumprod(1 / (1 - h))[pmin(seq_len(J), 2)]
  # treat: probability of having started among those still followed at 1
  p <- mean(started[d$time > 1])
  w1 <- ifelse(seq_len(J) > 2, 1 / p, 1)
  km <- function(last, event, w) {
    long <- data.frame(i = rep(seq_along(last), last))
    long$j <- sequence(last)
    long$start <- g[long$j]
    long$stop <- g[long$j + 1]
    long$y <- as.integer(event[long$i] == 1 & long$j == last[long$i])
    long$w <- w[long$j]
    fit <- survival::survfit(survival::Surv(start, stop, y) ~ 1, data = long, weights = w)
    summary(fit, times = c(1, 2, 3))$surv
  }
  s0 <- km(ifelse(started, jtr - 1, jT), ifelse(started, 0, ev), w0)
  dev <- !started & d$time > 1
  s1 <- km(ifelse(dev, 2, jT), ifelse(dev, 0, ev), w1)
  est <- f$estimates
  expect_equal(est$estimate[est$term == "surv_no_treat"], s0, tolerance = 1e-10)
  expect_equal(est$estimate[est$term == "surv_treat"], s1, tolerance = 1e-10)
  expect_equal(est$estimate[est$term == "risk_difference"], s0 - s1, tolerance = 1e-10)
})

test_that("weights remove confounding of a null effect", {
  d <- ccw_sim(3000)
  w <- mi_ccw(d, "id", "time", "event", "treat_time", grace = 1, times = c(2, 3),
              weight_formula = ~x, se = "none")
  naive <- mi_ccw(d, "id", "time", "event", "treat_time", grace = 1, times = c(2, 3),
                  se = "none")
  rd <- function(f) f$estimates$estimate[f$estimates$term == "risk_difference"]
  expect_true(all(abs(rd(w)) < 0.04))
  expect_true(all(rd(naive) > 0.07))
  # a standardized outcome model agrees
  o <- mi_ccw(d, "id", "time", "event", "treat_time", grace = 1, times = c(2, 3),
              weight_formula = ~x, outcome_formula = ~x, interval = 0.25, se = "none")
  expect_true(all(abs(rd(o)) < 0.04))
  # trimming caps the weights
  tw <- mi_ccw(d, "id", "time", "event", "treat_time", grace = 1, times = 3,
               weight_formula = ~x, trim = 0.9, se = "none")
  expect_true(all(tw$weights$max <= w$weights$max))
})

test_that("a known non-null effect is recovered", {
  d <- ccw_sim(6000, seed = 4, eff = -0.7)
  f <- mi_ccw(d, "id", "time", "event", "treat_time", grace = 1, times = c(2, 3),
              weight_formula = ~x, se = "none")
  # all starts fall within grace, so no_treat means never treated
  truth0 <- vapply(c(2, 3), function(t) mean(exp(-0.2 * exp(0.7 * d$x) * t)), numeric(1))
  est <- f$estimates
  expect_equal(est$estimate[est$term == "surv_no_treat"], truth0, tolerance = 0.03)
  expect_true(all(est$estimate[est$term == "risk_difference"] < -0.03))
})

test_that("grace 0 is inverse probability of treatment weighting at time 0", {
  d <- ccw_sim(800, seed = 5)
  d$treat_time[!is.na(d$treat_time) & d$treat_time < 0.5] <- 0
  f <- mi_ccw(d, "id", "time", "event", "treat_time", grace = 0, times = c(1, 2),
              interval = 0.5, weight_formula = ~x, se = "none")
  a0 <- as.integer(!is.na(d$treat_time) & d$treat_time == 0)
  p <- stats::fitted(stats::glm(a0 ~ d$x, family = stats::binomial()))
  tg <- pmin(ceiling(d$time / 0.5) * 0.5, 2)
  ev <- ifelse(d$time > 2, 0, d$event)
  km <- function(sel, w) {
    fit <- survival::survfit(survival::Surv(tg[sel], ev[sel]) ~ 1, weights = w[sel])
    summary(fit, times = c(1, 2))$surv
  }
  est <- f$estimates
  expect_equal(est$estimate[est$term == "surv_treat"], km(a0 == 1, 1 / p), tolerance = 1e-8)
  expect_equal(est$estimate[est$term == "surv_no_treat"], km(a0 == 0, 1 / (1 - p)),
               tolerance = 1e-8)
})

test_that("bootstrap intervals, imputed data and the random stream", {
  skip_on_cran()
  d <- ccw_sim(500, seed = 3)
  set.seed(11)
  before <- .Random.seed
  f <- mi_ccw(d, "id", "time", "event", "treat_time", grace = 1, times = c(1, 3),
              weight_formula = ~x, R = 25, seed = 1)
  expect_identical(.Random.seed, before)
  rd <- f$estimates[f$estimates$term == "risk_difference", ]
  expect_true(all(rd$std.error > 0 & rd$std.error < 0.1))
  expect_true(all(rd$conf.low < rd$estimate & rd$estimate < rd$conf.high))
  f2 <- mi_ccw(d, "id", "time", "event", "treat_time", grace = 1, times = c(1, 3),
               weight_formula = ~x, R = 25, seed = 1)
  expect_identical(f$estimates, f2$estimates)
  dm <- d
  dm$x[1:40] <- NA
  imp <- suppressWarnings(mice::mice(dm, m = 2, maxit = 1, printFlag = FALSE, seed = 1))
  # mice also fills in treat_time (NA = never treated): the observed times are used
  expect_false(anyNA(mice::complete(imp, 1)$treat_time))
  fi <- mi_ccw(imp, "id", "time", "event", "treat_time", grace = 1, times = 3,
               weight_formula = ~x, R = 10, seed = 1)
  expect_equal(attr(fi, "m"), 2)
  d1 <- mice::complete(imp, 1)
  d1$treat_time <- d$treat_time
  one <- mi_ccw(d1, "id", "time", "event", "treat_time", grace = 1, times = 3,
                weight_formula = ~x, se = "none")
  pi <- attr(fi, "per_imputation")
  expect_equal(pi[["risk_difference@3"]][1], one$estimates$estimate[3], tolerance = 1e-10)
  expect_equal(fi$estimates$estimate[3], mean(pi[["risk_difference@3"]]), tolerance = 1e-10)
  expect_true(all(is.finite(fi$estimates$std.error)))
  skip_if_not_installed("ggplot2")
  expect_s3_class(plot(fi), "ggplot")
})

test_that("bad input is refused", {
  d <- ccw_sim(100)
  expect_error(mi_ccw(d, "id", "time", "event", "treat_time", grace = -1, times = 1), "grace")
  expect_error(mi_ccw(d, "id", "time", "event", "treat_time", grace = 1, times = 0), "positive")
  expect_error(mi_ccw(d, "id", "time", "event", "treat_time", grace = 1, times = 1,
                      weight_formula = y ~ x), "one-sided")
  expect_error(mi_ccw(d, "id", "time", "event", "treat_time", grace = 1, times = 1,
                      trim = 0.2), "trim")
  bad <- d
  bad$id[2] <- 1
  expect_error(mi_ccw(bad, "id", "time", "event", "treat_time", grace = 1, times = 1), "unique")
  bad <- d
  bad$event[1] <- 2
  expect_error(mi_ccw(bad, "id", "time", "event", "treat_time", grace = 1, times = 1), "0/1")
  expect_error(mi_ccw(d, "id", "time", "event", "treat_time", grace = 1, times = 50),
               "beyond")
  # follow-up exists but no clone of a strategy reaches the time
  late <- d
  late$treat_time <- 0
  expect_error(mi_ccw(late, "id", "time", "event", "treat_time", grace = 1, times = 2,
                      se = "none"), "no estimate")
  bad <- d
  bad$x[1] <- NA
  expect_error(mi_ccw(bad, "id", "time", "event", "treat_time", grace = 1, times = 1,
                      weight_formula = ~x), "Impute")
})
