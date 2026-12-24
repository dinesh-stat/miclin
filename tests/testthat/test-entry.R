entry_sim <- function(n = 1200, seed = 3, dependent = FALSE) {
  set.seed(seed)
  if (dependent) {
    t_ev <- stats::rexp(n, 0.3)
    entry <- 0.6 * t_ev * stats::runif(n)
    d <- data.frame(entry = entry, A = stats::rbinom(n, 1, 0.5), time = pmin(t_ev, 10),
                    event = as.integer(t_ev <= 10))
    return(d[d$time > d$entry, ])
  }
  entry <- stats::runif(n, 0, 2)
  A <- stats::rbinom(n, 1, 0.5)
  t_ev <- stats::rexp(n, 0.3 * exp(-0.4 * A))
  d <- data.frame(entry = entry, A = A, t = t_ev)[t_ev > entry, ]
  d$time <- pmin(d$t, d$entry + 4)
  d$event <- as.integer(d$t <= d$entry + 4)
  d
}

test_that("entry gives the counting-process Cox model and Kaplan-Meier curve", {
  d <- entry_sim()
  f <- mi_cox(d, survival::Surv(time, event) ~ A, entry = "entry")
  ref <- survival::coxph(survival::Surv(entry, time, event) ~ A, data = d)
  expect_equal(stats::coef(f$fit), stats::coef(ref))
  km <- mi_km(d, survival::Surv(time, event) ~ A, entry = "entry")
  sf <- survival::survfit(survival::Surv(entry, time, event) ~ A, data = d)
  expect_equal(km$fits[[1]]$surv, sf$surv)
  expect_equal(km$fits[[1]]$n.risk, sf$n.risk)
  # ignoring entry gives a different (biased) curve
  naive <- mi_km(d, survival::Surv(time, event) ~ A)
  expect_false(isTRUE(all.equal(naive$fits[[1]]$n.risk, km$fits[[1]]$n.risk)))
})

test_that("the RMST with entry uses the truncated risk sets", {
  d <- entry_sim()
  r <- mi_rmst(d, survival::Surv(time, event) ~ A, tau = 3, entry = "entry")
  sf <- survival::survfit(survival::Surv(entry, time, event) ~ A, data = d)
  tab <- summary(sf, rmean = 3)$table
  expect_equal(r$estimate[1:2], unname(tab[, "rmean"]))
  # the influence function is the exact derivative with respect to the weights
  dd <- d[1:150, ]
  w <- rep(1, nrow(dd))
  rm <- function(w) {
    f <- survival::survfit(survival::Surv(entry, time, event) ~ 1, data = dd, weights = w)
    summary(f, rmean = 3)$table[["rmean"]]
  }
  num <- vapply(seq_len(nrow(dd)), function(i) {
    w2 <- w
    w2[i] <- w2[i] + 1e-6
    (rm(w2) - rm(w)) / 1e-6
  }, numeric(1))
  ana <- rmst_if_one(dd$time, dd$event, w, 3, entry = dd$entry)
  expect_equal(ana, num, tolerance = 1e-5)
  # with entry 0 for everyone it is the ordinary influence function
  expect_equal(rmst_if_one(dd$time, dd$event, w, 3, entry = rep(0, nrow(dd))),
               rmst_if_one(dd$time, dd$event, w, 3))
})

test_that("conditional Kendall's tau matches tranSurv and the bootstrap", {
  d <- entry_sim(dependent = TRUE)[1:500, ]
  ck <- conditional_kendall(d$entry, d$time, d$event)
  skip_if_not_installed("tranSurv")
  kt <- tranSurv::cKendall(d$entry, d$time, d$event)
  expect_equal(unname(ck[["tau"]]), kt$PE, tolerance = 1e-10)
  skip_on_cran()
  set.seed(9)
  b <- replicate(150, {
    i <- sample(nrow(d), replace = TRUE)
    conditional_kendall(d$entry[i], d$time[i], d$event[i])[["tau"]]
  })
  expect_true(abs(ck[["se"]] / stats::sd(b) - 1) < 0.25)
  # chunks do not change the result
  expect_equal(conditional_kendall(d$entry, d$time, d$event, chunk = 37), ck)
})

test_that("dependence gives a warning; independence does not", {
  dep <- entry_sim(dependent = TRUE)
  expect_warning(mi_km(dep, survival::Surv(time, event) ~ 1, entry = "entry"),
                 class = "miclin_quasi_dependence")
  ind <- entry_sim()
  expect_no_warning(km <- mi_km(ind, survival::Surv(time, event) ~ A, entry = "entry"))
  qi <- mi_quasi_independence(ind, survival::Surv(time, event) ~ 1, "entry")
  expect_true(qi$p.value > 0.05)
  expect_message(utils::capture.output(print(qi)), "No evidence")
  # sampling a large cohort keeps the random stream
  set.seed(4)
  before <- .Random.seed
  qs <- mi_quasi_independence(ind, survival::Surv(time, event) ~ 1, "entry", max_n = 100)
  expect_identical(.Random.seed, before)
  expect_equal(qs$n, 100)
  # imputed data are pooled
  ind$A[1:30] <- NA
  imp <- suppressWarnings(mice::mice(ind[, c("entry", "A", "time", "event")], m = 2,
                                     maxit = 1, printFlag = FALSE, seed = 1))
  fi <- mi_cox(imp, survival::Surv(time, event) ~ A, entry = "entry")
  expect_s3_class(fi, "mi_pooled")
})

test_that("bad entry input is refused", {
  d <- entry_sim(200)
  expect_error(mi_cox(d, survival::Surv(entry, time, event) ~ A, entry = "entry"),
               "already has a start")
  bad <- d
  bad$entry[1] <- bad$time[1] + 1
  expect_error(mi_km(bad, survival::Surv(time, event) ~ 1, entry = "entry"), "before the end")
  expect_error(mi_km(d, survival::Surv(time, event) ~ 1, entry = "nope"), "nope")
  expect_error(mi_cox(d, event ~ A, entry = "entry"), "Surv")
})
