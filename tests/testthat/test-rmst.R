# Influence of each patient on the RMST, from survfit's own infinitesimal
# jackknife (influence.surv) integrated to tau.
survfit_rmst_se <- function(f, tau) {
  ends <- cumsum(f$strata)
  vapply(seq_along(f$strata), function(k) {
    idx <- (if (k == 1L) 1L else ends[k - 1L] + 1L):ends[k]
    tt <- f$time[idx]
    keep <- tt < tau
    width <- diff(c(tt[keep], tau))
    sqrt(sum((f$influence.surv[[k]][, keep, drop = FALSE] %*% width)^2))
  }, numeric(1))
}

test_that("complete-data RMST is the area under the Kaplan-Meier curve", {
  cc <- cohort_cc()
  r <- mi_rmst(cc, surv_f(), tau = 4)
  expect_s3_class(r, "mi_rmst")
  expect_identical(r$term, c("RMST 0", "RMST 1", "1 vs 0"))
  area <- function(d, tau) {
    f <- survival::survfit(survival::Surv(time, event) ~ 1, data = d)
    t <- c(0, f$time[f$time < tau], tau)
    s <- c(1, f$surv[f$time < tau])
    sum(diff(t) * s)
  }
  a0 <- area(cc[cc$treated == 0, ], 4)
  a1 <- area(cc[cc$treated == 1, ], 4)
  expect_equal(r$estimate[1:2], c(a0, a1), tolerance = 1e-10)
  expect_equal(r$estimate[3], a1 - a0, tolerance = 1e-10)
  ref <- summary(survival::survfit(surv_f(), data = cc), rmean = 4)$table
  expect_equal(r$std.error[1:2], unname(ref[, "se(rmean)"]), tolerance = 1e-10)
  expect_equal(r$std.error[3], sqrt(sum(ref[, "se(rmean)"]^2)), tolerance = 1e-10)
  expect_equal(r$p.value[3], 2 * stats::pnorm(-abs(r$estimate[3] / r$std.error[3])))
  expect_true(all(is.na(r$p.value[1:2])))
})

test_that("pooled RMST follows Rubin's rules over imputations", {
  wi <- cohort_wimp()
  r <- mi_rmst(wi, surv_f(), tau = 3)
  per <- lapply(1:2, function(i) {
    d <- causal_data(wi, i)
    f <- survival::survfit(surv_f(), data = d, weights = weights, robust = TRUE,
                           influence = TRUE)
    list(tab = summary(f, rmean = 3)$table, se = survfit_rmst_se(f, 3))
  })
  q <- vapply(per, function(t) t$tab[2, "rmean"] - t$tab[1, "rmean"], numeric(1))
  u <- vapply(per, function(t) sum(t$se^2), numeric(1))
  pl <- mice::pool.scalar(q, u, n = Inf)
  expect_equal(r$estimate[3], pl$qbar, tolerance = 1e-10)
  expect_equal(r$std.error[3], sqrt(pl$t), tolerance = 1e-10)
  expect_output(print(r), "vs")
  expect_s3_class(tidy(r), "tbl_df")
  overall <- mi_rmst(cohort_cc(), survival::Surv(time, event) ~ 1, tau = 3)
  expect_identical(overall$term, "RMST Overall")
})

test_that("mi_rmst refuses tau beyond the follow-up of any arm", {
  cc <- cohort_cc()
  expect_error(mi_rmst(cc, surv_f(), tau = -1), "tau")
  expect_error(mi_rmst(cc, surv_f(), tau = 100), "beyond the follow-up")
  # One arm with short follow-up: tau inside the other arm's follow-up is
  # still refused (it would be extrapolated in the short arm).
  short <- cc
  short$time[short$treated == 1] <- pmin(short$time[short$treated == 1], 2)
  last1 <- max(short$time[short$treated == 1])
  last0 <- max(short$time[short$treated == 0])
  expect_gt(last0, 3)
  expect_error(mi_rmst(short, surv_f(), tau = 3), "beyond the follow-up")
  expect_message(r <- mi_rmst(short, surv_f()), "Using `tau = 2`")
  expect_equal(attr(r, "tau"), last1)
  ok <- mi_rmst(short, surv_f(), tau = 1.5)
  expect_equal(attr(ok, "tau"), 1.5)
})

test_that("the default tau is the smallest per-arm follow-up over imputations", {
  wi <- cohort_wimp()
  lasts <- vapply(1:2, function(i) {
    d <- causal_data(wi, i)
    min(tapply(d$time[d$weights > 0], d$treated[d$weights > 0], max))
  }, numeric(1))
  expect_message(r <- mi_rmst(wi, surv_f()), "tau")
  expect_equal(attr(r, "tau"), min(lasts))
  expect_error(mi_rmst(wi, surv_f(), tau = min(lasts) + 0.01), "beyond")
})

test_that("weighted RMST standard errors do not depend on the scale of the weights (I8)", {
  cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
  set.seed(1)
  cc$w <- stats::runif(nrow(cc), 0.5, 2)
  r1 <- mi_rmst(cc, survival::Surv(time, event) ~ treated, tau = 5, weights = "w")
  cc$w <- cc$w * 3.7
  r2 <- mi_rmst(cc, survival::Surv(time, event) ~ treated, tau = 5, weights = "w")
  expect_equal(r2$estimate, r1$estimate, tolerance = 1e-10)
  expect_equal(r2$std.error, r1$std.error, tolerance = 1e-10)
  f <- survival::survfit(survival::Surv(time, event) ~ treated, data = cc, weights = w,
                         robust = TRUE, influence = TRUE)
  expect_equal(r1$std.error[1:2], survfit_rmst_se(f, 5), tolerance = 1e-8)
})

test_that("matched RMST standard errors are clustered on matched sets", {
  cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
  m <- mi_match(cc, treated ~ age + sex + diabetes + stage)
  r <- mi_rmst(m, survival::Surv(time, event) ~ treated, tau = 5)
  d <- causal_data(m, 1)
  f <- survival::survfit(survival::Surv(time, event) ~ treated, data = d, weights = weights,
                         robust = TRUE, cluster = subclass, influence = TRUE)
  expect_equal(r$std.error[1:2], survfit_rmst_se(f, 5), tolerance = 1e-8)
})

test_that("weighted RMST standard error is close to a bootstrap that refits the PS", {
  skip_on_cran()
  cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
  fml <- survival::Surv(time, event) ~ treated
  w <- suppressMessages(mi_weight(cc, treated ~ age + sex + diabetes + stage))
  r <- mi_rmst(w, fml, tau = 5)
  set.seed(42)
  boot <- replicate(200, {
    b <- cc[sample.int(nrow(cc), replace = TRUE), ]
    b$id <- seq_len(nrow(b))
    wb <- suppressMessages(mi_weight(b, treated ~ age + sex + diabetes + stage))
    mi_rmst(wb, fml, tau = 5)$estimate[3]
  })
  ratio <- r$std.error[3] / stats::sd(boot)
  expect_gt(ratio, 0.8)
  expect_lt(ratio, 1.5)
})
