test_that("mi_risk_table() counts patients at risk, events and censorings", {
  cc <- cohort_cc()
  km <- mi_km(cc, surv_f())
  rt <- mi_risk_table(km, times = c(3, 1))
  expect_identical(names(rt), c("strata", "time", "n.risk", "n.event", "n.censor"))
  for (a in c("0", "1")) {
    for (t in c(1, 3)) {
      d <- cc[cc$treated == as.numeric(a), ]
      r <- rt[rt$strata == a & rt$time == t, ]
      expect_equal(r$n.risk, sum(d$time >= t))
      expect_equal(r$n.event, sum(d$event == 1 & d$time <= t))
      expect_equal(r$n.censor, sum(d$event == 0 & d$time <= t))
    }
  }
  expect_equal(unique(mi_risk_table(km)$time), default_risk_times(km))
})

test_that("weighted numbers at risk are sums of weights", {
  cc <- cohort_cc()
  w <- mi_weight(cc, treated ~ age + sex + diabetes + stage)
  km <- mi_km(w, surv_f())
  rt <- mi_risk_table(km, times = 2)
  ww <- w$weights
  for (a in c(0, 1)) {
    expect_equal(rt$n.risk[rt$strata == as.character(a)],
                 sum(ww[cc$treated == a & cc$time >= 2]))
  }
})

test_that("numbers at risk are averaged over imputations", {
  wimp <- cohort_wimp()
  km <- mi_km(wimp, surv_f())
  rt <- mi_risk_table(km, times = 2)
  per <- vapply(seq_len(2), function(i) {
    d <- MatchThem::complete(wimp, action = i)
    sum(d$weights[d$treated == 1 & d$time >= 2])
  }, numeric(1))
  expect_equal(rt$n.risk[rt$strata == "1"], mean(per))
})

test_that("mi_plot_curve() can add a risk table", {
  skip_if_not_installed("ggplot2")
  km <- mi_km(cohort_cc(), surv_f())
  p0 <- mi_plot_curve(km)
  p1 <- mi_plot_curve(km, risk.table = TRUE, times = c(0, 2, 4))
  expect_s3_class(p1, "ggplot")
  expect_gt(length(p1$layers), length(p0$layers))
  expect_true(any(vapply(p1$layers, function(l) inherits(l$geom, "GeomText"), logical(1))))
  expect_warning(mi_plot_curve(km, times = 1), "only used")
  expect_error(mi_plot_curve(km, risk.table = NA), "risk.table")
  expect_error(mi_risk_table(km, times = "a"), "numeric")
  expect_error(mi_risk_table(list()), "mi_km")
})

test_that("cumulative incidence risk tables count all events", {
  d <- add_status(cohort_cc())
  cif <- mi_cif(d, survival::Surv(time, status) ~ treated, cause = "relapse")
  rt <- mi_risk_table(cif, times = 3)
  expect_equal(rt$n.event[rt$strata == "1"],
               sum(d$treated == 1 & d$status != "censor" & d$time <= 3))
})
