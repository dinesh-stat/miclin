test_that("numbers at risk equal survfit's, averaged over imputations", {
  cc <- cohort_cc()
  km <- mi_km(cc, surv_f())
  td <- tidy(km, times = c(1, 3))
  ref <- summary(survival::survfit(surv_f(), data = cc), times = c(1, 3))
  expect_equal(td$n.risk, ref$n.risk)
  expect_equal(td$estimate, ref$surv, tolerance = 1e-10)
  wk <- mi_km(cohort_wimp(), surv_f())
  rt <- risk_table(wk, 2)
  per <- vapply(1:2, function(i) {
    d <- causal_data(cohort_wimp(), i)
    sum(d$weights[d$time >= 2 & d$treated == 1])
  }, numeric(1))
  expect_equal(rt$n.risk[rt$strata == "1"], mean(per), tolerance = 1e-8)
})

test_that("mi_km_plot draws the curves and a risk table", {
  skip_if_not_installed("ggplot2")
  km <- mi_km(cohort_cc(), surv_f())
  p <- mi_km_plot(km, times = c(0, 2, 4))
  expect_s3_class(p, "ggplot")
  geoms <- vapply(p$layers, function(l) class(l$geom)[1], character(1))
  expect_true(all(c("GeomRibbon", "GeomStep", "GeomText") %in% geoms))
  txt <- p$layers[[which(geoms == "GeomText")[1]]]$data
  expect_equal(nrow(txt), 6L)
  expect_identical(txt$label[txt$strata == "0" & txt$time == 0],
                   as.character(sum(cohort_cc()$treated == 0)))
  p2 <- mi_km_plot(km, risk_table = FALSE)
  expect_false("GeomText" %in% vapply(p2$layers, function(l) class(l$geom)[1], character(1)))
  expect_s3_class(ggplot2::autoplot(mi_km(cohort_wimp(), surv_f())), "ggplot")
  cif <- mi_cif(add_status(cohort_cc()), survival::Surv(time, status) ~ treated,
                cause = "relapse")
  expect_s3_class(mi_km_plot(cif), "ggplot")
  expect_error(mi_km_plot(1), "mi_km")
  expect_error(mi_km_plot(km, times = "a"), "numeric")
})
