gray_imp <- function() {
  if (is.null(causal_cache$gray_imp)) {
    imp <- cohort_imp()
    st <- add_status(imp$data)$status
    causal_cache$gray_imp <- mice::cbind(imp, data.frame(status = st))
  }
  causal_cache$gray_imp
}

test_that("mi_gray_test() equals cmprsk on complete data", {
  skip_if_not_installed("cmprsk")
  d <- add_status(cohort_cc())
  g <- mi_gray_test(d, survival::Surv(time, status) ~ treated, cause = "death")
  ref <- cmprsk::cuminc(d$time, as.character(d$status), group = d$treated,
                        cencode = "censor")$Tests
  expect_identical(g$cause, c("death", "relapse"))
  expect_equal(g$statistic[1], unname(ref["death", "stat"]))
  expect_equal(g$p.value[1], unname(ref["death", "pv"]))
  expect_equal(g$p.value[2], unname(ref["relapse", "pv"]))
  expect_equal(g$df, c(1, 1))
  expect_s3_class(tidy(g), "tbl_df")
  expect_message(print(g), "Complete data")
  # the default cause is the first level after censoring
  expect_identical(mi_gray_test(d, survival::Surv(time, status) ~ treated)$cause[1], "relapse")
})

test_that("mi_gray_test() pools over imputations with the D2 rule", {
  skip_if_not_installed("cmprsk")
  imp <- gray_imp()
  g <- mi_gray_test(imp, survival::Surv(time, status) ~ smoking, cause = "relapse")
  st <- attr(g, "statistics")
  expect_identical(dim(st), c(2L, 2L))
  for (i in 1:2) {
    d <- mice::complete(imp, i)
    ref <- cmprsk::cuminc(d$time, as.character(d$status), group = d$smoking,
                          cencode = "censor")$Tests
    expect_equal(unname(st["relapse", i]), unname(ref["relapse", "stat"]))
  }
  expect_equal(g$df[1], 2)
  # D2 by hand
  dd <- st["relapse", ]
  r <- (1 + 1 / 2) * stats::var(sqrt(dd))
  stat <- max(0, (mean(dd) / 2 - 3 * r) / (1 + r))
  df2 <- 2^(-3 / 2) * (1 + 1 / r)^2
  expect_equal(g$statistic[1], stat)
  expect_equal(g$p.value[1], stats::pf(stat, 2, df2, lower.tail = FALSE))
  expect_message(print(g), "D2")
})

test_that("tbl_cif() can add Gray's test", {
  skip_if_not_installed("cmprsk")
  d <- add_status(cohort_cc())
  cif <- mi_cif(d, survival::Surv(time, status) ~ treated, cause = "relapse")
  tb <- tbl_cif(cif, times = c(1, 3), add_p = TRUE)
  g <- mi_gray_test(cif)
  expect_equal(tb$table_body$p.value[1], g$p.value[1])
  expect_match(as.character(tb$table_styling$source_note$source_note), "Gray's test")
  imp <- gray_imp()
  cif_mi <- mi_cif(imp, survival::Surv(time, status) ~ treated, cause = "relapse")
  tb2 <- tbl_cif(cif_mi, times = 2, add_p = TRUE)
  expect_match(as.character(tb2$table_styling$source_note$source_note), "D2 rule")
})

test_that("mi_gray_test() refuses weighted data and bad input", {
  skip_if_not_installed("cmprsk")
  d <- add_status(cohort_cc())
  w <- mi_weight(d, treated ~ age + sex + stage)
  expect_error(mi_gray_test(w, survival::Surv(time, status) ~ treated), "no weighted version")
  cif_w <- mi_cif(w, survival::Surv(time, status) ~ treated, cause = "relapse")
  expect_error(mi_gray_test(cif_w), "no weighted version")
  expect_error(tbl_cif(cif_w, times = 1, add_p = TRUE), "no weighted version")
  dw <- d
  dw$w <- 1
  cif_dw <- mi_cif(dw, survival::Surv(time, status) ~ treated, cause = "relapse", weights = "w")
  expect_error(mi_gray_test(cif_dw), "no weighted version")
  f <- survival::Surv(time, status) ~ treated
  expect_error(mi_gray_test(d, survival::Surv(time, status) ~ 1), "grouping")
  expect_error(mi_gray_test(d, f, cause = "x"), "must be one of")
  expect_error(mi_gray_test(d, ~ treated), "formula")
  expect_error(mi_gray_test(1, f), "data frame")
  d2 <- d
  d2$status <- as.character(d2$status)
  expect_error(mi_gray_test(d2, f), "must be a factor")
  expect_error(mi_gray_test(d[d$treated == 1, ], f), "two groups")
  km <- mi_km(d, surv_f())
  expect_error(mi_gray_test(km), "mi_cif")
})
