test_that("ESS is positive and at most n in each arm", {
  cc <- cohort_cc()
  w <- mi_weight(cc, ps_formula())
  e <- mi_ess(w)
  expect_named(e, c("imputation", "arm", "n", "n_kept", "ess"))
  expect_true(all(e$ess > 0 & e$ess <= e$n + 1e-8))
  ei <- mi_ess(cohort_wimp())
  expect_true("mean" %in% ei$imputation)
  expect_true(all(ei$ess > 0 & ei$ess <= ei$n + 1e-8))
})

test_that("mi_balance and tbl_balance give one row per covariate", {
  cc <- cohort_cc()
  w <- mi_weight(cc, ps_formula())
  b <- mi_balance(w)
  expect_s3_class(b, "mi_balance")
  tb <- tbl_balance(b)
  expect_s3_class(tb, "tbl_balance")
  expect_s3_class(tb, "gtsummary")
  bal <- b$Balance[b$Balance$Type != "Distance", ]
  expect_equal(nrow(tb$table_body), nrow(bal))
  expect_true(all(c("smd_un", "smd_adj", "balanced") %in% names(tb$table_body)))

  bi <- tbl_balance(mi_balance(cohort_wimp()))
  expect_true("smd_max" %in% names(bi$table_body))
  # SMDs by hand: weighted mean difference over the unweighted SD pooled
  # across arms (cobalt's default for the ATE).
  smd <- function(x, wt) {
    t1 <- cc$treated == 1
    sd_p <- sqrt((stats::var(x[t1]) + stats::var(x[!t1])) / 2)
    (stats::weighted.mean(x[t1], wt[t1]) - stats::weighted.mean(x[!t1], wt[!t1])) / sd_p
  }
  tbd <- tb$table_body
  for (v in c("age", "bmi", "egfr", "crp")) {
    expect_equal(tbd$smd_un[tbd$variable == v], smd(cc[[v]], rep(1, nrow(cc))),
                 tolerance = 1e-8, info = v)
    expect_equal(tbd$smd_adj[tbd$variable == v], smd(cc[[v]], w$weights),
                 tolerance = 1e-8, info = v)
  }
  vr <- function(x, wt) {
    t1 <- cc$treated == 1
    wv <- function(z, u) sum(u * (z - stats::weighted.mean(z, u))^2) / (sum(u) - sum(u^2) / sum(u))
    wv(x[t1], wt[t1]) / wv(x[!t1], wt[!t1])
  }
  expect_equal(tbd$vr_adj[tbd$variable == "age"], vr(cc$age, w$weights), tolerance = 1e-8)
  expect_snapshot(snap_layout(tb))
})

test_that("ESS uses the matching weights with ratio and replacement", {
  cc <- cohort_cc()
  m2 <- mi_match(cc, ps_formula(), ratio = 2, replace = TRUE)
  e <- mi_ess(m2)
  d <- MatchIt::match_data(m2)
  kish <- tapply(d$weights, d$treated, function(v) sum(v)^2 / sum(v^2))
  expect_equal(e$ess, unname(as.numeric(kish)), tolerance = 1e-8)
  expect_equal(e$n_kept, as.numeric(table(d$treated)))
  fit <- mi_cox(m2, survival::Surv(time, event) ~ treated)
  expect_match(fit$variance, "clustered on patients")
})

test_that("mi_balance equals cobalt::bal.tab on complete data", {
  cc <- cohort_cc()
  w <- mi_weight(cc, ps_formula())
  b <- mi_balance(w)
  expect_s3_class(b, "mi_balance")
  expect_identical(attr(b, "mi_causal_info")$estimand, "ATE")
  ref <- cobalt::bal.tab(strip_mi_causal(w), stats = "mean.diffs",
                         binary = "std", un = TRUE)$Balance
  expect_equal(b$Balance["age", "Diff.Adj"], ref["age", "Diff.Adj"], tolerance = 1e-10)
  expect_equal(b$Balance["age", "Diff.Un"], ref["age", "Diff.Un"], tolerance = 1e-10)
  expect_error(mi_balance(cc), "mi_match|mi_weight")
})

test_that("tbl_balance summarises imputations and applies the threshold", {
  wi <- cohort_wimp()
  b <- mi_balance(wi)
  tb <- tbl_balance(b)
  across <- b$Balance.Across.Imputations
  across <- across[across$Type != "Distance", ]
  expect_equal(nrow(tb$table_body), nrow(across))
  expect_equal(tb$table_body$smd_adj, across$Mean.Diff.Adj, tolerance = 1e-10)
  expect_equal(tb$table_body$smd_max,
               pmax(abs(across$Min.Diff.Adj), abs(across$Max.Diff.Adj)),
               tolerance = 1e-10)
  strict <- tbl_balance(b, threshold = 1e-6)
  expect_true(any(strict$table_body$balanced == "No"))
  expect_s3_class(tbl_balance(wi), "tbl_balance")
})

test_that("mi_love_plot returns a ggplot with median and range", {
  skip_if_not_installed("ggplot2")
  w <- mi_weight(cohort_cc(), ps_formula())
  expect_s3_class(mi_love_plot(w), "ggplot")
  expect_s3_class(mi_love_plot(mi_balance(w)), "ggplot")
  p <- mi_love_plot(cohort_wimp(), threshold = 0.05, abs = FALSE, order = "alphabetical")
  expect_s3_class(p, "ggplot")
  geoms <- vapply(p$layers, function(l) class(l$geom)[1], character(1))
  expect_true("GeomLinerange" %in% geoms)
  vl <- p$layers[[which(geoms == "GeomVline")[1]]]$data$xintercept
  expect_equal(sort(vl), c(-0.05, 0.05))
  expect_match(p$labels$caption, "m = 2")
  # Points are the median of the absolute SMD over imputations.
  pa <- mi_love_plot(cohort_wimp())
  b <- mi_balance(cohort_wimp(), stats = "mean.diffs")
  per <- vapply(b$Imputation.Balance, function(x) abs(x$Balance["age", "Diff.Adj"]), numeric(1))
  d <- pa$data
  expect_equal(d$smd_median[d$variable == "age" & d$sample == "Adjusted"],
               stats::median(per), tolerance = 1e-10)
  expect_s3_class(ggplot2::autoplot(b), "ggplot")
  expect_error(mi_love_plot(cohort_cc()), "mi_match|mi_weight")
})
