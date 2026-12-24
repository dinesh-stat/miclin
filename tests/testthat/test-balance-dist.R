bd_cc <- function() miclin_cohort[stats::complete.cases(miclin_cohort), ]

test_that("KS statistics equal cobalt's for weighting and matching", {
  cc <- bd_cc()
  w <- mi_weight(cc, treated ~ age + sex + bmi + stage)
  db <- mi_dist_balance(w)
  bt <- cobalt::bal.tab(w, stats = "ks.statistics", un = TRUE, binary = "raw")$Balance
  expect_equal(db$ks_after, bt[db$covariate, "KS.Adj"], tolerance = 1e-10)
  expect_equal(db$ks_before, bt[db$covariate, "KS.Un"], tolerance = 1e-10)
  mt <- mi_match(cc, treated ~ age + sex + bmi + stage)
  dm <- mi_dist_balance(mt)
  bm <- cobalt::bal.tab(mt, stats = "ks.statistics", un = TRUE, binary = "raw")$Balance
  expect_equal(dm$ks_after, bm[dm$covariate, "KS.Adj"], tolerance = 1e-10)
  # for a binary covariate both statistics are the difference in proportions
  expect_equal(db$ecdf_mean_after[db$covariate == "sex_Male"],
               db$ks_after[db$covariate == "sex_Male"] / 2, tolerance = 1e-10)
  expect_message(utils::capture.output(print(db)), "Kolmogorov")
  # a hand weighted ECDF difference
  set.seed(1)
  v <- stats::rnorm(50)
  t <- rep(0:1, 25)
  ww <- stats::runif(50)
  grid <- sort(unique(v))
  f <- function(a) vapply(grid, function(g) sum(ww[t == a & v <= g]) / sum(ww[t == a]), 1)
  expect_equal(weighted_ks(v, t, ww), max(abs(f(1) - f(0))))
})

test_that("weighted c-statistics equal pROC on replicated data", {
  skip_if_not_installed("pROC")
  cc <- bd_cc()
  w <- mi_weight(cc, treated ~ age + sex + bmi + stage)
  p <- ps_parts(w)[[1]]
  plain <- pROC::auc(pROC::roc(p$treated, p$ps, quiet = TRUE, direction = "<"))
  expect_equal(weighted_auc(p$ps, p$treated, rep(1, length(p$ps))), as.numeric(plain))
  set.seed(2)
  k <- sample(1:3, length(p$ps), TRUE)
  r <- rep(seq_along(p$ps), k)
  rep_auc <- pROC::auc(pROC::roc(p$treated[r], p$ps[r], quiet = TRUE, direction = "<"))
  expect_equal(weighted_auc(p$ps, p$treated, k), as.numeric(rep_auc))
  o <- mi_overlap(w)
  expect_equal(o$per_imputation$cstat, as.numeric(plain))
  expect_true(abs(o$cstat_weighted - 0.5) < abs(o$cstat$estimate - 0.5))
  expect_message(utils::capture.output(print(o)), "Weighted c-statistic")
  # the weighted ROC curve ends at (1, 1) and its area matches the AUC
  fpr <- seq(0, 1, by = 0.001)
  roc <- weighted_roc(p$ps, p$treated, p$weights, fpr)
  expect_equal(roc[length(roc)], 1)
  expect_equal(sum(roc[-1] * diff(fpr)), weighted_auc(p$ps, p$treated, p$weights),
               tolerance = 0.01)
})

test_that("calibration bins and coefficients are computed by hand", {
  cc <- bd_cc()
  w <- mi_weight(cc, treated ~ age + sex + bmi + stage)
  cal <- mi_ps_calibration(w, bins = 5)
  p <- ps_parts(w)[[1]]
  g <- cut(p$ps, unique(stats::quantile(p$ps, seq(0, 1, 0.2))), include.lowest = TRUE,
           right = FALSE)
  expect_equal(cal$bins$observed, as.numeric(tapply(p$treated, g, mean)))
  expect_equal(cal$bins$predicted, as.numeric(tapply(p$ps, g, mean)))
  # a logistic propensity model is calibrated in the large by construction
  expect_equal(cal$calibration$intercept, 0, tolerance = 1e-6)
  expect_equal(cal$calibration$slope, 1, tolerance = 1e-6)
  expect_message(utils::capture.output(print(cal)), "calibration")
})

test_that("prognostic score balance matches cobalt with the score as a covariate", {
  cc <- bd_cc()
  for (est in c("ATE", "ATT")) {
    w <- mi_weight(cc, treated ~ age + sex + bmi + stage, estimand = est)
    pb <- mi_prognostic_balance(w, survival::Surv(time, event) ~ age + sex + bmi + stage)
    d <- causal_data(w, 1, all = TRUE)
    ctrl <- d[d$treated == 0, ]
    fit <- survival::coxph(survival::Surv(time, event) ~ age + sex + bmi + stage, data = ctrl)
    score <- stats::predict(fit, newdata = d, type = "lp", reference = "zero")
    bt <- cobalt::bal.tab(w, addl = data.frame(prog = score), un = TRUE, binary = "std")$Balance
    expect_equal(pb$smd_after[1], bt["prog", "Diff.Adj"], tolerance = 1e-8)
    expect_equal(pb$smd_before[1], bt["prog", "Diff.Un"], tolerance = 1e-8)
    expect_equal(pb$smd_after[pb$variable == "age"], bt["age", "Diff.Adj"], tolerance = 1e-8)
    expect_equal(pb$smd_after[pb$variable == "sex_Male"], bt["sex_Male", "Diff.Adj"],
                 tolerance = 1e-8)
  }
  lg <- mi_prognostic_balance(w, event ~ age + sex)
  expect_identical(attr(lg, "family"), "logistic")
  ln <- mi_prognostic_balance(w, bmi ~ age + sex)
  expect_identical(attr(ln, "family"), "linear")
  expect_message(utils::capture.output(print(lg)), "logistic")
  expect_error(mi_prognostic_balance(w, event ~ treated + age), "must not be")
})

test_that("imputed data are averaged and the plots and ESS header are built", {
  skip_if_not_installed("ggplot2")
  imp <- suppressWarnings(mice::mice(miclin_cohort[, c("treated", "age", "sex", "bmi", "stage",
                                                       "time", "event")],
                                     m = 2, maxit = 1, printFlag = FALSE, seed = 1))
  w <- mi_weight(imp, treated ~ age + sex + bmi + stage)
  db <- mi_dist_balance(w)
  per <- vapply(1:2, function(i) {
    d <- causal_data(w, i, all = TRUE)
    weighted_ks(d$bmi, d$treated, d$weights)
  }, numeric(1))
  expect_equal(db$ks_after[db$covariate == "bmi"], mean(per))
  expect_equal(db$ks_after_max[db$covariate == "bmi"], max(per))
  for (ty in c("ecdf", "qq", "mirror")) expect_s3_class(mi_plot_dist(w, type = ty), "ggplot")
  expect_s3_class(mi_roc_plot(w), "ggplot")
  expect_s3_class(mi_ess_plot(w), "ggplot")
  expect_s3_class(plot(mi_ps_calibration(w)), "ggplot")
  expect_error(mi_plot_dist(w, covariates = "sex"), "No continuous")
  pb <- mi_prognostic_balance(w, survival::Surv(time, event) ~ age + bmi)
  expect_equal(attr(pb, "m"), 2)
  skip_if_not_installed("survey")
  skip_if(svy_stack_broken())
  t1 <- tbl_summary_mi(w, by = "treated", include = c("age", "sex"))
  hdr <- t1$table_styling$header
  e <- mi_ess(w)
  e <- e[e$imputation == "mean", ]
  expect_true(all(grepl("ESS = ", hdr$label[hdr$column %in% c("stat_1", "stat_2")])))
  expect_true(grepl(paste0("ESS = ", gtsummary::style_number(e$ess[e$arm == "1"])),
                    hdr$label[hdr$column == "stat_2"]))
})
