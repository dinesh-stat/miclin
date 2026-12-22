multi_cc <- function() {
  d <- cohort_cc()
  withr::with_seed(8, {
    u <- stats::runif(nrow(d))
  })
  d$arm <- factor(ifelse(d$treated == 1, ifelse(u < 0.5, "A", "B"), "Control"),
                  levels = c("Control", "A", "B"))
  d
}

multi_imp <- function() {
  if (is.null(causal_cache$multi_imp)) {
    imp <- cohort_imp()
    withr::with_seed(8, u <- stats::runif(nrow(imp$data)))
    arm <- factor(ifelse(imp$data$treated == 1, ifelse(u < 0.5, "A", "B"), "Control"),
                  levels = c("Control", "A", "B"))
    causal_cache$multi_imp <- mice::cbind(imp, data.frame(arm = arm))
  }
  causal_cache$multi_imp
}

mf <- function() arm ~ age + sex + diabetes + stage

test_that("mi_weight() weights a multi-arm treatment like WeightIt", {
  d <- multi_cc()
  expect_message(w <- mi_weight(d, mf()), "3 arms")
  ref <- WeightIt::weightit(mf(), data = d, method = "glm", estimand = "ATE",
                            stabilize = TRUE)
  expect_equal(w$weights, ref$weights)
  info <- attr(w, "mi_causal_info")
  expect_true(info$multi)
  expect_identical(info$levels, c("Control", "A", "B"))
  ess <- mi_ess(w)
  expect_identical(sort(ess$arm), c("A", "B", "Control"))
  # ATT with a focal arm
  wt <- suppressMessages(mi_weight(d, mf(), estimand = "ATT", treated_level = "A"))
  ref_t <- WeightIt::weightit(mf(), data = d, method = "glm", estimand = "ATT", focal = "A")
  # the focal arm is the reference level here, so the same multinomial model
  # is fitted with another baseline: equal up to optimiser precision
  expect_equal(wt$weights, ref_t$weights, tolerance = 1e-6)
  expect_true(all(wt$weights[d$arm == "A"] == 1))
})

test_that("outcome models and curves report every arm", {
  d <- multi_cc()
  w <- suppressMessages(mi_weight(d, mf()))
  fit <- mi_cox(w, survival::Surv(time, event) ~ arm)
  s <- summary(fit)
  expect_identical(s$term, c("armA", "armB"))
  ref <- survival::coxph(survival::Surv(time, event) ~ arm, data = d, weights = w$weights,
                         robust = TRUE)
  expect_equal(unname(log(s$HR)), unname(stats::coef(ref)))
  km <- mi_km(w, survival::Surv(time, event) ~ arm)
  expect_length(unique(km$curves$strata), 3L)
  tb <- tbl_km(km, times = c(1, 3))
  expect_false(is.na(tb$table_body$p.value[1]))
  expect_match(mi_report(w, fit), "3 arms")
})

test_that("balance is summarised by the worst pair of arms", {
  d <- multi_cc()
  w <- suppressMessages(mi_weight(d, mf()))
  b <- mi_balance(w)
  expect_true(isTRUE(attr(b, "mi_pairwise_max")))
  pairs <- lapply(b$Pair.Balance, function(p) abs(p$Balance["age", "Diff.Adj"]))
  expect_equal(b$Balance["age", "Diff.Adj"], max(unlist(pairs)))
  tb <- tbl_balance(b)
  expect_match(as.character(tb$table_styling$source_note$source_note), "pairs of arms")
  expect_s3_class(tidy(b), "tbl_df")
  skip_if_not_installed("ggplot2")
  expect_s3_class(mi_love_plot(w), "ggplot")
})

test_that("multi-arm weighting works on imputed data", {
  imp <- multi_imp()
  wi <- suppressMessages(mi_weight(imp, arm ~ age + sex + bmi + diabetes + stage))
  expect_true(attr(wi, "mi_causal_info")$multi)
  fit <- mi_cox(wi, survival::Surv(time, event) ~ arm)
  expect_s3_class(fit, "mi_pooled")
  expect_identical(summary(fit)$term, c("armA", "armB"))
  b <- mi_balance(wi)
  expect_length(b$Imputation.Balance, 2L)
  per <- vapply(1:2, function(i) b$Imputation.Balance[[i]]$Balance["bmi", "Diff.Adj"],
                numeric(1))
  expect_equal(b$Balance.Across.Imputations["bmi", "Max.Diff.Adj"], max(per))
  expect_s3_class(tbl_balance(b), "gtsummary")
  ess <- mi_ess(wi)
  expect_true("mean" %in% ess$imputation)
})

test_that("unsupported multi-arm designs are refused clearly", {
  d <- multi_cc()
  expect_error(mi_match(d, mf()), "binary")
  expect_error(suppressMessages(mi_weight(d, mf(), estimand = "ATO")), "ATE")
  expect_error(suppressMessages(mi_weight(d, mf(), estimand = "ATT")), "focal")
  expect_error(suppressMessages(mi_weight(d, mf(), restrict = "crump")), "restrict")
  expect_error(suppressMessages(mi_weight(d, mf(), treated_level = "Z")), "treated_level")
  w <- suppressMessages(mi_weight(d, mf()))
  expect_error(mi_overlap(w), "binary treatments only")
  expect_error(mi_rmst(w, survival::Surv(time, event) ~ arm, tau = 3), "binary treatments only")
  expect_error(mi_surv_contrast(w, survival::Surv(time, event) ~ arm, times = 2),
               "binary treatments only")
  skip_if_not_installed("ggplot2")
  expect_error(mi_ps_plot(w), "binary treatments only")
  d$many <- sample(1:12, nrow(d), replace = TRUE)
  expect_error(mi_weight(d, many ~ age), "3 to 10")
})

test_that("weights of a multi-arm treatment can be trimmed by arm", {
  d <- multi_cc()
  w <- suppressMessages(mi_weight(d, mf(), trim = 0.9))
  for (a in levels(d$arm)) {
    ref <- suppressMessages(mi_weight(d, mf()))
    wa <- ref$weights[d$arm == a]
    expect_lte(max(w$weights[d$arm == a]), stats::quantile(wa[wa > 0], 0.9) + 1e-8)
  }
})

test_that("M-estimation accounts for the multinomial propensity score", {
  skip_if_old_weightit()
  d <- multi_cc()
  w <- suppressMessages(mi_weight(d, mf()))
  fit <- mi_bootstrap(w, survival::Surv(time, event) ~ arm, method = "mestimation")
  expect_identical(tidy(fit)$term, c("armA", "armB"))
  naive <- tidy(mi_cox(w, survival::Surv(time, event) ~ arm))
  expect_equal(tidy(fit)$estimate, naive$estimate, tolerance = 1e-3)
  expect_false(isTRUE(all.equal(tidy(fit)$std.error, naive$std.error)))
})

test_that("mi_bootstrap() refits a multi-arm ATT with its focal arm (V2)", {
  d <- multi_cc()
  wt <- suppressMessages(mi_weight(d, mf(), estimand = "ATT", treated_level = "A",
                                   method = "glm"))
  b <- suppressMessages(mi_bootstrap(wt, survival::Surv(time, event) ~ arm,
                                     method = "bootstrap", R = 20, seed = 1))
  td <- tidy(b)
  expect_true(all(is.finite(td$std.error)))
  expect_true(all(is.finite(td$p.value)))
})

test_that("mi_bootstrap() stops when every resample fails (V2)", {
  d <- multi_cc()
  w <- suppressMessages(mi_weight(d, mf()))
  info <- attr(w, "mi_causal_info")
  info$method <- "not-a-method"
  attr(w, "mi_causal_info") <- info
  expect_error(suppressMessages(mi_bootstrap(w, survival::Surv(time, event) ~ arm,
                                             method = "bootstrap", R = 5, seed = 1)),
               "resamples failed")
})

test_that("the multi-arm variance ratio is the one farthest from 1 (V4)", {
  b <- list(Pair.Balance = lapply(c(0.712, 0.743, 1.045), function(v) {
    list(Balance = data.frame(Type = "Contin.", Diff.Adj = 0.05, V.Ratio.Adj = v,
                              row.names = "age"))
  }))
  out <- flatten_pair_balance(b)
  expect_equal(out$Balance["age", "V.Ratio.Adj"], 0.712)
  b$Pair.Balance[[1]]$Balance$V.Ratio.Adj <- 1.5
  expect_equal(flatten_pair_balance(b)$Balance["age", "V.Ratio.Adj"], 1.5)
  d <- multi_cc()
  w <- suppressMessages(mi_weight(d, mf()))
  real <- mi_balance(w)
  vr <- vapply(real$Pair.Balance, function(p) p$Balance["age", "V.Ratio.Adj"], numeric(1))
  expect_equal(real$Balance["age", "V.Ratio.Adj"], unname(vr[which.max(pmax(vr, 1 / vr))]))
})

test_that("a multi-arm ATT compares every arm with the focal arm (V5)", {
  d <- multi_cc()
  wt <- suppressMessages(mi_weight(d, mf(), estimand = "ATT", treated_level = "A"))
  expect_identical(attr(wt, "mi_causal_info")$levels[1], "A")
  fit <- mi_cox(wt, survival::Surv(time, event) ~ arm)
  expect_setequal(tidy(fit)$term, c("armControl", "armB"))
  expect_identical(fit$reference, "A")
  msgs <- capture_messages(utils::capture.output(print(fit)))
  expect_true(any(grepl("reference arm", msgs) & grepl("A", msgs)))
  # the regression table, the report and a bootstrap name the reference arm
  tb <- gtsummary::tbl_regression(fit)
  expect_match(paste(tb$table_styling$source_note$source_note, collapse = " "),
               "reference arm A")
  expect_match(mi_report(wt, fit), "reference arm A")
  bt <- suppressMessages(mi_bootstrap(wt, survival::Surv(time, event) ~ arm,
                                      method = "bootstrap", R = 10, seed = 1))
  expect_identical(bt$reference, "A")
  expect_true(any(grepl("reference arm", capture_messages(utils::capture.output(print(bt))))))
  # weights do not depend on the level order
  ref <- WeightIt::weightit(mf(), data = d, estimand = "ATT", focal = "A")
  expect_equal(unname(wt$weights), unname(ref$weights), tolerance = 1e-6)
  # without a focal arm the first level stays the reference
  we <- suppressMessages(mi_weight(d, mf()))
  expect_identical(mi_cox(we, survival::Surv(time, event) ~ arm)$reference, "Control")
})

test_that("imputed multi-arm variance ratios average each pair first (V4)", {
  tab <- function(v) {
    list(Balance = data.frame(Type = "Contin.", Diff.Un = 0.1, Diff.Adj = 0.05,
                              V.Ratio.Adj = v, row.names = "age"))
  }
  # pair 1: 0.70 then 0.95; pair 2: 1.05 then 1.40
  b <- list(Pair.Balance = list(
    list(Imputation.Balance = list(tab(0.70), tab(0.95))),
    list(Imputation.Balance = list(tab(1.05), tab(1.40)))
  ))
  out <- flatten_pair_balance(b)
  # pair means 0.825 and 1.225; 1/0.825 = 1.21 < 1.225, so pair 2
  expect_equal(out$Balance.Across.Imputations["age", "Mean.V.Ratio.Adj"], 1.225)
  expect_false(isTRUE(all.equal(out$Balance.Across.Imputations["age", "Mean.V.Ratio.Adj"],
                                1.05)))
  # per imputation the worst pair is kept as it is
  expect_equal(out$Imputation.Balance[[1]]$Balance["age", "V.Ratio.Adj"], 0.70)
  expect_equal(out$Imputation.Balance[[2]]$Balance["age", "V.Ratio.Adj"], 1.40)
})
