# Input validation found by the independent review.

val_cc <- function() {
  cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
  rownames(cc) <- NULL
  cc
}
surv_tr <- function() survival::Surv(time, event) ~ treated

test_that("survival times must be positive and finite (S1)", {
  cc <- val_cc()
  bad <- cc
  bad$time[1] <- 0
  expect_error(mi_cox(bad, surv_tr()), "positive and finite")
  # V8: a zero time suggests a small floor
  expect_error(mi_cox(bad, surv_tr()), "small positive floor")
  expect_error(mi_km(bad, surv_tr()), "positive and finite")
  bad$time[1] <- -1
  expect_error(mi_cox(bad, surv_tr()), "zero or negative")
  bad$time[1] <- Inf
  expect_error(mi_cox(bad, surv_tr()), "non-finite")
})

test_that("rows dropped for missing values are reported and n is the analysed n (S2, C1)", {
  cc <- val_cc()
  cc$age[1:3] <- NA
  expect_message(fit <- mi_cox(cc, survival::Surv(time, event) ~ treated + age),
                 "3 rows with missing values")
  expect_equal(fit$n, nrow(cc) - 3)
  expect_equal(fit$n, fit$fit$n)
  cc$time[4] <- NA
  expect_message(mi_km(cc, surv_tr()), "1 row with missing values")
  expect_no_message(mi_cox(val_cc(), surv_tr()))
})

test_that("a factor event gives a clear error (S3-fac)", {
  cc <- val_cc()
  cc$event <- factor(cc$event, labels = c("alive", "dead"))
  expect_error(mi_cox(cc, surv_tr()), "Code it 0/1")
  expect_error(mi_km(cc, surv_tr()), "Code it 0/1")
})

test_that("censoring must be the first level of a competing-risk status (S10)", {
  cc <- val_cc()
  cc$status <- factor(ifelse(cc$event == 1, "death", "censored"),
                      levels = c("death", "censored"))
  fml <- survival::Surv(time, status) ~ treated
  expect_error(mi_cif(cc, fml, cause = "death"), "must be censoring")
  expect_error(mi_finegray(cc, fml, cause = "death"), "must be censoring")
  skip_if_not_installed("cmprsk")
  expect_error(mi_gray_test(cc, fml), "must be censoring")
  cc$status <- stats::relevel(cc$status, "censored")
  expect_error(mi_cif(cc, fml, cause = "censored"), "must be one of")
  expect_s3_class(mi_cif(cc, fml, cause = "death"), "mi_curve")
})

test_that("an arm with zero total weight is an error (W2)", {
  cc <- val_cc()
  cc$w <- ifelse(cc$treated == 1, 0, 1)
  expect_error(mi_cox(cc, surv_tr(), weights = "w"), "all zero for")
  expect_error(mi_km(cc, surv_tr(), weights = "w"), "all zero for")
})

test_that("no events in an arm is not estimable; few events warn (S5, G6)", {
  cc <- val_cc()
  cc$event[cc$treated == 1] <- 0L
  w <- capture_warnings(fit <- mi_cox(cc, surv_tr()))
  expect_true(any(grepl("not estimable", w)))
  expect_true(is.na(tidy(fit)$estimate[1]))
  expect_true(is.na(summary(fit)$HR[1]))
  expect_message(utils::capture.output(print(fit)), "Not estimable")
  few <- val_cc()
  idx <- which(few$treated == 1 & few$event == 1)
  few$event[idx[-(1:3)]] <- 0L
  expect_warning(mi_cox(few, surv_tr()), "Fewer than 5 events")
  # g-computation and AIPW
  cc$y <- cc$event
  expect_warning(g <- mi_gcomp(cc, y ~ treated + age, treatment = "treated"),
                 "not estimable")
  expect_true(all(is.na(g$estimate)))
  expect_warning(a <- mi_aipw(cc, y ~ treated + age, treated ~ age, treatment = "treated"),
                 "not estimable")
  expect_true(all(is.na(a$estimate)))
})

test_that("g-computation passes on separation warnings of the glm (S5)", {
  cc <- val_cc()
  cc$y <- as.integer(cc$age > 70)
  w <- capture_warnings(mi_gcomp(cc, y ~ treated + age, treatment = "treated"))
  expect_true(any(grepl("separation", w)))
})

test_that("propensity score covariates are checked (C2, C3, C5)", {
  cc <- val_cc()
  cc$allna <- NA_real_
  expect_error(mi_weight(cc, treated ~ age + allna), "missing for every patient")
  cc$const <- 1
  expect_message(w <- mi_weight(cc, treated ~ age + const), "Dropped constant")
  expect_identical(all.vars(causal_info(w)$formula[[3]]), "age")
  expect_error(suppressMessages(mi_weight(cc, treated ~ const)), "All propensity score")
  ext <- cc
  ext$treated <- as.integer(ext$age > stats::median(ext$age))
  ext$treated[1:2] <- 1L - ext$treated[1:2]
  w <- capture_warnings(suppressMessages(mi_weight(ext, treated ~ age)))
  expect_true(any(grepl("below 0.01 or above 0.99", w)))
})

test_that("duplicated ids give a warning (C8)", {
  d <- miclin_cohort
  d$id[2] <- d$id[1]
  expect_warning(
    suppressMessages(mi_impute(d, treatment = "treated", time = "time", event = "event",
                               id = "id", m_rule = "fixed", m = 1, maxit = 1, seed = 1,
                               check = FALSE)),
    "duplicated"
  )
})

test_that("mi_impute(seed =) leaves the global random number stream alone (M7)", {
  set.seed(99)
  before <- .Random.seed
  suppressMessages(mi_impute(miclin_cohort, m_rule = "fixed", m = 1, maxit = 1, seed = 1,
                             check = FALSE))
  expect_identical(.Random.seed, before)
  old <- .Random.seed
  rm(".Random.seed", envir = globalenv())
  suppressMessages(mi_impute(miclin_cohort, m_rule = "fixed", m = 1, maxit = 1, seed = 1,
                             check = FALSE))
  expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
  assign(".Random.seed", old, envir = globalenv())
})

test_that("an entirely missing variable is an error before imputing (M4)", {
  d <- miclin_cohort
  d$allna <- NA_real_
  expect_error(
    suppressMessages(mi_impute(d, m_rule = "fixed", m = 1, seed = 1, check = FALSE)),
    "missing for every row"
  )
})

test_that("a single imputation works after matching and weighting (M1)", {
  imp1 <- suppressMessages(mi_impute(miclin_cohort, treatment = "treated", time = "time",
                                     event = "event", id = "id", m_rule = "fixed", m = 1,
                                     maxit = 2, seed = 1, check = FALSE))
  for (obj in list(suppressMessages(mi_weight(imp1, treated ~ age + sex + bmi)),
                   suppressMessages(mi_match(imp1, treated ~ age + sex + bmi)))) {
    fit <- mi_cox(obj, surv_tr())
    expect_true(is.finite(tidy(fit)$estimate[1]))
    expect_s3_class(mi_km(obj, surv_tr()), "mi_curve")
    expect_s3_class(mi_rmst(obj, surv_tr(), tau = 3), "mi_rmst")
    expect_s3_class(mi_balance(obj), "mi_balance")
  }
})

test_that("only the terms of a non-estimable variable are blanked (V3)", {
  cc <- val_cc()
  cc$stage <- factor(cc$stage, ordered = FALSE)
  cc$event[cc$stage == "IV"] <- 0L
  cc$stage_score <- as.numeric(cc$stage) + stats::rnorm(nrow(cc), 0, 0.1)
  w <- capture_warnings(fit <- mi_cox(cc, survival::Surv(time, event) ~ treated + stage +
                                        stage_score))
  expect_true(any(grepl("not estimable", w)))
  td <- tidy(fit)
  expect_true(all(is.na(td$estimate[startsWith(td$term, "stage") &
                                     td$term != "stage_score"])))
  expect_true(is.finite(td$estimate[td$term == "stage_score"]))
  expect_true(is.finite(td$estimate[td$term == "treated"]))
  ref <- stats::coef(suppressWarnings(survival::coxph(
    survival::Surv(time, event) ~ treated + stage + stage_score, data = cc)))
  expect_equal(log(td$estimate[td$term == "stage_score"]), unname(ref["stage_score"]),
               tolerance = 1e-8)
})

test_that("not-estimable blanking uses the term map on every path (V3)", {
  mk <- function(d) {
    d$stage <- factor(d$stage, ordered = FALSE)
    d$stage_score <- as.numeric(d$stage) + stats::rnorm(nrow(d), 0, 0.1)
    d
  }
  set.seed(4)
  cc <- mk(val_cc())
  cc$event[cc$stage == "IV"] <- 0L
  f <- survival::Surv(time, event) ~ treated + stage + stage_score
  check_fit <- function(fit) {
    expect_false(is.null(fit$term_vars))
    td <- tidy(fit)
    expect_true(is.na(td$estimate[td$term == "stageIV"]))
    expect_true(is.finite(td$estimate[td$term == "stage_score"]))
  }
  # weighted
  w <- suppressMessages(mi_weight(cc, treated ~ age + sex))
  suppressWarnings(check_fit(mi_cox(w, f)))
  # imputed
  d <- mk(miclin_cohort)
  d$event[d$stage == "IV"] <- 0L
  imp <- suppressMessages(suppressWarnings(mi_impute(
    d[, c("id", "age", "bmi", "stage", "stage_score", "treated", "time", "event")],
    suppressMessages(mi_recommend(d[, c("id", "age", "bmi", "stage", "stage_score",
                                        "treated", "time", "event")],
                                  treatment = "treated", time = "time", event = "event",
                                  id = "id", m_rule = "fixed", m = 2)),
    maxit = 2, seed = 1, check = FALSE)))
  suppressWarnings(check_fit(mi_cox(imp, f)))
  # Fine-Gray
  cs <- add_status(cc)
  cs$status[cs$stage == "IV" & cs$status == "relapse"] <- "censor"
  suppressWarnings(check_fit(mi_finegray(
    cs, survival::Surv(time, status) ~ treated + stage + stage_score, cause = "relapse")))
  # without a map: levels are used, and with nothing known the prefix rule
  expect_identical(not_estimable_terms(c("stageIV", "stage_score"), "stage",
                                       levels = list(stage = c("I", "IV"))),
                   c(TRUE, FALSE))
  expect_identical(not_estimable_terms(c("stageIV", "stage_score"), "stage"),
                   c(TRUE, TRUE))
})
