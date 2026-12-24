cr_f <- function() survival::Surv(time, status) ~ treated

test_that("robust results equal the existing weighted estimators", {
  cc <- add_status(cohort_cc())
  w <- mi_weight(cc, treated ~ age + sex + stage)
  r <- mi_weighted_cr(w, cr_f(), cause = "relapse", times = c(1, 3))
  sc <- mi_surv_contrast(w, cr_f(), times = c(1, 3), type = "cif", cause = "relapse")
  dif <- r$cif[r$cif$term == "difference", ]
  expect_equal(dif$estimate, sc$estimate, tolerance = 1e-10)
  expect_equal(dif$std.error, sc$std.error, tolerance = 1e-8)
  cs <- suppressMessages(mi_cox(w, survival::Surv(time, status == "relapse") ~ treated))
  fg <- suppressMessages(mi_finegray(w, cr_f(), cause = "relapse"))
  hr <- r$hazard_ratios
  expect_equal(hr$estimate[1], exp(unname(stats::coef(cs$fit))), tolerance = 1e-8)
  expect_equal(hr$std.error[1], sqrt(stats::vcov(cs$fit)[1, 1]), tolerance = 1e-8)
  expect_equal(hr$estimate[2], exp(unname(stats::coef(fg$fit))), tolerance = 1e-8)
  expect_equal(hr$std.error[2], sqrt(stats::vcov(fg$fit)[1, 1]), tolerance = 1e-8)
  # ratio: delta method from the two incidences
  inc <- function(term, t) r$cif$estimate[r$cif$term == term & r$cif$time == t]
  expect_equal(r$cif$estimate[r$cif$term == "ratio"],
               c(inc("cif_treated", 1) / inc("cif_control", 1),
                 inc("cif_treated", 3) / inc("cif_control", 3)), tolerance = 1e-8)
  expect_message(utils::capture.output(print(r)), "competing-risks")
  expect_s3_class(tidy(r), "tbl_df")
})

test_that("unweighted incidences equal cmprsk::cuminc", {
  skip_if_not_installed("cmprsk")
  cc <- add_status(cohort_cc())
  r <- mi_weighted_cr(cc, cr_f(), cause = "relapse", times = c(1, 3))
  ci <- cmprsk::cuminc(cc$time, as.integer(cc$status) - 1L, cc$treated)
  tp <- cmprsk::timepoints(ci, c(1, 3))$est
  expect_equal(r$cif$estimate[r$cif$term == "cif_control"], unname(tp["0 1", ]),
               tolerance = 1e-8)
  expect_equal(r$cif$estimate[r$cif$term == "cif_treated"], unname(tp["1 1", ]),
               tolerance = 1e-8)
})

test_that("matched pairs enter the variance of the difference", {
  cc <- add_status(cohort_cc())
  mt <- mi_match(cc, treated ~ age + sex + stage)
  r <- mi_weighted_cr(mt, cr_f(), cause = "relapse", times = 3)
  # by hand: influence values per arm summed over matched sets
  d <- causal_data(mt, 1)
  infl <- function(a) {
    da <- d[d$treated == a, ]
    da$.pos <- seq_len(nrow(da))
    f <- survival::survfit(survival::Surv(time, status) ~ 1, data = da, weights = weights,
                           id = .pos, influence = TRUE)
    k <- findInterval(3, f$time)
    v <- f$influence.pstate[, k, match("relapse", f$states)]
    s <- tapply(v, da$subclass, sum)
    s[as.character(levels(factor(d$subclass)))]
  }
  i1 <- infl(1)
  i0 <- infl(0)
  i1[is.na(i1)] <- 0
  i0[is.na(i0)] <- 0
  expect_equal(r$cif$std.error[r$cif$term == "difference"], sqrt(sum((i1 - i0)^2)),
               tolerance = 1e-8)
})

test_that("the bootstrap re-estimates the weights and keeps the random stream", {
  skip_on_cran()
  cc <- add_status(cohort_cc())
  w <- mi_weight(cc, treated ~ age + sex + stage)
  set.seed(5)
  before <- .Random.seed
  b <- mi_weighted_cr(w, cr_f(), cause = "relapse", times = 3, se = "bootstrap", R = 40,
                      seed = 1)
  expect_identical(.Random.seed, before)
  r <- mi_weighted_cr(w, cr_f(), cause = "relapse", times = 3)
  expect_equal(b$cif$estimate, r$cif$estimate)
  ratio <- b$cif$std.error / r$cif$std.error
  expect_true(all(ratio > 0.4 & ratio < 2))
  b2 <- mi_weighted_cr(w, cr_f(), cause = "relapse", times = 3, se = "bootstrap", R = 40,
                       seed = 1)
  expect_identical(b$cif, b2$cif)
  # imputed data are pooled
  imp <- cohort_imp()
  imp2 <- mice::as.mids(transform(mice::complete(imp, "long", include = TRUE),
                                  status = factor(ifelse(event == 1,
                                                         ifelse(.id %% 3 == 0, "death", "relapse"),
                                                         "censor"),
                                                  levels = c("censor", "relapse", "death"))))
  wi <- mi_weight(imp2, treated ~ age + sex + stage)
  ri <- mi_weighted_cr(wi, cr_f(), cause = "relapse", times = 3)
  expect_equal(attr(ri, "m"), 2)
  expect_true(all(is.finite(ri$cif$df)))
})

test_that("bad input is refused", {
  cc <- add_status(cohort_cc())
  one <- cc
  one$status <- factor(ifelse(one$event == 1, "relapse", "censor"), levels = c("censor", "relapse"))
  expect_error(mi_weighted_cr(one, cr_f(), cause = "relapse", times = 1), "no competing")
  w <- mi_weight(cc, treated ~ age + sex + stage)
  expect_error(mi_weighted_cr(w, cr_f(), cause = "other", times = 1), "must be one of")
  expect_error(mi_weighted_cr(w, survival::Surv(time, status) ~ treated + age,
                              cause = "relapse", times = 1), "treatment only")
  expect_error(mi_weighted_cr(w, cr_f(), cause = "relapse", times = 100), "beyond")
  expect_error(mi_weighted_cr(w, survival::Surv(time, event) ~ treated, cause = "1",
                              times = 1), "factor")
})
