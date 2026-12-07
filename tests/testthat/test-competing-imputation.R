test_that("competing risks add a cause-specific hazard and indicator per cause", {
  d <- make_toy()
  withr::with_seed(2, {
    d$cause <- ifelse(d$event == 1, sample(1:2, nrow(d), replace = TRUE), 0)
  })
  d$event <- NULL
  plan <- mi_recommend(d, treatment = "trt", time = "time", event = "cause",
                       id = "id", m_rule = "white")
  expect_identical(plan$roles$causes, c("cause1", "cause2"))
  helpers <- c(".event_cause1", ".nelson_aalen_cause1",
               ".event_cause2", ".nelson_aalen_cause2")
  expect_true(all(helpers %in% names(plan$method)))
  expect_false(".nelson_aalen" %in% names(plan$method))
  pm <- plan$predictorMatrix
  imputed <- names(plan$method)[plan$method != ""]
  expect_true(all(pm[imputed, helpers] == 1))
  # The multi-cause event column is replaced by its indicators.
  expect_true(all(pm[, "cause"] == 0))
  expect_true(all(plan$method[c("cause", helpers)] == ""))
  # The cause-specific hazards are Nelson-Aalen estimates of each cause.
  imp <- suppressMessages(mi_impute(d, plan, seed = 1, check = FALSE))
  ev1 <- as.integer(d$cause == 1)
  expect_equal(imp$data$.event_cause1, ev1)
  expect_equal(imp$data$.nelson_aalen_cause1, nelson_aalen(d$time, ev1))
  fit <- survival::survfit(survival::Surv(time, ev1) ~ 1, data = d)
  expect_equal(imp$data$.nelson_aalen_cause1[which.max(d$time)], max(fit$cumhaz))
  expect_false(any(is_helper_col(names(mi_complete(imp)))))
  expect_match(mi_report(imp), "cause-specific Nelson-Aalen")
  # A factor event whose first level is censoring works the same way.
  d$cause_f <- factor(c("censor", "relapse", "death")[d$cause + 1],
                      levels = c("censor", "relapse", "death"))
  pf <- mi_recommend(d[setdiff(names(d), "cause")], treatment = "trt", time = "time",
                     event = "cause_f", id = "id", m_rule = "white")
  expect_identical(pf$roles$causes, c("relapse", "death"))
  expect_true(all(c(".event_relapse", ".nelson_aalen_death") %in% names(pf$method)))
})

test_that("a separate competing indicator is supported", {
  d <- make_toy()
  withr::with_seed(3, d$death <- ifelse(d$event == 0, stats::rbinom(nrow(d), 1, 0.3), 0))
  plan <- mi_recommend(d, treatment = "trt", time = "time", event = "event",
                       competing = "death", id = "id", m_rule = "white")
  expect_identical(plan$roles$causes, c("event", "death"))
  imputed <- names(plan$method)[plan$method != ""]
  expect_true(all(plan$predictorMatrix[imputed, c(".event_event", ".event_death",
                                                  ".nelson_aalen_death")] == 1))
  expect_true(all(plan$predictorMatrix[, c("event", "death")] == 0))
  bad <- d
  bad$death[bad$event == 1][1] <- 1
  expect_error(mi_recommend(bad, treatment = "trt", time = "time", event = "event",
                            competing = "death", id = "id"), "both")
  expect_error(mi_recommend(d, treatment = "trt", competing = "death"), "needs")
  # Without competing risks nothing changes.
  p0 <- mi_recommend(d, treatment = "trt", time = "time", event = "event",
                     id = "id", m_rule = "white")
  expect_null(p0$roles$causes)
  expect_true(".nelson_aalen" %in% names(p0$method))
})
