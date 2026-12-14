# S9: no extrapolation of curves beyond the follow-up of a group.

followup_data <- function() {
  cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
  # the treated arm is followed for at most 4 years
  cc$time[cc$treated == 1 & cc$time > 4] <- 4
  cc$event[cc$treated == 1 & cc$time >= 4] <- 0
  cc
}

test_that("mi_surv_contrast() refuses times beyond the follow-up of a group", {
  cc <- followup_data()
  fml <- survival::Surv(time, event) ~ treated
  expect_error(mi_surv_contrast(cc, fml, times = 5), "beyond the follow-up")
  expect_s3_class(mi_surv_contrast(cc, fml, times = 4), "mi_surv_contrast")
  cc$status <- factor(ifelse(cc$event == 1, "death", "censored"),
                      levels = c("censored", "death"))
  expect_error(
    mi_surv_contrast(cc, survival::Surv(time, status) ~ treated, times = 6,
                     type = "cif", cause = "death"),
    "beyond the follow-up"
  )
})

test_that("tbl_km() shows NE beyond the follow-up, with a footnote", {
  cc <- followup_data()
  km <- mi_km(cc, survival::Surv(time, event) ~ treated)
  tb <- tbl_km(km, times = c(2, 5), add_p = FALSE)
  body <- tb$table_body
  treated <- body[body$label == "1" & body$row_type == "level", ]
  expect_identical(treated$stat_2, "NE")
  expect_false(identical(treated$stat_1, "NE"))
  control <- body[body$label == "0" & body$row_type == "level", ]
  expect_false(identical(control$stat_2, "NE"))
  expect_match(paste(unlist(tb$table_styling$source_note), collapse = " "),
               "NE = not estimable")
  tb2 <- tbl_km(km, times = 2, add_p = FALSE)
  expect_no_match(paste(unlist(tb2$table_styling$source_note), collapse = " "),
                  "NE = not estimable")
})

test_that("tbl_cif() shows NE beyond the follow-up", {
  cc <- followup_data()
  cc$status <- factor(ifelse(cc$event == 1, "death", "censored"),
                      levels = c("censored", "death"))
  ci <- mi_cif(cc, survival::Surv(time, status) ~ treated, cause = "death")
  body <- tbl_cif(ci, times = 5)$table_body
  expect_identical(body$stat_1[body$label == "1" & body$row_type == "level"], "NE")
})

test_that("tidy() of a curve returns NA with a warning beyond the follow-up", {
  cc <- followup_data()
  km <- mi_km(cc, survival::Surv(time, event) ~ treated)
  expect_warning(td <- tidy(km, times = c(2, 5)), "beyond the last follow-up")
  expect_true(is.na(td$estimate[td$strata == "1" & td$time == 5]))
  expect_false(is.na(td$estimate[td$strata == "0" & td$time == 5]))
  expect_no_warning(tidy(km, times = 2))
  # the full curve stops at the last follow-up of each group
  cv <- tidy(km)
  expect_true(all(is.na(cv$estimate[cv$strata == "1" & cv$time > 4])))
})
