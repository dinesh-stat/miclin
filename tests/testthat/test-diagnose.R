test_that("var_type classifies the documented types", {
  expect_equal(var_type(c(1.5, 2.2, 3.1, NA)), "continuous")
  expect_equal(var_type(c(0, 1, 1, NA)), "binary")
  expect_equal(var_type(c(TRUE, FALSE)), "binary")
  expect_equal(var_type(factor(c("a", "b", "a"))), "binary")
  expect_equal(var_type(c("a", "b", "c")), "nominal")
  expect_equal(var_type(factor(c("a", "b", "c"))), "nominal")
  expect_equal(var_type(factor(c("a", "b", "c"), ordered = TRUE)), "ordinal")
  expect_equal(var_type(c(0, 0, 0, 0, 1, 2, 5)), "count")
  expect_equal(var_type(c(0, 3, 4, 5, 6, 2, 9)), "continuous")
  expect_equal(var_type(as.Date("2020-01-01") + 0:2), "date")
  expect_equal(var_type(list(1, 2)), "other")
})

test_that("mi_diagnose counts missingness correctly", {
  d <- data.frame(a = c(1, NA, 3, 4), b = c("x", "y", NA, NA), id = 1:4)
  dx <- mi_diagnose(d, id = "id")
  expect_s3_class(dx, "mi_diagnosis")
  expect_equal(dx$n, 4)
  expect_equal(dx$n_complete_cases, 1)
  expect_equal(dx$frac_incomplete_cases, 0.75)
  expect_equal(dx$frac_missing_cells, 3 / 8)
  expect_equal(dx$variables$n_missing, c(1, 2))
  expect_false("id" %in% dx$variables$variable)
})

test_that("mi_diagnose validates input", {
  expect_error(mi_diagnose(1:3), "must be a data frame")
  expect_error(mi_diagnose(data.frame()), "has no rows")
  expect_error(mi_diagnose(data.frame(a = 1), vars = "zz"), "not found")
})

test_that("mi_diagnose prints", {
  # Numbers are checked in "mi_diagnose counts missingness correctly".
  expect_snapshot(print(mi_diagnose(make_toy(), id = "id")), transform = mask_numbers)
})
