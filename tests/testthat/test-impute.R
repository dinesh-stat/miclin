test_that("mi_impute returns a reproducible mi_mids with no missing values", {
  d <- make_toy()
  plan <- mi_recommend(d, treatment = "trt", time = "time", event = "event",
                       id = "id", m_rule = "fixed", m = 3)
  imp <- suppressWarnings(mi_impute(d, plan, seed = 42))
  expect_s3_class(imp, "mi_mids")
  expect_true(mice::is.mids(imp))
  expect_equal(imp$m, 3)
  expect_identical(attr(imp, "mi_seed"), 42)
  expect_s3_class(attr(imp, "mi_check"), "mi_check")

  long <- mi_complete(imp)
  expect_equal(nrow(long), 3 * nrow(d))
  expect_false(anyNA(long))
  expect_false(".nelson_aalen" %in% names(long))
  expect_true("id" %in% names(long))
  expect_true(".nelson_aalen" %in% names(mi_complete(imp, drop_helpers = FALSE)))

  imp2 <- suppressWarnings(mi_impute(d, plan, seed = 42))
  expect_identical(mi_complete(imp), mi_complete(imp2))
})

test_that("mi_impute builds a plan when none is given", {
  d <- make_toy()
  imp <- mi_impute(d, treatment = "trt", id = "id", m_rule = "fixed", m = 2,
                   seed = 1, check = FALSE)
  expect_equal(imp$m, 2)
  expect_null(attr(imp, "mi_check"))
})

test_that("mi_impute warns about a missing seed and bad input", {
  d <- make_toy()
  plan <- mi_recommend(d, treatment = "trt", id = "id", m_rule = "fixed", m = 2)
  expect_message(mi_impute(d, plan, check = FALSE), "No seed given")
  expect_error(mi_impute(d, plan = list()), "mi_plan")
  expect_error(mi_impute(d[, -2], plan, seed = 1), "do not match")
  expect_warning(mi_impute(d, plan, seed = 1, check = FALSE, m = 4), "ignored")
})

test_that("mi_impute runs in parallel", {
  skip_on_cran()
  skip_if_not_installed("future")
  skip_if_not_installed("furrr")
  d <- make_toy()
  plan <- mi_recommend(d, treatment = "trt", id = "id", m_rule = "fixed", m = 2)
  imp <- suppressWarnings(
    mi_impute(d, plan, seed = 1, parallel = TRUE, n_core = 2, check = FALSE)
  )
  expect_equal(imp$m, 2)
})

test_that("mi_complete validates input", {
  expect_error(mi_complete(data.frame()), "mids")
})
