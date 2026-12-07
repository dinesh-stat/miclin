info <- function(type, n_missing = 5L, min_level_n = NA) {
  list(type = type, n_missing = n_missing, min_level_n = min_level_n)
}

test_that("choose_method follows each documented branch", {
  m <- function(...) choose_method(...)[["method"]]
  expect_identical(m(info("date")), "")
  expect_identical(m(info("continuous", n_missing = 0L)), "")
  expect_identical(m(info("other")), "")
  expect_identical(m(info("nominal", min_level_n = 3)), "cart")
  expect_identical(m(info("binary", min_level_n = 9), sparse_n = 10L), "cart")
  expect_identical(m(info("binary", min_level_n = 10), sparse_n = 10L), "logreg")
  expect_identical(m(info("continuous"), high_dim = TRUE), "cart")
  expect_identical(m(info("continuous")), "pmm")
  expect_identical(m(info("count")), "pmm")
  expect_identical(m(info("binary", min_level_n = 50)), "logreg")
  expect_identical(m(info("binary", min_level_n = 50), numeric_binary = TRUE), "pmm")
  expect_identical(m(info("nominal", min_level_n = 50)), "polyreg")
  expect_identical(m(info("ordinal", min_level_n = 50)), "polr")
  # Every branch gives a reason.
  r <- choose_method(info("ordinal", min_level_n = 50))
  expect_named(r, c("method", "reason"))
  expect_true(nzchar(r[["reason"]]))
  expect_match(choose_method(info("nominal", min_level_n = 3))[["reason"]], "under 10")
})

test_that("collinear_pairs finds highly correlated numeric pairs", {
  withr::with_seed(1, {
    a <- stats::rnorm(100)
    d <- data.frame(a = a, b = a + stats::rnorm(100, sd = 0.01),
                    c = stats::rnorm(100), f = factor(rep(1:2, 50)))
  })
  expect_identical(collinear_pairs(d), "a ~ b")
  expect_identical(collinear_pairs(d, threshold = 0.999999), character())
  expect_identical(collinear_pairs(d[c("a", "f")]), character())
  d$a[1:5] <- NA
  expect_identical(collinear_pairs(d), "a ~ b")
})
