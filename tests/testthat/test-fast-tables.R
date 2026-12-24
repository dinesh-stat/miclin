# The weighted tables of imputations 2..m are computed directly from the
# first imputation's ARD (svy_fast_tables()); they must equal the tables of
# tbl_svysummary() exactly.

fast_vs_slow <- function(x, ..., used = TRUE) {
  ran <- FALSE
  orig <- svy_fast_tables
  testthat::local_mocked_bindings(svy_fast_tables = function(...) {
    res <- orig(...)
    ran <<- !is.null(res)
    res
  })
  fast <- withr::with_options(list(miclin.fast_tables = TRUE),
                              suppressMessages(tbl_summary_mi(x, ...)))
  testthat::expect_identical(ran, used)
  slow <- withr::with_options(list(miclin.fast_tables = FALSE),
                              suppressMessages(tbl_summary_mi(x, ...)))
  list(fast = fast, slow = slow)
}

expect_same_tables <- function(r) {
  a <- r$fast$cards$tbl_svysummary
  b <- r$slow$cards$tbl_svysummary
  expect_equal(nrow(a), nrow(b))
  num <- vapply(b$stat, is_scalar_number, logical(1))
  expect_equal(vapply(a$stat[num], as.numeric, numeric(1)),
               vapply(b$stat[num], as.numeric, numeric(1)), tolerance = 1e-10)
  expect_equal(r$fast$table_styling$header, r$slow$table_styling$header, tolerance = 1e-10)
  expect_identical(gtsummary::as_tibble(r$fast), gtsummary::as_tibble(r$slow))
}

test_that("the fast path is used and equals tbl_svysummary() after weighting", {
  w <- cohort_wimp()
  vars <- c("age", "sex", "stage", "diabetes", "egfr")
  r <- fast_vs_slow(w, by = "treated", include = vars)
  expect_same_tables(r)
  # the fast path really ran
  m <- n_imputations(w)
  completed <- lapply(seq_len(m), function(i) {
    causal_data(w, i)[, c("treated", vars, "weights")]
  })
  args <- list(by = "treated", include = vars)
  first <- svy_tbl(completed[[1]], args)
  expect_length(svy_fast_tables(first, completed, args), m - 1L)
})

test_that("custom statistics, a dichotomous value and missing values match", {
  w <- cohort_wimp()
  r <- fast_vs_slow(
    w, by = "treated", include = c("age", "bmi", "sex", "stage", "smoking"),
    statistic = list(age ~ "{mean} ({sd}) [{min}, {max}]",
                     bmi ~ "{p10}, {median}, {p90}; {var}; {sum}"),
    value = list(sex ~ "Female")
  )
  expect_same_tables(r)
})

# Add a column that is not imputed to the data inside a weighted object.
add_plain_col <- function(w, name, value) {
  w$object$data[[name]] <- value
  w$object$where <- cbind(w$object$where, matrix(FALSE, nrow(w$object$where), 1L,
                                                 dimnames = list(NULL, name)))
  w$object$imp[[name]] <- data.frame()
  w$object$method[[name]] <- ""
  w$object$nmis[[name]] <- sum(is.na(value))
  w
}

test_that("an empty factor level and a variable with missing values match", {
  w <- cohort_wimp()
  n <- nrow(w$object$data)
  w <- add_plain_col(w, "grade", factor(rep(c("a", "b"), length.out = n),
                                        levels = c("a", "b", "c")))
  w <- add_plain_col(w, "lab", rep(c(1.5, NA, 3, 4.25), length.out = n))
  r <- fast_vs_slow(w, by = "treated", include = c("grade", "lab", "age"),
                    keep_empty_levels = TRUE)
  expect_same_tables(r)
  expect_true(any(grepl("^0 \\(0%\\)$", gtsummary::as_tibble(r$fast, col_labels = FALSE)$stat_1)))
})

test_that("matching (weights from matched sets) matches", {
  skip_on_cran()
  mt <- suppressWarnings(mi_match(cohort_imp(), ps_formula()))
  r <- fast_vs_slow(mt, by = "treated", include = c("age", "sex", "stage", "crp"))
  expect_same_tables(r)
})

test_that("row and cell percentages and unsupported statistics fall back", {
  w <- cohort_wimp()
  r <- fast_vs_slow(w, by = "treated", include = c("sex", "stage"), percent = "row",
                    used = FALSE)
  expect_same_tables(r)
  vars <- c("age", "stage")
  completed <- lapply(seq_len(n_imputations(w)), function(i) {
    causal_data(w, i)[, c("treated", vars, "weights")]
  })
  for (args in list(list(by = "treated", include = vars, percent = "cell"),
                    list(by = "treated", include = vars,
                         statistic = list(age ~ "{mean} ({mean.std.error})")))) {
    first <- svy_tbl(completed[[1]], args)
    expect_null(svy_fast_tables(first, completed, args))
  }
  # a template that the recomputation cannot reproduce also falls back
  args <- list(by = "treated", include = vars)
  first <- svy_tbl(completed[[1]], args)
  bad <- completed
  bad[[1]]$weights <- bad[[1]]$weights * 2
  expect_null(svy_fast_tables(first, bad, args))
  withr::with_options(list(miclin.fast_tables = FALSE),
                      expect_null(svy_fast_tables(first, completed, args)))
})

test_that("svy_quantile_math() equals survey's quantile rule", {
  set.seed(3)
  x <- round(stats::rnorm(200), 1)
  w <- stats::runif(200, 0, 3)
  w[1:5] <- 0
  design <- survey::svydesign(ids = ~1, weights = ~w, data = data.frame(x = x, w = w))
  for (p in c(0, 0.01, 0.1, 0.25, 0.5, 0.9, 1)) {
    expect_equal(svy_quantile_math(x, w, p),
                 unname(coef(survey::svyquantile(~x, design, p, ci = FALSE))))
  }
})
