stat_body <- function(x) {
  tb <- as.data.frame(x$table_body)
  tb[, c("variable", "row_type", "label",
         grep("^stat_", names(tb), value = TRUE))]
}

complete_toy <- function() {
  d <- make_toy()
  d <- d[stats::complete.cases(d), c("trt", "x_cont", "x_bin01", "x_binf",
                                      "x_nom", "x_ord")]
  rownames(d) <- NULL
  d
}

# A 2-imputation mids where x_binf is imputed as all "a" in imputation 1 and
# all "b" in imputation 2.
two_imp_toy <- function() {
  d <- make_toy()[, c("trt", "x_cont", "x_binf")]
  imp <- mice::mice(d, m = 2, maxit = 0, printFlag = FALSE, seed = 1)
  n_mis <- sum(is.na(d$x_binf))
  imp$imp$x_binf <- data.frame(
    `1` = factor(rep("a", n_mis), levels = c("a", "b")),
    `2` = factor(rep("b", n_mis), levels = c("a", "b")),
    row.names = rownames(imp$imp$x_binf), check.names = FALSE
  )
  imp
}

test_that("complete data give exactly the tbl_summary() table", {
  d <- complete_toy()
  imp <- mice::mice(d, m = 1, maxit = 0, printFlag = FALSE, seed = 1)

  stat <- list(x_cont ~ "{mean} ({sd})")
  dig <- list(x_cont ~ 2)
  a <- tbl_summary_mi(imp, statistic = stat, digits = dig)
  b <- gtsummary::tbl_summary(d, statistic = stat, digits = dig)
  expect_identical(stat_body(a), stat_body(b))

  a <- tbl_summary_mi(imp, by = "trt")
  b <- gtsummary::tbl_summary(d, by = "trt")
  expect_identical(stat_body(a), stat_body(b))
  expect_identical(a$table_styling$header$label, b$table_styling$header$label)
})

test_that("counts and percentages are averaged over imputations", {
  imp <- two_imp_toy()
  obs <- imp$data$x_binf
  n <- length(obs)
  n_mis <- sum(is.na(obs))
  n_a <- sum(obs == "a", na.rm = TRUE) + n_mis / 2
  n_b <- sum(obs == "b", na.rm = TRUE) + n_mis / 2

  tbl <- tbl_summary_mi(imp, include = "x_binf", type = list(x_binf = "categorical"),
                        missing = "no")
  ard <- tbl$cards$tbl_summary
  get <- function(level, stat) {
    i <- ard$variable == "x_binf" & ard$stat_name == stat &
      vapply(ard$variable_level, function(l) identical(as.character(l), level),
             logical(1))
    ard$stat[[which(i)]]
  }
  expect_equal(get("a", "n"), n_a)
  expect_equal(get("b", "n"), n_b)
  expect_equal(get("a", "p"), n_a / n)
  body <- tbl$table_body
  expect_identical(
    body$stat_0[body$label == "a"],
    paste0(round(n_a), " (", round(100 * n_a / n), "%)")
  )
})

test_that("sd is pooled as the root mean variance; quantiles can be averaged", {
  imp <- two_imp_toy()
  sds <- vapply(1:2, function(i) stats::sd(mice::complete(imp, i)$x_cont), 1)
  meds <- vapply(1:2, function(i) stats::median(mice::complete(imp, i)$x_cont), 1)
  stacked <- stats::median(c(mice::complete(imp, 1)$x_cont,
                             mice::complete(imp, 2)$x_cont))
  get <- function(tbl, stat) {
    ard <- tbl$cards$tbl_summary
    ard$stat[[which(ard$variable == "x_cont" & ard$stat_name == stat)]]
  }
  t1 <- tbl_summary_mi(imp, include = "x_cont",
                       statistic = list(x_cont ~ "{mean} ({sd}) {median}"))
  expect_equal(get(t1, "sd"), sqrt(mean(sds^2)))
  expect_equal(get(t1, "median"), stacked)
  t2 <- tbl_summary_mi(imp, include = "x_cont", pool_quantiles = "average",
                       statistic = list(x_cont ~ "{median}"))
  expect_equal(get(t2, "median"), mean(meds))
})

test_that("the result is a tbl_summary that gtsummary functions accept", {
  skip_on_cran()
  imp <- two_imp_toy()
  tbl <- tbl_summary_mi(imp, by = "trt")
  expect_s3_class(tbl, c("tbl_summary_mi", "tbl_summary", "gtsummary"))
  expect_match(tbl$table_styling$source_note$source_note,
               "averaged over m = 2 imputations")

  out <- tbl |>
    gtsummary::add_overall() |>
    gtsummary::add_n() |>
    gtsummary::bold_labels() |>
    gtsummary::modify_header(label = "**Variable**")
  expect_true(all(c("stat_0", "n") %in% names(out$table_body)))
  expect_identical(out$table_body$n[out$table_body$row_type == "label"],
                   c("170", "170"))

  overall <- tbl_summary_mi(imp, include = c("x_cont", "x_binf"))
  expect_identical(out$table_body$stat_0, overall$table_body$stat_0)
  expect_snapshot(gtsummary::as_kable(out))

  merged <- gtsummary::tbl_merge(list(tbl, tbl))
  expect_s3_class(merged, "tbl_merge")
  expect_error(gtsummary::add_p(tbl), "add_p_mi")
})

test_that("missing = 'original' shows the original missing counts", {
  imp <- two_imp_toy()
  tbl <- tbl_summary_mi(imp, by = "trt")
  body <- tbl$table_body
  unknown <- body[body$row_type == "missing" & body$variable == "x_binf", ]
  obs <- imp$data
  expect_identical(
    c(unknown$stat_1, unknown$stat_2),
    as.character(c(sum(is.na(obs$x_binf[obs$trt == 0])),
                   sum(is.na(obs$x_binf[obs$trt == 1]))))
  )
  none <- tbl_summary_mi(imp, by = "trt", missing = "no")
  expect_false(any(none$table_body$row_type == "missing"))
})

test_that("show = 'both' merges observed and imputed tables", {
  imp <- two_imp_toy()
  both <- tbl_summary_mi(imp, by = "trt", show = "both")
  expect_s3_class(both, "tbl_merge")
  spanners <- both$table_styling$spanning_header$spanning_header
  expect_true(all(c("**Observed**", "**Imputed (m = 2)**") %in% spanners))
  observed <- tbl_summary_mi(imp, by = "trt", show = "observed")
  expect_s3_class(observed, "tbl_summary")
  expect_false(inherits(observed, "tbl_summary_mi"))
})

test_that("add_p_mi() gives pooled p-values and needs a binary by", {
  skip_on_cran()
  skip_if_not_installed("mitml")
  d <- make_toy()
  imp <- mi_impute(d, treatment = "trt", id = "id", m_rule = "fixed", m = 3,
                   seed = 3, check = FALSE)
  vars <- c("x_cont", "x_binf", "x_nom", "x_full")
  for (pool in c("D1", "D2")) {
    tbl <- tbl_summary_mi(imp, by = "trt", include = vars) |>
      add_p_mi(pool = pool)
    p <- tbl$table_body$p.value[tbl$table_body$row_type == "label"]
    expect_length(p, length(vars))
    expect_true(all(p >= 0 & p <= 1))
  }

  d$grp <- factor(rep(c("a", "b", "c"), length.out = nrow(d)))
  imp3 <- mice::mice(d[, c("grp", "x_cont")], m = 2, printFlag = FALSE, seed = 1)
  expect_error(add_p_mi(tbl_summary_mi(imp3, by = "grp")), "binary")
  expect_error(add_p_mi(tbl_summary_mi(imp3)), "by")
  expect_error(add_p_mi(gtsummary::tbl_summary(d, include = "x_cont")),
               "tbl_summary_mi")
})

test_that("input validation gives clear errors", {
  imp <- two_imp_toy()
  expect_error(tbl_summary_mi(list(x = 1)), "mids")
  expect_error(tbl_summary_mi(imp, by = "nope"), "nope")
  expect_error(tbl_summary_mi(imp, include = c("x_cont", "nope")), "nope")
  expect_error(tbl_summary_mi(imp, by = c("trt", "x_binf")), "single")
  expect_error(tbl_summary_mi(imp, by = "x_binf"), "no missing")
  expect_error(tbl_summary_mi(imp, show = "nope"))
})

test_that("default include drops the plan's roles and helper column", {
  imp <- mi_impute(miclin_cohort[1:200, ], treatment = "treated", time = "time",
                   event = "event", id = "id", m_rule = "fixed", m = 2,
                   seed = 1, check = FALSE)
  tbl <- tbl_summary_mi(imp, by = "treated")
  vars <- unique(tbl$table_body$variable)
  expect_false(any(c("id", "time", "event", "treated", ".nelson_aalen") %in% vars))
  expect_true(all(c("age", "bmi", "crp") %in% vars))
})

test_that("add_p_mi tests a variable with three or more levels", {
  skip_if_not_installed("mitml")
  skip_on_cran()
  d <- make_toy()[, c("trt", "x_nom", "x_cont")]
  imp <- mice::mice(d, m = 2, maxit = 2, printFlag = FALSE, seed = 1)
  tb <- add_p_mi(tbl_summary_mi(imp, by = "trt", include = "x_nom"))
  p <- tb$table_body$p.value[tb$table_body$variable == "x_nom" &
                               tb$table_body$row_type == "label"]
  expect_true(is.finite(p) && p > 0 && p < 1)
})
