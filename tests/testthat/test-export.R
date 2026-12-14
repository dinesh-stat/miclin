export_tables <- function() {
  cc <- cohort_cc()
  km <- mi_km(cc, surv_f())
  list("Survival by arm" = tbl_km(km, times = c(1, 3)),
       "Curve data" = tidy(km, times = c(1, 3)))
}

test_that("mi_export() writes Excel workbooks with one sheet per table", {
  skip_if_not_installed("openxlsx")
  tabs <- export_tables()
  f <- withr::local_tempfile(fileext = ".xlsx")
  expect_identical(mi_export(tabs, f, title = "Results"), f)
  expect_true(file.exists(f))
  expect_identical(openxlsx::getSheetNames(f), c("Survival by arm", "Curve data"))
  s1 <- openxlsx::read.xlsx(f, sheet = 1, colNames = FALSE, skipEmptyRows = FALSE)
  txt <- unlist(s1)
  expect_true("Results" %in% txt)
  expect_true("Characteristic" %in% txt)
  expect_false(any(grepl("**", txt, fixed = TRUE)))
  expect_true(any(grepl("Kaplan-Meier", txt)))
  expect_true(any(grepl("^    ", txt)))
  s2 <- openxlsx::read.xlsx(f, sheet = 2, startRow = 4)
  expect_equal(nrow(s2), nrow(tabs[[2]]))
})

test_that("mi_export() writes Word documents", {
  skip_if_not_installed("flextable")
  skip_if_not_installed("officer")
  tabs <- export_tables()
  f <- withr::local_tempfile(fileext = ".docx")
  mi_export(tabs, f, title = "Results", landscape = TRUE)
  doc <- officer::docx_summary(officer::read_docx(f))
  expect_true(all(c("Results", "Survival by arm", "Curve data") %in% doc$text))
  expect_true(any(doc$content_type == "table cell"))
})

test_that("mi_export() handles a single table and plots", {
  skip_if_not_installed("openxlsx")
  skip_if_not_installed("ggplot2")
  km <- mi_km(cohort_cc(), surv_f())
  f <- withr::local_tempfile(fileext = ".xlsx")
  mi_export(list(tbl_km(km, times = 1), mi_km_plot(km)), f)
  expect_identical(openxlsx::getSheetNames(f), c("Table 1", "Figure 2"))
  skip_if_not_installed("officer")
  skip_if_not_installed("flextable")
  g <- withr::local_tempfile(fileext = ".docx")
  mi_export(mi_km_plot(km), g)
  expect_true(file.exists(g))
})

test_that("mi_export() validates its inputs", {
  tb <- export_tables()[[1]]
  expect_error(mi_export(tb, "out.csv"), "docx")
  expect_error(mi_export(1:3, "out.xlsx"), "gtsummary")
  expect_error(mi_export(list(tb, "a"), "out.xlsx"), "Every element")
  f <- withr::local_tempfile(fileext = ".xlsx")
  writeLines("x", f)
  expect_error(mi_export(tb, f), "already exists")
  expect_error(mi_export(tb, c("a.xlsx", "b.xlsx")), "single file")
})

test_that("sheet names are valid and unique", {
  long <- strrep("a", 40)
  out <- sheet_names(c("A/B", long, long, ""))
  expect_identical(out[1], "A-B")
  expect_true(all(nchar(out) <= 31))
  expect_false(anyDuplicated(tolower(out)) > 0)
  expect_identical(out[4], "Sheet")
})
