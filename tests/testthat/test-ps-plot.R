test_that("mi_ps_plot returns a ggplot with before and after panels", {
  skip_if_not_installed("ggplot2")
  cc <- cohort_cc()
  w <- mi_weight(cc, ps_formula())
  p <- mi_ps_plot(w)
  expect_s3_class(p, "ggplot")
  expect_identical(levels(p$data$stage), c("Before", "After weighting"))
  expect_match(p$labels$subtitle, "estimand ATE")
  expect_s3_class(ggplot2::ggplot_build(p), "ggplot_built")
  for (type in c("mirror", "histogram")) {
    expect_s3_class(ggplot2::ggplot_build(mi_ps_plot(w, type = type)), "ggplot_built")
  }
  pa <- mi_ps_plot(w, which = "adjusted")
  expect_identical(levels(pa$data$stage), "After weighting")
})

test_that("the adjusted panel uses the weights and the ps from the object", {
  skip_if_not_installed("ggplot2")
  cc <- cohort_cc()
  w <- mi_weight(cc, ps_formula())
  p <- mi_ps_plot(w)
  after <- p$data[p$data$stage == "After weighting", ]
  before <- p$data[p$data$stage == "Before", ]
  expect_equal(sum(after$w), sum(w$weights), tolerance = 1e-8)
  expect_equal(sum(before$w), nrow(cc))
  expect_equal(before$ps, unname(w$ps), tolerance = 1e-12)
  h <- ggplot2::layer_data(mi_ps_plot(w, type = "histogram", which = "adjusted"))
  expect_equal(sum(h$count), sum(w$weights), tolerance = 1e-6)
})

test_that("matching shows the matched sample", {
  skip_if_not_installed("ggplot2")
  mm <- mi_match(cohort_cc(), ps_formula(), caliper = 0.2)
  p <- mi_ps_plot(mm)
  expect_identical(levels(p$data$stage), c("Before", "After matching"))
  after <- p$data[p$data$stage == "After matching", ]
  expect_equal(nrow(after), sum(mm$weights > 0))
})

test_that("pooled weights sum to n; facets show one row per imputation", {
  skip_if_not_installed("ggplot2")
  wi <- cohort_wimp()
  p <- mi_ps_plot(wi)
  before <- p$data[p$data$stage == "Before", ]
  expect_equal(sum(before$w), nrow(miclin_cohort), tolerance = 1e-8)
  expect_identical(levels(p$data$imputation), "Pooled")
  pf <- mi_ps_plot(wi, imputations = "facet")
  expect_identical(levels(pf$data$imputation), c("Imputation 1", "Imputation 2"))
  expect_s3_class(pf$facet, "FacetGrid")
})

test_that("facets are capped at 6 imputations", {
  skip_if_not_installed("ggplot2")
  cc <- cohort_cc()[, c("treated", "age", "stage")]
  imp <- suppressWarnings(mice::mice(cc, m = 7, maxit = 1, printFlag = FALSE, seed = 1))
  expect_message(p <- mi_ps_plot(imp, formula = treated ~ age + stage,
                                 imputations = "facet"), "first 6 of 7")
  expect_length(levels(p$data$imputation), 6L)
})

test_that("restricted weights shade the excluded region", {
  skip_if_not_installed("ggplot2")
  w <- mi_weight(cohort_cc(), ps_formula(), restrict = c(0.2, 0.8))
  p <- mi_ps_plot(w)
  vl <- vapply(p$layers, function(l) class(l$geom)[1], character(1))
  expect_true("GeomVline" %in% vl)
  expect_true("GeomRect" %in% vl)
  expect_false(any(c("GeomVline", "GeomRect") %in%
                     vapply(mi_ps_plot(w, restrict = FALSE)$layers,
                            function(l) class(l$geom)[1], character(1))))
})

test_that("unadjusted plots from data and input errors", {
  skip_if_not_installed("ggplot2")
  cc <- cohort_cc()
  p <- mi_ps_plot(cc, formula = treated ~ age + stage)
  expect_identical(levels(p$data$stage), "Before")
  expect_match(p$labels$subtitle, "Before adjustment")
  expect_error(mi_ps_plot(cc), "formula")
  expect_error(mi_ps_plot(cc, formula = treated ~ age, which = "adjusted"), "no adjustment")
  expect_error(mi_ps_plot(1:3), "mi_match")
  expect_error(mi_ps_plot(cc, formula = treated ~ age, bins = 1), "bins")
})
