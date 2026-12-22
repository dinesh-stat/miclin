rs_pop <- function() {
  data.frame(
    id = c("A", "B", "C", "D", "E", "F", "G", "H"),
    sex = c("F", "F", "F", "F", "M", "F", "F", "F"),
    by = c(1960, 1960, 1961, 1963, 1960, 1960, 1966, 1960),
    entry = c(0, 0, 0, 0, 0, 3, 0, 0),
    exit = c(10, 10, 10, 10, 10, 10, 10, 1),
    expo = c(2, 5, NA, NA, NA, NA, NA, NA),
    stringsAsFactors = FALSE
  )
}

test_that("a small example is matched as worked out by hand", {
  # A is exposed at 2. Eligible: B (exposed later, at 5), C, D, G (F, in
  # follow-up). Not eligible: E (male), F (enters at 3), H (left at 1).
  # Tiers on birth year: 0 -> B; 1 -> C; 2 -> none new; 5 -> D (3 years).
  ms <- mi_riskset_match(rs_pop(), id = "id", exposure_date = "expo", entry = "entry",
                         exit = "exit", exact = "sex", tier_var = "by",
                         tiers = c(0, 1, 2, 5), ratio = 3, seed = 1)
  s1 <- ms[ms$.set == 1, ]
  expect_identical(s1$id, c("A", "B", "C", "D"))
  expect_identical(s1$.role, c("case", "control", "control", "control"))
  expect_identical(s1$.tier, c(NA, 0, 1, 5))
  expect_true(all(s1$.index_date == 2))
  # B is exposed at 5: A (exposed before) is not eligible; C, D, F, G are
  # (F entered at 3); H has left. Tier 0: F; tier 1: C; tier 5: D.
  s2 <- ms[ms$.set == 2, ]
  expect_identical(s2$id, c("B", "F", "C", "D"))
  expect_identical(s2$.tier, c(NA, 0, 1, 5))
  sm <- attr(ms, "summary")
  expect_identical(sm$controls, c(2L, 2L, 0L, 2L))
  expect_identical(sm$sets_completed, c(0L, 0L, 0L, 2L))
  expect_identical(attr(ms, "counts")[["full"]], 2L)
  expect_message(utils::capture.output(print(ms)), "2 exposed")
})

test_that("draws are random within a tier, reproducible and restore the stream", {
  set.seed(3)
  n <- 300
  pop <- data.frame(id = seq_len(n), sex = sample(c("F", "M"), n, TRUE),
                    by = sample(1950:1960, n, TRUE), entry = 0,
                    exit = stats::runif(n, 4, 10))
  pop$expo <- ifelse(stats::runif(n) < 0.15, stats::runif(n, 0, 4), NA)
  set.seed(99)
  before <- .Random.seed
  a <- mi_riskset_match(pop, "id", "expo", "entry", "exit", exact = "sex", tier_var = "by",
                        tiers = c(0, 2), ratio = 4, seed = 7)
  expect_identical(.Random.seed, before)
  b <- mi_riskset_match(pop[sample(n), ], "id", "expo", "entry", "exit", exact = "sex",
                        tier_var = "by", tiers = c(0, 2), ratio = 4, seed = 7)
  # the same sets whatever the row order of the data
  expect_identical(a$id, b$id)
  c2 <- mi_riskset_match(pop, "id", "expo", "entry", "exit", exact = "sex", tier_var = "by",
                         tiers = c(0, 2), ratio = 4, seed = 8)
  expect_false(identical(a$id, c2$id))
  # every rule holds in every set
  for (s in unique(a$.set)) {
    st <- a[a$.set == s, ]
    case <- st[st$.role == "case", ]
    ctl <- st[st$.role == "control", ]
    expect_false(anyDuplicated(ctl$id) > 0)
    expect_false(case$id %in% ctl$id)
    expect_true(all(ctl$sex == case$sex))
    expect_true(all(is.na(ctl$expo) | ctl$expo > case$expo))
    expect_true(all(ctl$entry <= case$expo & ctl$exit >= case$expo))
    expect_true(all(abs(ctl$by - case$by) <= ctl$.tier))
  }
  # cases are processed in date order
  expect_false(is.unsorted(a$.index_date[a$.role == "case"]))
})

test_that("reuse, the eligibility predicate and exclusions work", {
  pop <- rs_pop()
  no_reuse <- mi_riskset_match(pop, "id", "expo", "entry", "exit", exact = "sex",
                               tier_var = "by", tiers = c(0, 1, 2, 5), ratio = 3,
                               reuse = FALSE, seed = 1)
  ctl <- no_reuse$id[no_reuse$.role == "control"]
  expect_false(anyDuplicated(ctl) > 0)
  # set 2 can only use F now: C and D went to set 1, and G (born 1966) is
  # outside the widest tolerance of 5 years
  expect_identical(no_reuse$id[no_reuse$.set == 2 & no_reuse$.role == "control"], "F")
  expect_identical(attr(no_reuse, "counts")[["partial"]], 1L)
  # predicate: controls born no later than 1961
  pred <- mi_riskset_match(pop, "id", "expo", "entry", "exit", exact = "sex",
                           tier_var = "by", tiers = c(0, 1, 2, 5), ratio = 3,
                           eligible = function(case, cand) cand$by <= 1961, seed = 1)
  expect_true(all(pred$by[pred$.role == "control"] <= 1961))
  # exposure outside follow-up is excluded; nobody eligible -> unmatched
  pop2 <- pop
  pop2$expo[1] <- 11
  pop2$sex[2] <- "X"
  ex <- mi_riskset_match(pop2, "id", "expo", "entry", "exit", exact = "sex", seed = 1)
  cn <- attr(ex, "counts")
  expect_identical(cn[["excluded"]], 1L)
  expect_identical(cn[["unmatched"]], 1L)
  expect_identical(nrow(ex), 0L)
  expect_identical(attr(ex, "excluded_ids"), "A")
  # without tiers there is one tier
  one <- mi_riskset_match(pop, "id", "expo", "entry", "exit", ratio = 2, seed = 1)
  expect_true(all(is.na(one$.tier)))
  expect_true(all(table(one$.set) == 3L))
})

test_that("imputed data are matched in each imputation", {
  pop <- rs_pop()
  pop <- pop[rep(seq_len(nrow(pop)), 5), ]
  pop$id <- paste0(pop$id, rep(1:5, each = 8))
  pop$by[c(3, 11)] <- NA
  imp <- suppressWarnings(mice::mice(pop[, c("id", "sex", "by", "entry", "exit", "expo")],
                                     m = 2, maxit = 1, printFlag = FALSE, seed = 1,
                                     method = c("", "", "pmm", "", "", ""),
                                     predictorMatrix = matrix(0, 6, 6)))
  ms <- mi_riskset_match(imp, "id", "expo", "entry", "exit", exact = "sex", tier_var = "by",
                         tiers = c(0, 5), seed = 1)
  expect_s3_class(ms, "mi_riskset_list")
  expect_length(ms, 2L)
  expect_s3_class(ms[[1]], "mi_riskset")
  expect_output(print(ms), "imputation 2")
  # with default methods mice fills in the exposure dates too (NA = never
  # exposed): the observed dates are used
  d2 <- pop[, c("sex", "by", "entry", "exit", "expo")]
  d2$sex <- factor(d2$sex)
  d2$idn <- seq_len(nrow(d2))
  imp2 <- suppressWarnings(mice::mice(d2, m = 1, maxit = 1, printFlag = FALSE, seed = 1))
  expect_false(anyNA(mice::complete(imp2, 1)$expo))
  ms2 <- mi_riskset_match(imp2, "idn", "expo", "entry", "exit", exact = "sex", seed = 1)
  expect_identical(attr(ms2[[1]], "counts")[["exposed"]], sum(!is.na(pop$expo)))
})

test_that("column subsets print as plain data frames", {
  ms <- mi_riskset_match(rs_pop(), "id", "expo", "entry", "exit", ratio = 2, seed = 1)
  expect_output(print(ms[, c("id", ".set")]), ".set")
  expect_output(suppressMessages(print(ms)), "case")
})

test_that("bad input is refused", {
  pop <- rs_pop()
  expect_error(mi_riskset_match(pop, "id", "expo", "entry", "exit", tiers = c(0, 1)),
               "tier_var")
  expect_error(mi_riskset_match(pop, "id", "expo", "entry", "exit", tier_var = "by",
                                tiers = c(2, 1)), "increasing")
  dup <- pop
  dup$id[2] <- "A"
  expect_error(mi_riskset_match(dup, "id", "expo", "entry", "exit"), "unique")
  expect_error(mi_riskset_match(pop, "id", "expo", "entry", "exit",
                                eligible = function(case, cand) TRUE), "one logical")
  expect_error(mi_riskset_match(pop, "id", "expo", "entry", "nope"), "nope")
})
