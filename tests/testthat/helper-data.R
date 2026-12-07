# Small datasets used across tests.
make_toy <- function(n = 200, seed = 1) {
  withr::with_seed(seed, {
    d <- data.frame(
      id = sprintf("p%03d", seq_len(n)),
      x_cont = rnorm(n),
      x_bin01 = rbinom(n, 1, 0.4),
      x_binf = factor(sample(c("a", "b"), n, replace = TRUE)),
      x_nom = factor(sample(c("u", "v", "w"), n, replace = TRUE)),
      x_ord = factor(sample(c("lo", "mid", "hi"), n, replace = TRUE),
                     levels = c("lo", "mid", "hi"), ordered = TRUE),
      x_full = rnorm(n),
      trt = rbinom(n, 1, 0.5),
      time = rexp(n, 0.2),
      event = rbinom(n, 1, 0.6),
      stringsAsFactors = FALSE
    )
    for (v in c("x_cont", "x_bin01", "x_binf", "x_nom", "x_ord")) {
      d[[v]][sample(n, round(0.15 * n))] <- NA
    }
    d
  })
}

# Snapshots record layout only (headers, labels, notes): every number is
# replaced by "#". Values are checked with expect_equal() against
# independent calculations in the tests themselves.
mask_numbers <- function(x) gsub("-?[0-9]+([.][0-9]+)?", "#", x)
snap_layout <- function(tb) mask_numbers(as.character(gtsummary::as_kable(tb)))
