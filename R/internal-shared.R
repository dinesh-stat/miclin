# Internal helpers shared by the estimators added in 0.3.0: a random number
# stream that is restored afterwards, a bootstrap with one failure rule, and
# Rubin's rules on a chosen scale.

# Evaluate `code` with the random number stream started from `seed` (when
# given), and leave the session's stream as it was.
with_kept_seed <- function(seed, code) {
  genv <- globalenv()
  old <- if (exists(".Random.seed", genv, inherits = FALSE)) get(".Random.seed", genv) else NULL
  on.exit({
    if (is.null(old)) {
      if (exists(".Random.seed", genv, inherits = FALSE)) rm(".Random.seed", envir = genv)
    } else {
      assign(".Random.seed", old, envir = genv)
    }
  }, add = TRUE)
  if (!is.null(seed)) set.seed(seed)
  force(code)
}

# Resample `n_units` units (patients) with replacement `R` times and call
# `fun(idx)` with the drawn unit indices; `fun` returns `k` numbers. A
# resample whose call fails gives NA. Fewer than 2 successful resamples is an
# error; more than 10% failures give a warning with the count. Returns the
# matrix of successful resamples (rows) by quantities (columns).
boot_reps <- function(n_units, R, fun, k, what = NULL, quiet = FALSE,
                      call = rlang::caller_env()) {
  reps <- vapply(seq_len(R), function(r) {
    idx <- sample.int(n_units, n_units, replace = TRUE)
    out <- tryCatch(suppressWarnings(fun(idx)), error = function(e) rep(NA_real_, k))
    if (length(out) != k) out <- rep(NA_real_, k)
    as.numeric(out)
  }, numeric(k))
  reps <- matrix(reps, nrow = k)
  reps <- t(reps)
  ok <- rowSums(is.na(reps)) < k
  # A quantity that is NA in every successful resample stays NA (not
  # estimable); a resample counts as failed when all its quantities are NA.
  where <- if (!is.null(what)) paste0(" ", what) else ""
  if (sum(ok) < 2L) {
    cli::cli_abort("{sum(!ok)} of {R} bootstrap resamples failed{where}; no variance can be computed.",
                   call = call)
  }
  if (!quiet && sum(!ok) > 0.1 * R) {
    cli::cli_warn("{sum(!ok)} of {R} bootstrap resamples failed{where}; the variance uses the other {sum(ok)}.",
                  call = call)
  }
  reps[ok, , drop = FALSE]
}

# Transformations for pooling: analysis scale and back.
scale_fun <- function(scale) {
  switch(scale,
         identity = list(to = identity, back = identity, d = function(p) rep(1, length(p))),
         log = list(to = log, back = exp, d = function(p) 1 / p),
         cloglog = list(to = function(p) log(-log(p)), back = function(q) exp(-exp(q)),
                        d = function(p) 1 / (p * log(p))),
         # cumulative incidence F, on the cloglog scale of 1 - F
         cloglog_inc = list(to = function(p) log(-log(1 - p)),
                            back = function(q) 1 - exp(-exp(q)),
                            d = function(p) 1 / ((1 - p) * -log(1 - p))))
}

# Rubin's rules for each quantity (columns of q and u, one row per
# imputation), on the analysis scale given per quantity; estimates and
# confidence limits are transformed back. `null` gives, per quantity, the
# value on the analysis scale tested by the p-value (NA for none).
pool_scaled <- function(q, u, scale, null, dfcom, conf.level) {
  q <- as.matrix(q)
  u <- as.matrix(u)
  m <- nrow(q)
  rows <- lapply(seq_len(ncol(q)), function(j) {
    qk <- q[, j]
    uk <- u[, j]
    if (anyNA(qk) || anyNA(uk) || any(!is.finite(qk))) {
      return(c(NA, NA, NA, NA, NA, NA))
    }
    if (m == 1L) {
      qbar <- qk
      tv <- uk
      df <- Inf
    } else {
      p <- mice::pool.scalar(qk, uk, n = dfcom + 1, k = 1)
      qbar <- p$qbar
      tv <- p$t
      df <- p$df
    }
    se <- sqrt(tv)
    crit <- stats::qt(1 - (1 - conf.level) / 2, df)
    back <- scale_fun(scale[j])$back
    lims <- sort(back(c(qbar - crit * se, qbar + crit * se)))
    pv <- if (is.na(null[j])) NA_real_ else 2 * stats::pt(-abs((qbar - null[j]) / se), df)
    c(back(qbar), se, df, lims, pv)
  })
  out <- as.data.frame(do.call(rbind, rows))
  names(out) <- c("estimate", "std.error", "df", "conf.low", "conf.high", "p.value")
  out
}
