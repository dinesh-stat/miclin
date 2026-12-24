# Delayed entry (left truncation) ------------------------------------------------

# Turn Surv(time, event) ~ rhs into Surv(entry, time, event) ~ rhs.
add_entry <- function(formula, entry, call = rlang::caller_env()) {
  if (is.null(entry)) return(formula)
  if (!is.character(entry) || length(entry) != 1L) {
    cli::cli_abort("{.arg entry} must be the name of the entry time column.", call = call)
  }
  lhs <- formula[[2]]
  if (!is_surv_call(lhs)) {
    cli::cli_abort("{.arg entry} needs a {.code Surv(time, event)} outcome.", call = call)
  }
  args <- as.list(lhs)[-1]
  nm <- names(args) %||% rep("", length(args))
  if (sum(!nm %in% c("type", "origin")) != 2L) {
    cli::cli_abort(c(
      "{.arg entry} needs a {.code Surv(time, event)} outcome with two arguments.",
      "i" = "The formula already has a start time: leave {.arg entry} out."
    ), call = call)
  }
  new <- as.call(c(lhs[[1]], list(as.name(entry)), args))
  formula[[2]] <- new
  formula
}

# Entry, exit and event of the analysis rows of a counting-process formula.
entry_data <- function(d, formula) {
  environment(formula) <- environment()
  lhs <- stats::as.formula(call("~", formula[[2]]))
  environment(lhs) <- environment()
  y <- stats::model.frame(lhs, data = d, na.action = stats::na.omit)[[1]]
  list(entry = y[, 1], exit = y[, 2], event = as.integer(y[, 3] > 0))
}

check_entry_times <- function(d, formula, call = rlang::caller_env()) {
  args <- as.list(formula[[2]])[-1]
  nm <- names(args) %||% rep("", length(args))
  args <- args[!nm %in% c("type", "origin")]
  en <- eval(args[[1]], d, environment(formula))
  ex <- eval(args[[2]], d, environment(formula))
  bad <- sum(en >= ex, na.rm = TRUE)
  if (bad > 0L) {
    cli::cli_abort(c(
      "The entry time must be before the end of follow-up.",
      "x" = "{bad} patient{?s} enter at or after their exit time."
    ), call = call)
  }
  invisible()
}

# Conditional Kendall's tau of entry and exit times (Martin and Betensky
# 2005): over pairs that are comparable (both at risk at the smaller exit
# time, max(L) <= min(X), and the smaller exit time an event), the mean of
# sign((L_i - L_j)(X_i - X_j)). The variance is that of the ratio of the
# two U-statistics, from their Hajek projections.
conditional_kendall <- function(entry, exit, event, chunk = 400L) {
  n <- length(entry)
  a <- b <- numeric(n)
  for (start in seq(1L, n, by = chunk)) {
    i <- start:min(n, start + chunk - 1L)
    dL <- outer(entry[i], entry, "-")
    dX <- outer(exit[i], exit, "-")
    mxL <- outer(entry[i], entry, pmax)
    mnX <- outer(exit[i], exit, pmin)
    ev_small <- ifelse(dX < 0, matrix(event[i], length(i), n),
                       matrix(event, length(i), n, byrow = TRUE))
    B <- mxL <= mnX & ev_small == 1L & dX != 0
    a[i] <- rowSums(sign(dL * dX) * B)
    b[i] <- rowSums(B)
  }
  if (sum(b) == 0) return(c(tau = NA_real_, se = NA_real_))
  tau <- sum(a) / sum(b)
  c(tau = tau, se = sqrt(4 * sum((a - tau * b)^2) / sum(b)^2))
}

#' Quasi-independence of entry and event times
#'
#' Analyses with delayed entry (left truncation), such as `mi_cox(entry =
#' )`, assume that the time of entry and the time to the event are
#' independent in the region where they can be observed (quasi-
#' independence). `mi_quasi_independence()` tests this with the
#' conditional Kendall's tau of Martin and Betensky (2005), which extends
#' Tsai's (1990) test to censored data: among pairs of patients both at risk
#' at the smaller of their exit times, with that time an event, it is the
#' average concordance of entry and exit times. A tau far from 0 means that
#' patients who enter later tend to have later (or earlier) events, and
#' that analyses with delayed entry are biased.
#'
#' On imputed data the test is done in each imputation and tau is pooled by
#' Rubin's rules. The variance is that of a ratio of U-statistics. With
#' more than `max_n` patients the test uses a random sample of `max_n`
#' patients (drawn with `seed`; the session's random number stream is
#' restored), since it compares all pairs.
#'
#' @param x A data frame, `mids`, or a result of [mi_match()] or
#'   [mi_weight()].
#' @param formula `Surv(time, event) ~ ...`; only the outcome is used.
#' @param entry Name of the entry time column.
#' @param max_n Largest number of patients used.
#' @param seed Seed for the sample when there are more than `max_n`
#'   patients.
#' @return An object of class `"mi_quasi_independence"`: a data frame with
#'   `tau`, `std.error`, `statistic` (z), `p.value` and `n`. It has a
#'   `print()` method.
#' @references Tsai WY (1990). Testing the assumption of independence of
#'   truncation time and failure time. *Biometrika* 77, 169-177.
#'
#'   Martin EC, Betensky RA (2005). Testing quasi-independence of failure
#'   and truncation times via conditional Kendall's tau. *Journal of the
#'   American Statistical Association* 100, 484-492.
#' @export
#' @examples
#' set.seed(1)
#' n <- 300
#' d <- data.frame(entry = stats::runif(n, 0, 2), t_event = stats::rexp(n, 0.3))
#' # patients are only seen if the event comes after entry
#' d <- d[d$t_event > d$entry, ]
#' d$time <- pmin(d$t_event, d$entry + 5)
#' d$event <- as.integer(d$t_event <= d$entry + 5)
#' mi_quasi_independence(d, survival::Surv(time, event) ~ 1, entry = "entry")
mi_quasi_independence <- function(x, formula, entry, max_n = 5000L, seed = 1) {
  check_count(max_n, "max_n", min = 10L)
  if (!inherits(formula, "formula") || length(formula) != 3L) {
    cli::cli_abort("{.arg formula} must be a formula such as {.code Surv(time, event) ~ 1}.")
  }
  f <- add_entry(formula, entry)
  m <- n_imputations(x)
  per <- with_kept_seed(seed, lapply(seq_len(m), function(i) {
    d <- causal_data(x, i)
    check_columns(entry, d, "entry")
    e <- entry_data(d, f)
    n <- length(e$entry)
    keep <- if (n > max_n) sort(sample.int(n, max_n)) else seq_len(n)
    c(conditional_kendall(e$entry[keep], e$exit[keep], e$event[keep]), n = length(keep))
  }))
  q <- matrix(vapply(per, `[[`, numeric(1), "tau"), ncol = 1)
  u <- matrix(vapply(per, function(p) p[["se"]]^2, numeric(1)), ncol = 1)
  n <- mean(vapply(per, `[[`, numeric(1), "n"))
  pooled <- pool_scaled(q, u, scale = "identity", null = 0, dfcom = max(1, n - 1),
                        conf.level = 0.95)
  out <- data.frame(tau = pooled$estimate, std.error = pooled$std.error,
                    statistic = pooled$estimate / pooled$std.error,
                    p.value = pooled$p.value, n = n)
  structure(out, class = c("mi_quasi_independence", "data.frame"), m = m,
            sampled = any(vapply(per, `[[`, numeric(1), "n") < nrow(causal_data(x, 1L))))
}

#' @export
print.mi_quasi_independence <- function(x, ...) {
  if (is.null(attr(x, "m"))) return(NextMethod())
  cli::cli_h1("Quasi-independence of entry and event times")
  cli::cli_bullets(c(
    "*" = "Conditional Kendall's tau {sprintf('%.3f', x$tau)} (SE {sprintf('%.3f', x$std.error)}), \\
           p = {format.pval(x$p.value, digits = 2)}{if (attr(x, 'm') > 1L) paste0(', pooled over ', attr(x, 'm'), ' imputations') else ''}.",
    "i" = if (isTRUE(attr(x, "sampled"))) "Computed on a random sample of {round(x$n)} patients.",
    "i" = if (!is.na(x$p.value) && x$p.value < 0.05) "Entry and event times look dependent: analyses with delayed entry may be biased." else
      "No evidence against quasi-independence."
  ))
  invisible(x)
}

# Warn when the quasi-independence test rejects.
warn_quasi_independence <- function(x, formula, entry, call = rlang::caller_env()) {
  qi <- tryCatch(suppressWarnings(mi_quasi_independence(x, formula, entry)),
                 error = function(e) NULL)
  if (is.null(qi) || is.na(qi$p.value)) return(invisible(qi))
  if (qi$p.value < 0.05) {
    cli::cli_warn(c(
      "Entry and event times do not look quasi-independent (conditional Kendall's tau \\
       {sprintf('%.2f', qi$tau)}, p = {format.pval(qi$p.value, digits = 2)}).",
      "i" = "Analyses with delayed entry assume quasi-independence; see {.fn mi_quasi_independence}."
    ), class = "miclin_quasi_dependence", call = call)
  }
  invisible(qi)
}
