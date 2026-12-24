#' Check miclin against the packages it builds on
#'
#' `mi_selfcheck()` simulates a small cohort ([mi_simulate()]) and checks
#' that miclin's results equal those of the reference implementations on
#' the installed package versions: the weights of [mi_weight()] against
#' [WeightIt::weightit()], the matching of [mi_match()] against
#' [MatchIt::matchit()], the pooling of [mi_cox()] against [mice::pool()],
#' the Cox model and Kaplan-Meier curve against 'survival', the weighted
#' descriptive table against 'survey', and, when installed, the RMST against
#' 'survRM2'. Run it after updating packages, or as part of a validation
#' record.
#'
#' @param n Patients in the simulated cohort.
#' @param seed Seed for the simulation and imputation (the session's random
#'   number stream is kept).
#' @return An object of class `"mi_selfcheck"`: a data frame with `check`,
#'   `reference`, `difference` (largest absolute difference), `tolerance`
#'   and `pass`, with the attribute `versions`.
#' @export
#' @examples
#' \donttest{
#' mi_selfcheck()
#' }
mi_selfcheck <- function(n = 400L, seed = 1L) {
  check_count(n, "n", min = 100L)
  rows <- with_kept_seed(seed, {
    d <- mi_simulate(n, missing = 0.15, seed = seed)
    cc <- d[stats::complete.cases(d), ]
    ps <- treated ~ age + sex + stage + biomarker
    sf <- survival::Surv(time, event) ~ treated
    out <- list()
    add <- function(check, reference, a, b, tol = 1e-8) {
      diff <- tryCatch(max(abs(as.numeric(a) - as.numeric(b))), error = function(e) NA_real_)
      out[[length(out) + 1L]] <<- data.frame(check = check, reference = reference,
                                             difference = diff, tolerance = tol,
                                             pass = isTRUE(diff <= tol),
                                             stringsAsFactors = FALSE)
    }
    w <- mi_weight(cc, ps)
    add("Propensity score weights (ATE)", "WeightIt::weightit()", w$weights,
        WeightIt::weightit(ps, data = cc, method = "glm", estimand = "ATE", stabilize = TRUE)$weights)
    mt <- mi_match(cc, ps)
    add("Nearest-neighbour matching weights (ATT)", "MatchIt::matchit()", mt$weights,
        MatchIt::matchit(ps, data = cc, method = "nearest", estimand = "ATT")$weights)
    f <- mi_cox(cc, survival::Surv(time, event) ~ treated + age)
    ref <- survival::coxph(survival::Surv(time, event) ~ treated + age, data = cc)
    add("Cox model", "survival::coxph()", c(stats::coef(f$fit), sqrt(diag(stats::vcov(f$fit)))),
        c(stats::coef(ref), sqrt(diag(stats::vcov(ref)))))
    km <- mi_km(cc, sf)
    skm <- survival::survfit(sf, data = cc)
    add("Kaplan-Meier curve", "survival::survfit()", km$fits[[1]]$surv, skm$surv)
    imp <- suppressWarnings(mice::mice(d[c("age", "sex", "stage", "biomarker", "treated",
                                           "time", "event")],
                                       m = 3, maxit = 3, printFlag = FALSE, seed = seed))
    pm <- suppressMessages(mi_cox(imp, survival::Surv(time, event) ~ treated + age))
    mp <- summary(mice::pool(with(imp, survival::coxph(survival::Surv(time, event) ~ treated + age))))
    add("Pooling over imputations (Rubin's rules)", "mice::pool()",
        c(pm$pooled$pooled$estimate, summary(pm$pooled)$std.error),
        c(mp$estimate, mp$std.error))
    tb <- tbl_summary_mi(w, by = "treated", include = "age", statistic = list(age = "{mean}"),
                         digits = list(age = 6))
    dd <- causal_data(w, 1)
    des <- survey::svydesign(ids = ~1, weights = ~weights, data = dd)
    sv <- survey::svyby(~age, ~treated, des, survey::svymean)
    got <- as.numeric(unlist(tb$table_body[tb$table_body$variable == "age",
                                            c("stat_1", "stat_2")]))
    add("Weighted descriptive table (mean)", "survey::svymean()", got, sv$age, tol = 1e-5)
    if (requireNamespace("survRM2", quietly = TRUE)) {
      r <- suppressMessages(mi_rmst(cc, sf, tau = 3))
      rr <- survRM2::rmst2(cc$time, cc$event, cc$treated, tau = 3)
      add("Restricted mean survival time", "survRM2::rmst2()",
          r$estimate[1:2], c(rr$RMST.arm0$rmst[1], rr$RMST.arm1$rmst[1]), tol = 1e-6)
    }
    do.call(rbind, out)
  })
  pkgs <- c("miclin", "WeightIt", "MatchIt", "mice", "survival", "survey", "gtsummary",
            "survRM2")
  pkgs <- pkgs[vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  versions <- c(R = paste(R.version$major, R.version$minor, sep = "."),
                vapply(pkgs, function(p) as.character(utils::packageVersion(p)), character(1)))
  rownames(rows) <- NULL
  structure(rows, class = c("mi_selfcheck", "data.frame"), versions = versions)
}

#' @export
print.mi_selfcheck <- function(x, ...) {
  if (is.null(attr(x, "versions"))) return(NextMethod())
  cli::cli_h1("miclin self-check")
  for (i in seq_len(nrow(x))) {
    r <- x[i, ]
    msg <- paste0(r$check, " vs {.fn ", sub("\\(\\)$", "", r$reference), "}: largest difference ",
                  trimws(formatC(r$difference, format = "g", digits = 2)))
    if (isTRUE(r$pass)) cli::cli_alert_success(msg) else cli::cli_alert_danger(msg)
  }
  v <- attr(x, "versions")
  cli::cli_text("")
  cli::cli_text("{sum(x$pass)} of {nrow(x)} checks passed. Versions: \\
                {paste(names(v), v, collapse = ', ')}.")
  invisible(x)
}
