#' Write a methods paragraph
#'
#' `mi_report()` drafts a short methods paragraph from the objects of an
#' analysis: the imputation (an `mi_mids` from [mi_impute()]), the matching
#' or weighting (from [mi_match()] or [mi_weight()]) and the outcome model
#' (from [mi_model()]). Give any subset; the text covers what it is given.
#' It is a starting point to edit, not a finished text.
#'
#' @param ... Objects to describe: an `mi_mids`, an `mi_causal` object, an
#'   `mi_pooled` or `mi_single` model, in any order.
#' @param threshold SMD threshold used to summarise balance.
#' @return A character string of class `"mi_report"`, printed wrapped.
#' @export
#' @examples
#' \donttest{
#' imp <- mi_impute(miclin_cohort, treatment = "treated", time = "time",
#'                  event = "event", id = "id", m_rule = "fixed", m = 3,
#'                  seed = 1, check = FALSE)
#' w <- mi_weight(imp, treated ~ age + sex + bmi + diabetes + stage +
#'                  smoking + egfr + crp)
#' fit <- mi_cox(w, survival::Surv(time, event) ~ treated)
#' mi_report(imp, w, fit)
#' }
mi_report <- function(..., threshold = 0.1) {
  objs <- list(...)
  if (length(objs) == 0L) cli::cli_abort("Give at least one object to describe.")
  parts <- character()
  for (o in objs) {
    part <- if (inherits(o, "mi_mids")) {
      report_imputation(o)
    } else if (is_causal(o)) {
      report_causal(o, threshold)
    } else if (inherits(o, c("mi_pooled", "mi_single"))) {
      report_model(o)
    } else {
      cli::cli_abort("Cannot describe an object of class {.cls {class(o)[1]}}.")
    }
    parts <- c(parts, part)
  }
  structure(paste(parts, collapse = " "), class = "mi_report")
}

#' @export
print.mi_report <- function(x, ...) {
  cat(strwrap(unclass(x), width = 80), sep = "\n")
  invisible(x)
}

report_imputation <- function(imp) {
  plan <- attr(imp, "mi_plan")
  meth <- imp$method[imp$method != ""]
  by_method <- tapply(names(meth), meth, function(v) paste(v, collapse = ", "))
  meth_text <- paste(paste0(method_name(names(by_method)), " for ", by_method),
                     collapse = "; ")
  pct <- if (!is.null(plan)) {
    v <- plan$reasons
    if (!is.null(v) && "pct_missing" %in% names(v)) {
      inc <- v[v$pct_missing > 0, , drop = FALSE]
      if (nrow(inc)) {
        paste0(" Missing data ranged from ", fmt_pct(min(inc$pct_missing), 0),
               " to ", fmt_pct(max(inc$pct_missing), 0), " per variable.")
      } else ""
    } else ""
  } else ""
  rule <- plan$m_details$rule %||% "fixed"
  m_text <- switch(rule,
    von_hippel = " The number of imputations was chosen with the two-stage rule of von Hippel (2020).",
    white = " The number of imputations was at least the percentage of incomplete cases (White, Royston and Wood 2011).",
    "")
  surv <- if (!is.null(plan$roles$causes)) {
    paste0(" The imputation models included the treatment and, for each cause of failure (",
           paste(plan$roles$causes, collapse = ", "),
           "), an event indicator and the cause-specific Nelson-Aalen cumulative hazard ",
           "(Bartlett and Taylor 2016); follow-up time was not used directly.")
  } else if (!is.null(plan$roles$event)) {
    " The imputation models included the treatment, the event indicator and the Nelson-Aalen estimate of the cumulative hazard (White and Royston 2009); follow-up time was not used directly."
  } else ""
  if (identical(attr(imp, "mi_engine"), "smcfcs")) {
    info <- attr(imp, "mi_smcfcs")
    sm_names <- c(norm = "normal linear regression", logreg = "logistic regression",
                  mlogit = "multinomial logistic regression",
                  podds = "proportional odds regression")
    by_sm <- tapply(names(info$method), info$method, function(v) paste(v, collapse = ", "))
    sm_text <- paste(paste0(sm_names[names(by_sm)], " for ", by_sm), collapse = "; ")
    return(paste0(
      "Missing covariate values were handled by substantive model compatible ",
      "fully conditional specification multiple imputation (R package smcfcs; ",
      "Bartlett et al. 2015), with the substantive model ",
      paste(deparse(attr(imp, "mi_smformula"), width.cutoff = 500L), collapse = ""),
      " (", info$smtype, "), creating m = ", imp$m, " imputed datasets with ",
      rule_iterations(attr(imp, "mi_plan")), " iterations (seed ",
      attr(imp, "mi_seed") %||% "not recorded", ").", pct, m_text,
      " Variables were imputed with ", sm_text, "."
    ))
  }
  paste0(
    "Missing covariate values were handled by multiple imputation by chained equations ",
    "(R package mice), creating m = ", imp$m, " imputed datasets with ", imp$iteration,
    " iterations (seed ", attr(imp, "mi_seed") %||% "not recorded", ").", pct, m_text,
    " Variables were imputed with ", meth_text, ".", surv
  )
}

rule_iterations <- function(plan) plan$maxit %||% NA_integer_

method_name <- function(m) {
  lookup <- c(pmm = "predictive mean matching", norm = "Bayesian linear regression",
              logreg = "logistic regression", polyreg = "multinomial logistic regression",
              polr = "proportional odds regression", cart = "classification and regression trees",
              rf = "random forests", sample = "random sampling")
  out <- lookup[m]
  out <- ifelse(is.na(out), m, out)
  ifelse(startsWith(m, "~"), paste0("passive imputation (", m, ")"), out)
}

report_causal <- function(x, threshold) {
  info <- causal_info(x)
  est <- switch(toupper(info$estimand),
                ATE = "average treatment effect (ATE)",
                ATT = "average treatment effect in the treated (ATT)",
                ATC = "average treatment effect in the controls (ATC)",
                ATO = "average treatment effect in the overlap population (ATO, overlap weights)",
                ATM = "average treatment effect in the matching-weights population (ATM)",
                info$estimand)
  covs <- paste(setdiff(all.vars(info$formula[[3]]), "."), collapse = ", ")
  how <- if (info$type == "matching") {
    paste0(info$ratio %||% 1, ":1 ", info$method, " matching",
           if (!is.null(info$caliper)) paste0(" with a caliper of ", info$caliper,
                                              " standard deviations of the propensity score") else "",
           if (isTRUE(info$replace)) ", with replacement" else ", without replacement")
  } else {
    paste0("propensity score weighting (method \"", info$method, "\")",
           if (isTRUE(info$stabilize)) " with stabilized weights" else "",
           if (!is.null(info$restrict)) ", restricted to patients with adequate overlap" else "",
           truncate_text(info$truncate))
  }
  rs <- restrict_summary(x)
  if (!is.null(rs)) {
    est <- paste0("partial ", est, " in the population with propensity scores between ",
                  formatC(rs$lo, format = "f", digits = 2), " and ",
                  formatC(rs$hi, format = "f", digits = 2), " (",
                  round(rs$n_excluded, 1), " patients excluded",
                  if (is_mi_causal(x)) ", on average over imputations" else "", ")")
  }
  k <- target_dropped(x)
  if (!is.null(k) && k > 0) {
    who <- if (toupper(info$estimand) == "ATT") "treated patients" else "controls"
    est <- paste0(est, ", restricted to the matched ", who, " (", round(k, 1), " ", who,
                  " had no match within the caliper",
                  if (is_mi_causal(x)) ", on average over imputations" else "", ")")
  }
  within <- if (is_mi_causal(x)) {
    if (identical(info$approach, "across")) " The propensity scores were averaged across imputations before matching or weighting." else
      " Propensity scores were estimated and matching or weighting performed within each imputed dataset (R package MatchThem)."
  } else ""
  bal <- tryCatch(mi_balance(x, stats = "mean.diffs"), error = function(e) NULL)
  bal_text <- if (!is.null(bal)) {
    b <- bal$Balance.Across.Imputations %||% bal$Balance
    b <- b[b$Type != "Distance", , drop = FALSE]
    after <- if (!is.null(bal$Balance.Across.Imputations)) {
      pmax(abs(b$Min.Diff.Adj), abs(b$Max.Diff.Adj))
    } else {
      abs(b$Diff.Adj)
    }
    what <- if (identical(attr(bal, "mi_statistic"), "correlation")) "treatment-covariate correlation" else
      "standardized mean difference"
    paste0(" After adjustment the largest absolute ", what, " was ",
           formatC(max(after, na.rm = TRUE), format = "f", digits = 3),
           if (max(after, na.rm = TRUE) < threshold) paste0(" (all below ", threshold, ").") else ".")
  } else ""
  arm <- if (isTRUE(info$continuous)) {
    paste0(" The treatment ", info$treatment, " was continuous; patients were weighted by the ",
           "stabilized inverse generalized propensity score, and balance is the weighted ",
           "correlation between the treatment and each covariate.")
  } else if (isTRUE(info$multi)) {
    paste0(" The treatment ", info$treatment, " had ", length(info$levels), " arms (",
           paste(info$levels, collapse = ", "), "), with a multinomial propensity score",
           if (!is.null(info$treated)) paste0("; the focal arm of the ATT was ", info$treated) else "",
           ".")
  } else if (!is.null(info$treated)) {
    paste0(" The treated arm was ", info$treatment, " = ", info$treated,
           " and the control arm ", info$treatment, " = ",
           paste(info$control, collapse = ", "), ".")
  } else ""
  paste0(
    "To estimate the ", est, ", the propensity score was modelled from ", covs,
    " and patients were balanced by ", how, ".", arm, within, bal_text
  )
}

report_model <- function(fit) {
  model <- switch(fit$family,
                  cox = "Cox proportional hazards model",
                  finegray = paste0("Fine-Gray subdistribution hazards model for ", fit$cause),
                  logistic = "logistic regression model",
                  linear = "linear regression model",
                  poisson = "Poisson regression model")
  w <- switch(fit$design, matching = " in the matched sample, with the matching weights",
              weighting = " with the estimated weights", weights = " with the supplied weights", "")
  pooled <- if (inherits(fit, "mi_pooled") && fit$m > 1L) {
    paste0(" Estimates from the ", fit$m,
           " imputed datasets were combined by Rubin's rules with Barnard-Rubin degrees of freedom",
           " (Barnard and Rubin 1999).")
  } else ""
  s <- summary(fit)
  k <- tryCatch(resolve_term(fit$treatment, as.character(s$term)),
                error = function(e) integer())
  row <- s[k, , drop = FALSE]
  res <- if (nrow(row) == 1L) {
    paste0(" The estimated ", names(s)[2], " for ", row$term, " was ",
           formatC(row[[2]], format = "f", digits = 2), " (95% CI ",
           formatC(row$conf.low, format = "f", digits = 2), " to ",
           formatC(row$conf.high, format = "f", digits = 2), ").")
  } else ""
  ph <- attr(fit, "ph_check")
  ph_text <- if (!is.null(ph) && is.finite(ph$share_p_below_05)) {
    paste0(" Proportional hazards were assessed with Schoenfeld residuals",
           if (inherits(fit, "mi_pooled")) paste0("; the global test had p < 0.05 in ",
                                                  fmt_pct(ph$share_p_below_05, 0), " of imputations.") else
             paste0(" (global p = ", signif(ph$p, 2), ")."))
  } else ""
  ref <- if (!is.null(fit$reference)) {
    paste0(" Each arm of ", fit$treatment, " was compared with the reference arm ",
           fit$reference, ".")
  } else ""
  paste0("The outcome was analysed with a ", model, w, ", using ", fit$variance, ".",
         fixed_weights_note(fit$design, fit$m, isTRUE(fit$bootstrap)),
         ref, pooled, res, ph_text)
}

truncate_text <- function(tr) {
  if (is.null(tr)) return("")
  at <- c(tr$lower %||% NA_real_, tr$upper %||% NA_real_)
  if (tr$type == "fixed") {
    parts <- c(if (!is.na(at[1])) paste("below at", at[1]),
               if (!is.na(at[2])) paste("above at", at[2]))
    return(paste0(", with weights truncated ", paste(parts, collapse = " and ")))
  }
  pct <- function(a) {
    v <- 100 * a
    lab <- trimws(formatC(v, format = "fg", digits = 3))
    if (v != round(v)) return(paste0(lab, "th"))
    last <- v %% 10
    teen <- v %% 100 %in% 11:13
    paste0(lab, if (teen) "th" else switch(as.character(last), "1" = "st", "2" = "nd", "3" = "rd", "th"))
  }
  parts <- c(if (!is.na(at[1])) pct(at[1]), if (!is.na(at[2])) pct(at[2]))
  side <- if (is.na(at[1])) " above" else if (is.na(at[2])) " below" else ""
  paste0(", with weights truncated", side, " at the ", paste(parts, collapse = " and "),
         " percentile", if (length(parts) > 1L) "s" else "",
         if (isTRUE(tr$by_arm)) " of each treatment arm" else "", " in each imputation")
}
