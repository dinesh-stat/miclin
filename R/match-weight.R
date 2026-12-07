#' Match or weight, with or without multiple imputation
#'
#' `mi_match()` and `mi_weight()` estimate a propensity score and match or
#' weight patients, checking first that the treatment is binary and fully
#' observed.
#'
#' * On a **data frame** they call [MatchIt::matchit()] or
#'   [WeightIt::weightit()] directly.
#' * On imputed data (a **`mids`** or `mi_mids`) they call
#'   [MatchThem::matchthem()] or [MatchThem::weightthem()]. With
#'   `approach = "within"` (the default, recommended by Leyrat et al. 2019)
#'   the propensity score is estimated and the matching or weighting done in
#'   each imputed dataset; with `"across"` the propensity scores are averaged
#'   over imputations first.
#'
#' The result is the usual `matchit`, `weightit`, `mimids` or `wimids` object,
#' so MatchIt, WeightIt, MatchThem and cobalt functions still work on it,
#' with the extra class `"mi_causal"` and an attribute `"mi_causal_info"`
#' recording the design. [mi_balance()], [mi_ess()], [tbl_summary_mi()] and
#' [mi_model()] read that attribute.
#'
#' @section Estimands and restriction:
#' `mi_weight()` supports the average treatment effect (`"ATE"`), on the
#' treated (`"ATT"`), on the controls (`"ATC"`), in the overlap population
#' (`"ATO"`, overlap weights) and the matching-weights estimand (`"ATM"`).
#' With `restrict`, patients whose propensity score lies outside a range get
#' weight zero, which targets the effect in the population with adequate
#' overlap (a "partial" ATE). `restrict = "crump"` uses the optimal range
#' \eqn{[\alpha, 1 - \alpha]} of Crump et al. (2009); `c(lo, hi)` sets the
#' bounds directly, for example `c(0.1, 0.9)`. The propensity scores are
#' those of the weighting model (or a logistic model when the method has
#' none), estimated in the full sample; the weights of the patients kept are
#' not re-estimated.
#'
#' @param data A data frame, or a `mids` or `mi_mids` object.
#' @param formula A formula `treatment ~ covariates` for the propensity score.
#' @param approach For imputed data: `"within"` or `"across"`.
#' @param method Matching method (see [MatchIt::matchit()]) or weighting
#'   method (see [WeightIt::weightit()]).
#' @param distance Distance measure for matching, see [MatchIt::matchit()].
#' @param estimand Target estimand: `"ATT"` by default for matching, `"ATE"`
#'   for weighting; see the section on estimands.
#' @param ratio Number of controls matched to each treated patient.
#' @param caliper,std.caliper Caliper width, by default in standard
#'   deviations of the distance measure. Use `caliper = NULL` for no caliper.
#' @param replace Match with replacement?
#' @param stabilize Stabilize the weights? Defaults to `TRUE` for the ATE,
#'   the only estimand for which it is available.
#' @param trim Optional quantile, such as `0.99`, at which to trim the
#'   weights with [WeightIt::trim()].
#' @param restrict Optional propensity score range: `"crump"` or a numeric
#'   vector `c(lo, hi)`. See the section on estimands.
#' @param ... Passed to the underlying matching or weighting function.
#'
#' @return A `matchit`, `weightit`, `mimids` or `wimids` object with the
#'   extra class `"mi_causal"`.
#' @references
#' Crump RK, Hotz VJ, Imbens GW, Mitnik OA (2009). Dealing with limited
#' overlap in estimation of average treatment effects. *Biometrika* 96,
#' 187-199.
#'
#' Leyrat C, Seaman SR, White IR, et al. (2019). Propensity score analysis
#' with partially observed covariates: how should multiple imputation be
#' used? *Statistical Methods in Medical Research* 28, 3-19.
#' @export
#' @examples
#' ps <- treated ~ age + sex + diabetes + stage
#' cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
#' w <- mi_weight(cc, ps, estimand = "ATO")
#' mi_ess(w)
#' \donttest{
#' imp <- mi_impute(miclin_cohort, treatment = "treated", time = "time",
#'                  event = "event", id = "id", m_rule = "fixed", m = 3,
#'                  seed = 1, check = FALSE)
#' ps <- treated ~ age + sex + bmi + diabetes + stage + smoking + egfr + crp
#' matched <- mi_match(imp, ps)
#' weighted <- mi_weight(imp, ps, restrict = "crump")
#' mi_ess(weighted)
#' }
mi_match <- function(data, formula, ...) {
  UseMethod("mi_match")
}

#' @rdname mi_match
#' @export
mi_match.mids <- function(data, formula, approach = c("within", "across"),
                          method = "nearest", distance = "glm",
                          estimand = "ATT", ratio = 1, caliper = 0.2,
                          std.caliper = TRUE, replace = FALSE, ...) {
  approach <- rlang::arg_match(approach)
  treatment <- check_treatment(data$data, formula)
  args <- list(formula = formula, datasets = as_plain_mids(data),
               approach = approach, method = method, distance = distance,
               estimand = estimand, ratio = ratio, caliper = caliper,
               std.caliper = std.caliper, replace = replace, ...)
  if (is.null(caliper)) args$caliper <- NULL
  out <- quietly(do.call(MatchThem::matchthem, args))
  as_mi_causal(out, list(
    type = "matching", approach = approach, estimand = estimand,
    formula = formula, treatment = treatment, method = method,
    ratio = ratio, caliper = caliper, replace = replace, trim = NULL,
    restrict = NULL, m = length(out$models)
  ))
}

#' @rdname mi_match
#' @export
mi_match.data.frame <- function(data, formula, method = "nearest",
                                distance = "glm", estimand = "ATT",
                                ratio = 1, caliper = 0.2, std.caliper = TRUE,
                                replace = FALSE, ...) {
  treatment <- check_treatment(data, formula)
  args <- list(formula = formula, data = data, method = method,
               distance = distance, estimand = estimand, ratio = ratio,
               caliper = caliper, std.caliper = std.caliper,
               replace = replace, ...)
  if (is.null(caliper)) args$caliper <- NULL
  out <- do.call(MatchIt::matchit, args)
  as_mi_causal(out, list(
    type = "matching", approach = NA_character_, estimand = estimand,
    formula = formula, treatment = treatment, method = method,
    ratio = ratio, caliper = caliper, replace = replace, trim = NULL,
    restrict = NULL, m = 1L, data = data
  ))
}

#' @export
mi_match.default <- function(data, formula, ...) {
  cli::cli_abort(
    "{.arg data} must be a data frame or a {.cls mids} object, not {.cls {class(data)[1]}}."
  )
}

#' @rdname mi_match
#' @export
mi_weight <- function(data, formula, ...) {
  UseMethod("mi_weight")
}

#' @rdname mi_match
#' @export
mi_weight.mids <- function(data, formula, approach = c("within", "across"),
                           method = "glm", estimand = "ATE", stabilize = NULL,
                           trim = NULL, restrict = NULL, ...) {
  approach <- rlang::arg_match(approach)
  treatment <- check_treatment(data$data, formula)
  check_weight_args(estimand, trim, restrict)
  stabilize <- resolve_stabilize(stabilize, estimand)
  args <- list(formula, datasets = as_plain_mids(data), approach = approach,
               method = method, estimand = estimand, ...)
  if (stabilize) args$stabilize <- TRUE
  out <- quietly(do.call(MatchThem::weightthem, args))
  out$models <- lapply(seq_along(out$models), function(i) {
    w <- out$models[[i]]
    if (!is.null(restrict)) {
      w <- restrict_weights(w, restrict, formula, mice::complete(data, action = i))
    }
    if (!is.null(trim)) w <- suppressMessages(WeightIt::trim(w, at = trim))
    w
  })
  as_mi_causal(out, list(
    type = "weighting", approach = approach, estimand = estimand,
    formula = formula, treatment = treatment, method = method,
    stabilize = stabilize, replace = FALSE, trim = trim, restrict = restrict,
    m = length(out$models)
  ))
}

#' @rdname mi_match
#' @export
mi_weight.data.frame <- function(data, formula, method = "glm",
                                 estimand = "ATE", stabilize = NULL,
                                 trim = NULL, restrict = NULL, ...) {
  treatment <- check_treatment(data, formula)
  check_weight_args(estimand, trim, restrict)
  stabilize <- resolve_stabilize(stabilize, estimand)
  args <- list(formula, data = data, method = method, estimand = estimand, ...)
  if (stabilize) args$stabilize <- TRUE
  out <- do.call(WeightIt::weightit, args)
  if (!is.null(restrict)) out <- restrict_weights(out, restrict, formula, data)
  if (!is.null(trim)) out <- suppressMessages(WeightIt::trim(out, at = trim))
  as_mi_causal(out, list(
    type = "weighting", approach = NA_character_, estimand = estimand,
    formula = formula, treatment = treatment, method = method,
    stabilize = stabilize, replace = FALSE, trim = trim, restrict = restrict,
    m = 1L, data = data
  ))
}

#' @export
mi_weight.default <- function(data, formula, ...) {
  cli::cli_abort(
    "{.arg data} must be a data frame or a {.cls mids} object, not {.cls {class(data)[1]}}."
  )
}

resolve_stabilize <- function(stabilize, estimand, call = rlang::caller_env()) {
  ate <- identical(toupper(estimand), "ATE")
  stabilize <- stabilize %||% ate
  if (isTRUE(stabilize) && !ate) {
    cli::cli_abort("{.arg stabilize} is only available for {.code estimand = \"ATE\"}.",
                   call = call)
  }
  isTRUE(stabilize)
}

check_weight_args <- function(estimand, trim, restrict, call = rlang::caller_env()) {
  ok <- c("ATE", "ATT", "ATC", "ATO", "ATM")
  if (!is.character(estimand) || length(estimand) != 1L || !toupper(estimand) %in% ok) {
    cli::cli_abort("{.arg estimand} must be one of {.val {ok}}.", call = call)
  }
  if (!is.null(trim) &&
      (!is.numeric(trim) || length(trim) != 1L || trim <= 0 || trim >= 1)) {
    cli::cli_abort("{.arg trim} must be a single quantile between 0 and 1, such as 0.99.",
                   call = call)
  }
  if (!is.null(restrict) && !identical(restrict, "crump") &&
      !(is.numeric(restrict) && length(restrict) == 2L &&
        restrict[1] >= 0 && restrict[2] <= 1 && restrict[1] < restrict[2])) {
    cli::cli_abort("{.arg restrict} must be {.val crump} or {.code c(lo, hi)} within [0, 1].",
                   call = call)
  }
  invisible()
}

#' Optimal propensity score bounds of Crump et al. (2009)
#'
#' Returns \eqn{\alpha} such that keeping patients with propensity score in
#' \eqn{[\alpha, 1 - \alpha]} minimises the variance of the estimated
#' average treatment effect under homoscedasticity. \eqn{\alpha = 0} means
#' no restriction is needed.
#'
#' @param ps Propensity scores.
#' @return A number in \eqn{[0, 0.5)}.
#' @export
#' @examples
#' crump_alpha(stats::plogis(stats::rnorm(500, sd = 2)))
crump_alpha <- function(ps) {
  if (!is.numeric(ps) || anyNA(ps) || any(ps <= 0 | ps >= 1)) {
    cli::cli_abort("{.arg ps} must be propensity scores strictly between 0 and 1.")
  }
  g <- 1 / (ps * (1 - ps))
  if (max(g) <= 2 * mean(g)) return(0)
  gs <- sort(g)
  running <- cumsum(gs) / seq_along(gs)
  k <- max(which(gs <= 2 * running))
  gamma <- 2 * running[k]
  0.5 - sqrt(0.25 - 1 / gamma)
}

restrict_weights <- function(w, restrict, formula, data) {
  ps <- w$ps
  if (is.null(ps)) {
    fit <- stats::glm(formula, family = stats::binomial(), data = data)
    ps <- stats::fitted(fit)
  }
  bounds <- if (identical(restrict, "crump")) {
    a <- crump_alpha(ps)
    c(a, 1 - a)
  } else {
    restrict
  }
  out <- ps < bounds[1] | ps > bounds[2]
  w$weights[out] <- 0
  attr(w, "mi_restrict") <- list(bounds = bounds, n_dropped = sum(out))
  w
}

# Run code without MatchThem's progress lines on the console.
quietly <- function(expr) {
  out <- NULL
  utils::capture.output(out <- suppressMessages(expr))
  out
}

as_plain_mids <- function(imp) {
  class(imp) <- "mids"
  imp
}

as_mi_causal <- function(x, info) {
  class(x) <- unique(c(class(x), "mi_causal"))
  attr(x, "mi_causal_info") <- info
  x
}

check_treatment <- function(data, formula, call = rlang::caller_env()) {
  if (!inherits(formula, "formula") || length(formula) != 3L) {
    cli::cli_abort("{.arg formula} must be a two-sided formula {.code treatment ~ covariates}.",
                   call = call)
  }
  treatment <- all.vars(formula[[2]])
  if (length(treatment) != 1L) {
    cli::cli_abort("The left side of {.arg formula} must be a single treatment column.",
                   call = call)
  }
  check_columns(c(treatment, setdiff(all.vars(formula[[3]]), ".")), data,
                "formula", call = call)
  tr <- data[[treatment]]
  if (anyNA(tr)) {
    cli::cli_abort(c(
      "The treatment {.val {treatment}} must be fully observed.",
      "x" = "It has {sum(is.na(tr))} missing value{?s}."
    ), call = call)
  }
  if (length(unique(tr)) != 2L) {
    cli::cli_abort(c(
      "The treatment {.val {treatment}} must be binary.",
      "x" = "It has {length(unique(tr))} distinct value{?s}."
    ), call = call)
  }
  treatment
}

is_causal <- function(x) {
  inherits(x, c("mimids", "wimids", "matchit", "weightit"))
}

is_mi_causal <- function(x) inherits(x, c("mimids", "wimids"))

causal_info <- function(x) {
  info <- attr(x, "mi_causal_info")
  if (!is.null(info)) return(info)
  # An object made directly with MatchThem, MatchIt or WeightIt.
  if (is_mi_causal(x)) {
    first <- x$models[[1]]
    type <- if (inherits(x, "mimids")) "matching" else "weighting"
    m <- length(x$models)
    approach <- x$approach
  } else {
    first <- x
    type <- if (inherits(x, "matchit")) "matching" else "weighting"
    m <- 1L
    approach <- NA_character_
  }
  f <- stats::formula(first)
  list(type = type, approach = approach,
       estimand = first$estimand %||% first$info$estimand,
       formula = f, treatment = all.vars(f[[2]]),
       method = first$method %||% first$info$method %||% NA_character_,
       replace = isTRUE(first$info$replace), trim = NULL, restrict = NULL,
       m = m, data = NULL)
}

# Data of a complete-data matchit/weightit object.
causal_base_data <- function(x, call = rlang::caller_env()) {
  d <- causal_info(x)$data
  if (is.null(d)) {
    cli::cli_abort(
      "Cannot find the data; make the object with {.fn mi_match} or {.fn mi_weight}.",
      call = call
    )
  }
  d
}

# Completed data for imputation i with a `weights` column. For matching,
# only the matched rows unless `all = TRUE`.
causal_data <- function(x, i, all = FALSE) {
  if (is_mi_causal(x)) {
    d <- MatchThem::complete(x, action = i)
  } else if (inherits(x, "matchit")) {
    d <- MatchIt::match_data(x, data = causal_base_data(x), drop.unmatched = FALSE)
  } else if (inherits(x, "weightit")) {
    d <- causal_base_data(x)
    d$weights <- x$weights
  } else if (mice::is.mids(x)) {
    return(mice::complete(x, action = i))
  } else {
    return(x)
  }
  if (inherits(x, c("mimids", "matchit")) && !all) {
    d <- d[d$weights > 0, , drop = FALSE]
  }
  d
}

n_imputations <- function(x) {
  if (is_mi_causal(x)) return(length(x$models))
  if (mice::is.mids(x)) return(x$m)
  1L
}

check_causal <- function(x, arg = "x", call = rlang::caller_env()) {
  if (!is_causal(x)) {
    cli::cli_abort(
      "{.arg {arg}} must come from {.fn mi_match} or {.fn mi_weight}, not {.cls {class(x)[1]}}.",
      call = call
    )
  }
  invisible(x)
}

#' Effective sample size per arm
#'
#' For weighting, the effective sample size of each arm is
#' \eqn{(\sum w)^2 / \sum w^2} (Kish). For matching it is the number of
#' matched patients in each arm (patients with a non-zero weight).
#'
#' @param x A result of [mi_match()] or [mi_weight()].
#' @return A data frame with columns `imputation` (`"1"`, `"2"`, ... and,
#'   for imputed data, `"mean"`), `arm`, `n` (patients in the arm before
#'   matching or weighting) and `ess`.
#' @export
#' @examples
#' cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
#' mi_ess(mi_weight(cc, treated ~ age + sex + stage))
mi_ess <- function(x) {
  check_causal(x)
  info <- causal_info(x)
  m <- n_imputations(x)
  rows <- lapply(seq_len(m), function(i) {
    d <- causal_data(x, i, all = TRUE)
    tr <- d[[info$treatment]]
    arms <- sort(unique(tr))
    do.call(rbind, lapply(arms, function(a) {
      w <- d$weights[tr == a]
      ess <- if (info$type == "matching") sum(w > 0) else sum(w)^2 / sum(w^2)
      data.frame(imputation = as.character(i), arm = as.character(a),
                 n = length(w), ess = ess, stringsAsFactors = FALSE)
    }))
  })
  out <- do.call(rbind, rows)
  if (m > 1L) {
    avg <- stats::aggregate(cbind(n, ess) ~ arm, data = out, FUN = mean)
    avg$imputation <- "mean"
    out <- rbind(out, avg[, names(out)])
  }
  rownames(out) <- NULL
  out
}
