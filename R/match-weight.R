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
#'   Name the covariates: `treatment ~ .` is refused, because on imputed or
#'   survival data `.` would also pull in the outcome, the follow-up time,
#'   identifiers and helper columns such as `.nelson_aalen`, and conditioning
#'   the propensity score on the outcome biases the effect estimate.
#' @param approach For imputed data: `"within"` or `"across"`.
#' @param method Matching method (see [MatchIt::matchit()]) or weighting
#'   method (see [WeightIt::weightit()]).
#' @param distance Distance measure for matching, see [MatchIt::matchit()].
#' @param estimand Target estimand: `"ATT"` by default for matching, `"ATE"`
#'   for weighting; see the section on estimands.
#' @param ratio Number of controls matched to each treated patient.
#' @param caliper,std.caliper Caliper width, in standard deviations of the
#'   distance measure when `std.caliper = TRUE`. The default `NULL` uses no
#'   caliper, so every treated patient is matched and the estimand stays the
#'   ATT. A caliper such as `0.2` usually improves balance but can leave
#'   treated patients unmatched; the estimand is then the ATT in the matched
#'   treated, and the number left unmatched is reported in model notes and
#'   [mi_report()].
#' @param replace Match with replacement?
#' @param stabilize Stabilize the weights? Defaults to `TRUE` for the ATE,
#'   the only estimand for which it is available.
#' @param trim Optional upper quantile, such as `0.99`. Weights above this
#'   quantile of the non-zero weights of their treatment arm are lowered to
#'   it, in each imputation; small weights are not changed. This is
#'   `mi_trim_weights(x, upper = trim)`; use [mi_trim_weights()] for a lower
#'   bound or fixed values.
#' @param restrict Optional propensity score range: `"crump"` or a numeric
#'   vector `c(lo, hi)`. See the section on estimands.
#' @section Multi-arm treatments:
#' `mi_weight()` also accepts a treatment with 3 to 10 categories (a factor,
#' character or whole-number column). The propensity score is then
#' multinomial ([WeightIt::weightit()] with `method = "glm"` fits a
#' multinomial logistic model) and the estimand is the `"ATE"` or the
#' `"ATT"`, whose focal arm is named with `treated_level`. The treatment is
#' kept as a factor with the arms in level order, so [mi_model()],
#' [mi_km()], [mi_balance()] and [mi_ess()] report every arm. The first
#' level is the reference arm of outcome models; when `treated_level` names
#' a focal arm (needed for the ATT), it becomes the first level, so that
#' every other arm is compared with the focal arm. The model print says
#' which arm is the reference. `restrict` and the functions that
#' contrast two arms on the propensity score scale ([mi_ps_plot()],
#' [mi_overlap()], [mi_surv_contrast()], [mi_rmst()]) are not available.
#' `mi_match()` needs a binary treatment, as does 'MatchIt'.
#'
#' @section Continuous treatments:
#' With `continuous = TRUE`, `mi_weight()` weights a numeric treatment such
#' as a dose by the stabilized inverse generalized propensity score
#' (Hirano and Imbens 2004; Robins et al. 2000): the marginal density of
#' the treatment over its conditional density given the covariates, as
#' [WeightIt::weightit()] computes it for continuous treatments (with
#' `method = "glm"`, normal densities from a linear model). The estimand is
#' the average dose-response (`"ATE"`); `restrict` and `approach =
#' "across"` are not available and `trim` truncates over all patients.
#' Balance is the weighted correlation between the treatment and each
#' covariate ([mi_balance()], threshold 0.1), and [mi_dose_response()]
#' estimates the dose-response curve. Functions that compare two arms refuse
#' a continuous treatment.
#' @param continuous For `mi_weight()`: is the treatment continuous (a dose)?
#'   See the section on continuous treatments.
#' @param treated_level The value of the treatment that marks the treated
#'   arm (for a multi-arm treatment, the focal arm of the ATT). Not needed when the treatment is 0/1 or logical (1 or `TRUE` is
#'   treated); required for factors, characters and other codings, so the
#'   treated arm is never guessed from the level order. The treatment is
#'   recoded to 0/1 (1 = treated) in the data used for matching, weighting
#'   and later analyses, a message names the treated arm, and the labels are
#'   stored in the `mi_causal_info` attribute (`treated`, `control`) and
#'   reported by [mi_report()].
#' @param ... Passed to the underlying matching or weighting function.
#'
#' @return A `matchit`, `weightit`, `mimids` or `wimids` object with the
#'   extra class `"mi_causal"`.
#' @references
#' Crump RK, Hotz VJ, Imbens GW, Mitnik OA (2009). Dealing with limited
#' overlap in estimation of average treatment effects. *Biometrika* 96,
#' 187-199.
#'
#' Hirano K, Imbens GW (2004). The propensity score with continuous
#' treatments. In *Applied Bayesian Modeling and Causal Inference from
#' Incomplete-Data Perspectives*, 73-84. Wiley.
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
                          estimand = "ATT", ratio = 1, caliper = NULL,
                          std.caliper = TRUE, replace = FALSE,
                          treated_level = NULL, ...) {
  approach <- rlang::arg_match(approach)
  tc <- code_treatment(data, formula, treated_level)
  data <- tc$data
  formula <- tc$formula
  args <- list(formula = formula, datasets = as_plain_mids(data),
               approach = approach, method = method, distance = distance,
               estimand = estimand, ratio = ratio, caliper = caliper,
               std.caliper = std.caliper, replace = replace, ...)
  if (is.null(caliper)) args$caliper <- NULL
  out <- quietly(do.call(MatchThem::matchthem, args))
  as_mi_causal(out, list(
    type = "matching", approach = approach, estimand = estimand,
    formula = formula, treatment = tc$treatment, method = method,
    ratio = ratio, caliper = caliper, replace = replace, trim = NULL,
    restrict = NULL, m = length(out$models),
    treated = tc$treated, control = tc$control, args = list(...)
  ))
}

#' @rdname mi_match
#' @export
mi_match.data.frame <- function(data, formula, method = "nearest",
                                distance = "glm", estimand = "ATT",
                                ratio = 1, caliper = NULL, std.caliper = TRUE,
                                replace = FALSE, treated_level = NULL, ...) {
  tc <- code_treatment(data, formula, treated_level)
  data <- tc$data
  formula <- tc$formula
  args <- list(formula = formula, data = data, method = method,
               distance = distance, estimand = estimand, ratio = ratio,
               caliper = caliper, std.caliper = std.caliper,
               replace = replace, ...)
  if (is.null(caliper)) args$caliper <- NULL
  out <- do.call(MatchIt::matchit, args)
  as_mi_causal(out, list(
    type = "matching", approach = NA_character_, estimand = estimand,
    formula = formula, treatment = tc$treatment, method = method,
    ratio = ratio, caliper = caliper, replace = replace, trim = NULL,
    restrict = NULL, m = 1L, data = data,
    treated = tc$treated, control = tc$control, args = list(...)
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
                           trim = NULL, restrict = NULL,
                           treated_level = NULL, continuous = FALSE, ...) {
  approach <- rlang::arg_match(approach)
  check_flag(continuous, "continuous")
  tc <- code_treatment(data, formula, treated_level, multi = TRUE, continuous = continuous)
  data <- tc$data
  formula <- tc$formula
  check_weight_args(estimand, trim, restrict, continuous = continuous)
  if (continuous && approach == "across") {
    cli::cli_abort("A continuous treatment has no propensity score to average: use {.code approach = \"within\"}.")
  }
  extra <- multi_arm_args(tc, estimand, restrict)
  stabilize <- if (continuous) continuous_stabilize(stabilize) else resolve_stabilize(stabilize, estimand)
  args <- c(list(formula, datasets = as_plain_mids(data), approach = approach,
                 method = method, estimand = estimand), extra, list(...))
  if (stabilize) args$stabilize <- TRUE
  out <- quietly(do.call(MatchThem::weightthem, args))
  out$models <- lapply(seq_along(out$models), function(i) {
    w <- out$models[[i]]
    if (!is.null(restrict)) {
      w <- restrict_weights(w, restrict, formula, mice::complete(data, action = i))
    }
    w
  })
  out <- as_mi_causal(out, list(
    type = "weighting", approach = approach, estimand = estimand,
    formula = formula, treatment = tc$treatment, method = method,
    stabilize = stabilize, replace = FALSE, trim = trim, restrict = restrict,
    m = length(out$models), treated = tc$treated, control = tc$control,
    multi = tc$multi, levels = tc$levels, continuous = continuous, args = list(...)
  ))
  if (!is.null(trim)) out <- apply_trim(out, trim_spec(trim, NULL, "quantile", !continuous))
  out
}

#' @rdname mi_match
#' @export
mi_weight.data.frame <- function(data, formula, method = "glm",
                                 estimand = "ATE", stabilize = NULL,
                                 trim = NULL, restrict = NULL,
                                 treated_level = NULL, continuous = FALSE, ...) {
  check_flag(continuous, "continuous")
  tc <- code_treatment(data, formula, treated_level, multi = TRUE, continuous = continuous)
  data <- tc$data
  formula <- tc$formula
  check_weight_args(estimand, trim, restrict, continuous = continuous)
  extra <- multi_arm_args(tc, estimand, restrict)
  stabilize <- if (continuous) continuous_stabilize(stabilize) else resolve_stabilize(stabilize, estimand)
  args <- c(list(formula, data = data, method = method, estimand = estimand), extra,
            list(...))
  if (stabilize) args$stabilize <- TRUE
  out <- do.call(WeightIt::weightit, args)
  if (!is.null(restrict)) out <- restrict_weights(out, restrict, formula, data)
  out <- as_mi_causal(out, list(
    type = "weighting", approach = NA_character_, estimand = estimand,
    formula = formula, treatment = tc$treatment, method = method,
    stabilize = stabilize, replace = FALSE, trim = trim, restrict = restrict,
    m = 1L, data = data, treated = tc$treated, control = tc$control,
    multi = tc$multi, levels = tc$levels, continuous = continuous, args = list(...)
  ))
  if (!is.null(trim)) out <- apply_trim(out, trim_spec(trim, NULL, "quantile", !continuous))
  out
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

# Generalized propensity score weights of WeightIt are already stabilized
# (the marginal density of the treatment is their numerator); nothing is
# passed on.
continuous_stabilize <- function(stabilize, call = rlang::caller_env()) {
  if (isFALSE(stabilize)) {
    cli::cli_abort("Weights for a continuous treatment are always stabilized.", call = call)
  }
  FALSE
}

check_weight_args <- function(estimand, trim, restrict, continuous = FALSE,
                              call = rlang::caller_env()) {
  if (continuous) {
    if (!identical(toupper(estimand), "ATE")) {
      cli::cli_abort("For a continuous treatment {.arg estimand} must be {.val ATE} (the average dose-response).",
                     call = call)
    }
    if (!is.null(restrict)) {
      cli::cli_abort("{.arg restrict} is not available for a continuous treatment.", call = call)
    }
  }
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
  warn_extreme_ps(x, call = rlang::caller_env())
  class(x) <- unique(c(class(x), "mi_causal"))
  attr(x, "mi_causal_info") <- info
  x
}

check_treatment <- function(data, formula, multi = FALSE, call = rlang::caller_env()) {
  if (!inherits(formula, "formula") || length(formula) != 3L) {
    cli::cli_abort("{.arg formula} must be a two-sided formula {.code treatment ~ covariates}.",
                   call = call)
  }
  treatment <- all.vars(formula[[2]])
  if (length(treatment) != 1L) {
    cli::cli_abort("The left side of {.arg formula} must be a single treatment column.",
                   call = call)
  }
  if ("." %in% all.vars(formula[[3]])) {
    cli::cli_abort(c(
      "Name the propensity score covariates in {.arg formula}; {.code .} is not allowed.",
      "i" = "{.code .} would also include the outcome, follow-up time, identifiers and helper columns such as {.field .nelson_aalen}."
    ), call = call)
  }
  check_columns(c(treatment, all.vars(formula[[3]])), data,
                "formula", call = call)
  tr <- data[[treatment]]
  if (anyNA(tr)) {
    cli::cli_abort(c(
      "The treatment {.val {treatment}} must be fully observed.",
      "x" = "It has {sum(is.na(tr))} missing value{?s}."
    ), call = call)
  }
  k <- length(unique(tr))
  if (k != 2L) {
    categorical <- is.factor(tr) || is.character(tr) ||
      (is.numeric(tr) && all(tr == round(tr)))
    if (multi && k > 2L && k <= max_arms && categorical) return(treatment)
    cli::cli_abort(c(
      "The treatment {.val {treatment}} must be binary{if (multi) paste0(' or have 3 to ', max_arms, ' categories') else ''}.",
      "x" = "It has {k} distinct value{?s}.",
      "i" = if (!multi && k > 2L) "Multi-arm treatments are supported by {.fn mi_weight} only.",
      "i" = if (multi && is.numeric(tr) && k > 2L) "For a continuous treatment (a dose) use {.code mi_weight(..., continuous = TRUE)}."
    ), call = call)
  }
  treatment
}

# Largest number of arms accepted for a multi-arm (multi-category) treatment.
max_arms <- 10L

# Decide which arm is treated and recode the treatment to 0/1 (1 =
# treated). 0/1 numbers and logicals need no `treated_level`; factors,
# characters and other numbers do, so the treated arm is never guessed.
# Returns the recoded data, the treatment name and both arm labels.
treatment_coding <- function(data, formula, treated_level = NULL, multi = FALSE,
                             continuous = FALSE, call = rlang::caller_env()) {
  if (continuous) return(continuous_coding(data, formula, treated_level, call = call))
  treatment <- check_treatment(data, formula, multi = multi, call = call)
  tr <- data[[treatment]]
  vals <- if (is.factor(tr)) levels(droplevels(tr)) else sort(unique(tr))
  vals_chr <- as.character(vals)
  if (length(vals) > 2L) {
    # Multi-arm: a factor with the arms in level order; `treated_level` is
    # the focal arm (for the ATT) and is optional.
    if (!is.null(treated_level) &&
        (length(treated_level) != 1L || !as.character(treated_level) %in% vals_chr)) {
      cli::cli_abort(c(
        "{.arg treated_level} must be one of the treatment values: {.val {vals_chr}}.",
        "x" = "Got {.val {as.character(treated_level)}}."
      ), call = call)
    }
    cli::cli_inform(c("i" = "Multi-arm treatment {.field {treatment}} with {length(vals)} arms: \
                       {.val {vals_chr}}{if (!is.null(treated_level)) paste0('; focal arm ', treated_level) else ''}."),
                    call = call)
    # The focal arm, when given, is the reference level, so that outcome
    # models compare every other arm with it (the contrasts of an ATT).
    if (!is.null(treated_level)) {
      vals_chr <- c(as.character(treated_level), setdiff(vals_chr, as.character(treated_level)))
    }
    data[[treatment]] <- factor(as.character(tr), levels = vals_chr)
    return(list(data = data, treatment = treatment,
                treated = if (!is.null(treated_level)) as.character(treated_level),
                control = NULL, levels = vals_chr, multi = TRUE, recoded = TRUE))
  }
  if (is.null(treated_level)) {
    if (is.logical(tr)) {
      treated_level <- TRUE
    } else if (is.numeric(tr) && all(vals %in% c(0, 1))) {
      treated_level <- 1
    } else {
      cli::cli_abort(c(
        "Say which arm is treated with {.arg treated_level}.",
        "x" = "The treatment {.val {treatment}} has values {.val {vals_chr}}; \\
               only 0/1 numbers and logicals are read without it.",
        "i" = "For example one of {.code treated_level = {deparse(vals[1])}} or \\
               {.code treated_level = {deparse(vals[length(vals)])}}."
      ), call = call)
    }
  }
  if (length(treated_level) != 1L || is.na(treated_level) ||
      !as.character(treated_level) %in% vals_chr) {
    cli::cli_abort(c(
      "{.arg treated_level} must be one of the treatment values: {.val {vals_chr}}.",
      "x" = "Got {.val {as.character(treated_level)}}."
    ), call = call)
  }
  treated_chr <- as.character(treated_level)
  control_chr <- setdiff(vals_chr, treated_chr)
  recoded <- as.integer(as.character(tr) == treated_chr)
  already <- is.numeric(tr) && identical(treated_chr, "1") &&
    all(vals %in% c(0, 1))
  if (!already) {
    cli::cli_inform(c("i" = "Treated arm: {.field {treatment}} = {.val {treated_chr}} \\
                       (coded 1); control: {.val {control_chr}} (coded 0)."),
                    call = call)
  }
  data[[treatment]] <- recoded
  list(data = data, treatment = treatment, treated = treated_chr,
       control = control_chr, levels = c(control_chr, treated_chr), multi = FALSE,
       recoded = !already)
}

# Apply treatment_coding() to a data frame or to the data of a mids.
code_treatment <- function(data, formula, treated_level, multi = FALSE, continuous = FALSE,
                           call = rlang::caller_env()) {
  if (mice::is.mids(data)) {
    tc <- treatment_coding(data$data, formula, treated_level, multi = multi,
                           continuous = continuous, call = call)
    tc$formula <- check_ps_covariates(data$data, formula, call = call)
    warn_duplicate_id(data$data, attr(data, "mi_plan")$roles$id, call = call)
    data$data <- tc$data
    tc$data <- data
    return(tc)
  }
  tc <- treatment_coding(data, formula, treated_level, multi = multi,
                         continuous = continuous, call = call)
  tc$formula <- check_ps_covariates(data, formula, call = call)
  tc
}

# Propensity score covariates: an entirely missing covariate is an error; a
# constant one (no information on treatment) is dropped with a message.
check_ps_covariates <- function(data, formula, call = rlang::caller_env()) {
  covs <- intersect(all.vars(formula[[3]]), names(data))
  if (!length(covs)) return(formula)
  allna <- covs[vapply(covs, function(v) all(is.na(data[[v]])), logical(1))]
  if (length(allna)) {
    cli::cli_abort(c(
      "{cli::qty(length(allna))}Propensity score covariate{?s} {.field {allna}} {?is/are} missing for every patient.",
      "i" = "Remove {cli::qty(length(allna))}{?it/them} from {.arg formula}."
    ), call = call)
  }
  const <- covs[vapply(covs, function(v) {
    length(unique(data[[v]][!is.na(data[[v]])])) < 2L
  }, logical(1))]
  if (!length(const)) return(formula)
  labs <- attr(stats::terms(formula), "term.labels")
  keep <- !vapply(labs, function(l) any(all.vars(str2lang(l)) %in% const), logical(1))
  if (!any(keep)) {
    cli::cli_abort("All propensity score covariates are constant: {.field {const}}.",
                   call = call)
  }
  cli::cli_inform(c("i" = "{cli::qty(length(const))}Dropped constant propensity score covariate{?s} {.field {const}}."),
                  call = call)
  out <- stats::reformulate(labs[keep], response = formula[[2]],
                            intercept = attr(stats::terms(formula), "intercept") == 1L)
  environment(out) <- environment(formula)
  out
}

warn_duplicate_id <- function(data, id, call = rlang::caller_env()) {
  if (is.null(id) || length(id) != 1L || !id %in% names(data)) return(invisible())
  v <- data[[id]]
  dup <- sum(duplicated(v[!is.na(v)]))
  if (dup > 0L) {
    cli::cli_warn(c(
      "The id {.field {id}} has {dup} duplicated value{?s}.",
      "i" = "Each row should be one patient; check for repeated rows."
    ), call = call)
  }
  invisible()
}

# Propensity scores outside [0.01, 0.99] signal poor overlap: say so.
warn_extreme_ps <- function(x, call = rlang::caller_env()) {
  objs <- if (is_mi_causal(x)) x$models else list(x)
  ps <- lapply(objs, function(o) {
    p <- o$ps %||% o$distance
    if (is.numeric(p) && is.null(dim(p)) && all(p >= 0 & p <= 1, na.rm = TRUE)) p else NULL
  })
  k <- vapply(ps, function(p) if (is.null(p)) 0 else sum(p < 0.01 | p > 0.99, na.rm = TRUE),
              numeric(1))
  if (any(k > 0)) {
    cli::cli_warn(c(
      "{max(k)} propensity score{?s} {?is/are} below 0.01 or above 0.99\
       {if (length(k) > 1L) ' (in at least one imputation)' else ''}.",
      "i" = "Check the overlap with {.fn mi_overlap}; consider {.arg restrict} or {.arg trim}."
    ), call = call, class = "miclin_extreme_ps")
  }
  invisible()
}

# Settings for weighting a multi-arm treatment: only the ATE and the ATT
# (with a focal arm) and no propensity score restriction.
multi_arm_args <- function(tc, estimand, restrict, call = rlang::caller_env()) {
  if (!isTRUE(tc$multi)) return(list())
  est <- toupper(estimand)
  if (!est %in% c("ATE", "ATT")) {
    cli::cli_abort("For a multi-arm treatment {.arg estimand} must be {.val ATE} or {.val ATT}.",
                   call = call)
  }
  if (!is.null(restrict)) {
    cli::cli_abort("{.arg restrict} is not available for a multi-arm treatment.", call = call)
  }
  if (est == "ATT") {
    if (is.null(tc$treated)) {
      cli::cli_abort("For the ATT of a multi-arm treatment, name the focal arm with {.arg treated_level}.",
                     call = call)
    }
    return(list(focal = tc$treated))
  }
  list()
}

is_multi_arm <- function(x) isTRUE(causal_info(x)$multi)

check_binary_design <- function(x, fn, call = rlang::caller_env()) {
  if (is_continuous_treatment(x)) {
    cli::cli_abort(c("{.fn {fn}} is available for binary treatments only, not a continuous treatment.",
                     "i" = "Use {.fn mi_dose_response} for the effect of the dose."),
                   call = call)
  }
  if (is_multi_arm(x)) {
    cli::cli_abort("{.fn {fn}} is available for binary treatments only, not this multi-arm treatment.",
                   call = call)
  }
  invisible(x)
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
       multi = length(unique(first$treat)) > 2L,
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
  if (is_mi_causal(x) && length(x$models) == 1L) {
    # MatchThem::complete() fails with a single imputation; build the same
    # data from the one model.
    imp <- mice::complete(x$object, action = 1L)
    if (inherits(x, "mimids")) {
      d <- MatchIt::match_data(x$models[[1]], data = imp, drop.unmatched = FALSE)
    } else {
      d <- imp
      d$weights <- as.vector(x$models[[1]]$weights)
    }
  } else if (is_mi_causal(x)) {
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

# Treatment and weights of imputation i, read from the fitted matching or
# weighting object without building the completed data (much cheaper than
# complete() for large data, and called repeatedly for notes and reports).
treat_weights <- function(x, i) {
  obj <- if (is_mi_causal(x)) x$models[[i]] else x
  list(treat = as.vector(obj$treat), weights = as.vector(obj$weights))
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
#' The effective sample size of each arm is Kish's
#' \eqn{(\sum w)^2 / \sum w^2}, computed from the weighting weights or the
#' matching weights. For 1:1 matching without replacement it equals the
#' number of matched patients; with ratio, replacement or full matching it
#' accounts for the unequal matching weights.
#'
#' @param x A result of [mi_match()] or [mi_weight()].
#' @return A data frame with columns `imputation` (`"1"`, `"2"`, ... and,
#'   for imputed data, `"mean"`), `arm`, `n` (patients in the arm before
#'   matching or weighting), `n_kept` (patients with a non-zero weight) and
#'   `ess`.
#' @export
#' @examples
#' cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
#' mi_ess(mi_weight(cc, treated ~ age + sex + stage))
mi_ess <- function(x) {
  check_causal(x)
  info <- causal_info(x)
  m <- n_imputations(x)
  rows <- lapply(seq_len(m), function(i) {
    d <- treat_weights(x, i)
    tr <- d$treat
    # a continuous treatment has no arms: one row for all patients
    if (isTRUE(info$continuous)) tr <- rep("all", length(tr))
    arms <- sort(unique(tr))
    do.call(rbind, lapply(arms, function(a) {
      w <- d$weights[tr == a]
      ess <- if (any(w > 0)) sum(w)^2 / sum(w^2) else 0
      data.frame(imputation = as.character(i), arm = as.character(a),
                 n = length(w), n_kept = sum(w > 0), ess = ess,
                 stringsAsFactors = FALSE)
    }))
  })
  out <- do.call(rbind, rows)
  if (m > 1L) {
    avg <- stats::aggregate(cbind(n, n_kept, ess) ~ arm, data = out, FUN = mean)
    avg$imputation <- "mean"
    out <- rbind(out, avg[, names(out)])
  }
  rownames(out) <- NULL
  out
}

# Target-group patients (treated for the ATT, controls for the ATC) left
# without a match, averaged over imputations. NULL when not applicable.
target_dropped <- function(x) {
  info <- causal_info(x)
  est <- toupper(info$estimand)
  if (info$type != "matching" || !est %in% c("ATT", "ATC")) return(NULL)
  k <- vapply(seq_len(n_imputations(x)), function(i) {
    d <- treat_weights(x, i)
    tr <- d$treat
    lv <- sort(unique(tr))
    target <- if (est == "ATT") lv[length(lv)] else lv[1]
    sum(tr == target & d$weights == 0)
  }, numeric(1))
  mean(k)
}

# Propensity score bounds and patients excluded by `restrict`, averaged over
# imputations. NULL without restriction.
restrict_summary <- function(x) {
  models <- if (is_mi_causal(x)) x$models else list(x)
  r <- lapply(models, function(mod) attr(mod, "mi_restrict"))
  r <- r[!vapply(r, is.null, logical(1))]
  if (length(r) == 0L) return(NULL)
  b <- vapply(r, function(z) z$bounds, numeric(2))
  list(lo = mean(b[1, ]), hi = mean(b[2, ]),
       n_excluded = mean(vapply(r, function(z) z$n_dropped, numeric(1))))
}

# Short estimand label for notes, e.g. "ATE", "partial ATE: PS 0.10-0.90,
# 12 patients excluded" or "ATT in the matched treated: 5 unmatched".
estimand_label <- function(x) {
  info <- causal_info(x)
  est <- toupper(info$estimand)
  rs <- restrict_summary(x)
  if (!is.null(rs)) {
    return(paste0("partial ", est, " in the restricted population: PS ",
                  formatC(rs$lo, format = "f", digits = 2), " to ",
                  formatC(rs$hi, format = "f", digits = 2), ", ",
                  round(rs$n_excluded, 1), " patients excluded"))
  }
  k <- target_dropped(x)
  if (!is.null(k) && k > 0) {
    who <- if (est == "ATT") "treated" else "controls"
    return(paste0(est, " in the matched ", who, ": ", round(k, 1), " ", who,
                  " without a match within the caliper"))
  }
  est
}

# A continuous treatment: numeric, fully observed, more than two values;
# not recoded.
continuous_coding <- function(data, formula, treated_level, call = rlang::caller_env()) {
  if (!inherits(formula, "formula") || length(formula) != 3L ||
      length(all.vars(formula[[2]])) != 1L) {
    cli::cli_abort("{.arg formula} must be {.code treatment ~ covariates}.", call = call)
  }
  if (!is.null(treated_level)) {
    cli::cli_abort("{.arg treated_level} does not apply to a continuous treatment.", call = call)
  }
  treatment <- all.vars(formula[[2]])
  if ("." %in% all.vars(formula[[3]])) {
    cli::cli_abort("Name the propensity score covariates in {.arg formula}; {.code .} is not allowed.",
                   call = call)
  }
  check_columns(c(treatment, all.vars(formula[[3]])), data, "formula", call = call)
  tr <- data[[treatment]]
  if (!is.numeric(tr) || is.logical(tr)) {
    cli::cli_abort("A continuous treatment must be numeric.", call = call)
  }
  if (anyNA(tr)) {
    cli::cli_abort(c("The treatment {.val {treatment}} must be fully observed.",
                     "x" = "It has {sum(is.na(tr))} missing value{?s}."), call = call)
  }
  if (length(unique(tr)) < 3L) {
    cli::cli_abort("A continuous treatment needs more than two distinct values.", call = call)
  }
  list(data = data, treatment = treatment, treated = NULL, control = NULL, levels = NULL,
       multi = FALSE, continuous = TRUE, recoded = FALSE)
}

is_continuous_treatment <- function(x) isTRUE(causal_info(x)$continuous)
