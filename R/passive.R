#' Passive imputation of derived variables
#'
#' `mi_passive()` marks variables of an [mi_plan][mi_recommend] that are
#' functions of other variables, such as a body mass index computed from
#' weight and height, a ratio or an interaction, for passive imputation
#' (van Buuren 2018, section 6.4): instead of being imputed from a model of
#' their own, they are recomputed from the imputed values of their
#' components in every iteration, using mice's `"~I(...)"` method. This
#' keeps the derived variable consistent with its components in every
#' imputed data set.
#'
#' For each derived variable `mi_passive()`
#'
#' * sets its method to `"~I(expression)"`;
#' * stops it being a predictor of its own components (which would feed the
#'   derived value back into the variables it is computed from);
#' * moves it after its components in the visit sequence, so it is
#'   recomputed from their latest imputed values.
#'
#' The derived column must already be in the data given to [mi_recommend()]
#' and [mi_impute()], with missing values wherever a component is missing
#' (compute it from the components before imputing: an `NA` component then
#' gives an `NA` derived value).
#'
#' @param plan An `mi_plan` from [mi_recommend()].
#' @param ... Named one-sided formulas: the name is the derived column, the
#'   right side the expression that computes it from other columns, for
#'   example `bmi = ~ weight / (height / 100)^2`.
#' @return The plan, with the methods, predictor matrix and visit sequence
#'   changed and the derived variables recorded in `plan$passive`.
#' @references van Buuren S (2018). *Flexible Imputation of Missing Data*,
#'   2nd edition, section 6.4. Chapman and Hall/CRC.
#' @export
#' @examples
#' \donttest{
#' d <- miclin_cohort
#' d$age_egfr <- d$age * d$egfr
#' plan <- mi_recommend(d, treatment = "treated", time = "time",
#'                      event = "event", id = "id", m_rule = "fixed", m = 2)
#' plan <- mi_passive(plan, age_egfr = ~ age * egfr)
#' imp <- mi_impute(d, plan, seed = 1)
#' done <- mi_complete(imp, action = 1)
#' all.equal(done$age_egfr, done$age * done$egfr)
#' }
mi_passive <- function(plan, ...) {
  if (!inherits(plan, "mi_plan")) {
    cli::cli_abort("{.arg plan} must be an {.cls mi_plan} from {.fn mi_recommend}.")
  }
  defs <- list(...)
  if (length(defs) == 0L) cli::cli_abort("Give at least one derived variable, such as {.code bmi = ~ weight / height^2}.")
  nm <- names(defs)
  if (is.null(nm) || any(!nzchar(nm)) || anyDuplicated(nm)) {
    cli::cli_abort("Every derived variable must be named once, as in {.code bmi = ~ weight / height^2}.")
  }
  vars <- names(plan$method)
  pred <- plan$predictorMatrix
  r <- plan$roles
  protected <- c(r$treatment, r$time, r$event, r$competing, r$id, r$outcome,
                 vars[is_helper_col(vars)])
  passive <- plan$passive %||% list()
  for (v in nm) {
    f <- defs[[v]]
    if (!inherits(f, "formula") || length(f) != 2L) {
      cli::cli_abort("The definition of {.val {v}} must be a one-sided formula such as {.code ~ weight / height^2}.")
    }
    if (!v %in% vars) {
      cli::cli_abort(c(
        "{.val {v}} is not a column of the plan.",
        "i" = "Add the derived column to the data (NA where a component is missing) before {.fn mi_recommend}."
      ))
    }
    if (v %in% protected) {
      cli::cli_abort("{.val {v}} is the treatment, outcome, identifier or a helper column; it cannot be passive.")
    }
    comps <- all.vars(f)
    if (length(comps) == 0L) cli::cli_abort("The definition of {.val {v}} uses no columns.")
    bad <- setdiff(comps, vars)
    if (length(bad)) {
      cli::cli_abort("The definition of {.val {v}} uses column{?s} not in the plan: {.val {bad}}.")
    }
    if (v %in% comps) cli::cli_abort("{.val {v}} cannot be defined from itself.")
    rhs <- paste(deparse(f[[2]], width.cutoff = 500L), collapse = "")
    is_I <- is.call(f[[2]]) && identical(f[[2]][[1]], as.name("I"))
    plan$method[[v]] <- paste0("~", if (is_I) rhs else paste0("I(", rhs, ")"))
    pred[comps, v] <- 0L
    pred[v, ] <- 0L
    passive[[v]] <- comps
    k <- match(v, plan$reasons$variable)
    if (!is.na(k)) {
      plan$reasons$method[k] <- plan$method[[v]]
      plan$reasons$reason[k] <- paste0("passive: recomputed from ",
                                       paste(comps, collapse = ", "))
      if (plan$reasons$pct_missing[k] == 0) {
        cli::cli_warn("{.val {v}} has no missing values, so passive imputation does not change it.")
      }
    }
  }
  plan$predictorMatrix <- pred
  plan$passive <- passive
  plan$visitSequence <- passive_visit_sequence(plan$method, passive)
  plan
}

# Imputed variables in column order, with each passive variable after all
# of its components (and after other passive variables it depends on).
passive_visit_sequence <- function(method, passive) {
  imputed <- names(method)[method != ""]
  order <- setdiff(imputed, names(passive))
  todo <- intersect(names(passive), imputed)
  while (length(todo)) {
    ready <- vapply(todo, function(v) !any(passive[[v]] %in% todo), logical(1))
    if (!any(ready)) {
      cli::cli_abort("The passive definitions depend on each other in a cycle: {.val {todo}}.",
                     call = rlang::caller_env(2))
    }
    order <- c(order, todo[ready])
    todo <- todo[!ready]
  }
  order
}
