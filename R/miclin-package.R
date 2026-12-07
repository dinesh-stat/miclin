#' miclin: multiple imputation workflows for causal inference and clinical reporting
#'
#' The package wraps 'mice' in a small set of verbs:
#'
#' * [mi_diagnose()] summarises missingness and variable types.
#' * [mi_recommend()] proposes the number of imputations `m`, a method per
#'   variable, a predictor matrix and `maxit`, each with a stated reason.
#' * [mi_impute()] runs the imputation from that plan.
#' * [mi_check()] reports convergence and plausibility of the imputations.
#' * [mi_complete()] extracts completed data.
#' * [tbl_summary_mi()] and [add_p_mi()] make a 'gtsummary' baseline table
#'   with statistics and p-values pooled over imputations.
#'
#' @keywords internal
"_PACKAGE"

## usethis namespace: start
#' @importFrom stats sd var cor plogis qlogis complete.cases as.formula
#' @importFrom rlang .data
#' @importFrom broom.helpers tidy_plus_plus
## usethis namespace: end
NULL

# Columns used inside gtsummary and survival calls evaluated on their data.
utils::globalVariables(c("row_type", "weights", "fgwt", "fgstart", "fgstop",
                         "fgstatus", ".id", ".cluster", ".time", ".cens",
                         ".y", "n", "ess"))
