#' miclin: multiple imputation workflows for causal inference and clinical reporting
#'
#' miclin is a wrapper. All imputation, matching, weighting, balance
#' assessment and survival estimation are done by established packages;
#' miclin adds a workflow with recommended defaults, pooling across
#' imputations and 'gtsummary' reporting.
#'
#' The main verbs are:
#'
#' * [mi_diagnose()], [mi_recommend()], [mi_impute()], [mi_check()] and
#'   [mi_complete()] plan, run and check the imputation.
#' * [tbl_summary_mi()], [add_p_mi()] and [add_smd_mi()] make baseline
#'   tables pooled over imputations, before or after matching or weighting.
#' * [ps_recommend()], [mi_match()], [mi_weight()], [mi_balance()] and
#'   [tbl_balance()] match or weight patients and check balance;
#'   [mi_love_plot()] and [mi_ps_plot()] plot balance and overlap.
#' * [mi_model()], [mi_cox()], [mi_finegray()], [tbl_cox_compare()],
#'   [mi_km()], [mi_cif()], [tbl_km()] and [tbl_cif()] fit and report
#'   outcome models and curves.
#' * [ipcw_weights()], [ipsw_weights()], [ipmw_weights()] and
#'   [combine_weights()] build other inverse probability weights.
#' * [mi_report()] drafts a methods paragraph.
#'
#' @section Credits:
#' Please cite the packages that do the work, as well as miclin:
#'
#' * 'mice' (van Buuren and Groothuis-Oudshoorn): multiple imputation and
#'   Rubin's rules ([mice::mice()], [mice::pool()]).
#' * 'MatchIt' and 'WeightIt' (Greifer and colleagues): matching and
#'   weighting; 'MatchThem' (Pishgar and colleagues): matching and weighting
#'   within imputed datasets.
#' * 'cobalt' (Greifer): balance statistics and plots.
#' * 'survival' (Therneau): Cox models, Kaplan-Meier and Aalen-Johansen
#'   curves, and the Fine-Gray data setup.
#' * 'gtsummary' and 'cards' (Sjoberg and colleagues): tables.
#' * 'survey' (Lumley): weighted summaries and generalized linear models.
#'
#' Use `citation("mice")` and so on for the references.
#'
#' @seealso [mice::mice()], [MatchIt::matchit()], [WeightIt::weightit()],
#'   [MatchThem::matchthem()], [cobalt::bal.tab()], [survival::coxph()],
#'   [gtsummary::tbl_summary()].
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
                         ".y", ".pos", "n", "n_kept", "ess", "count"))
