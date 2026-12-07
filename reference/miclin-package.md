# miclin: multiple imputation workflows for causal inference and clinical reporting

miclin is a wrapper. All imputation, matching, weighting, balance
assessment and survival estimation are done by established packages;
miclin adds a workflow with recommended defaults, pooling across
imputations and 'gtsummary' reporting.

## Details

The main verbs are:

- [`mi_diagnose()`](https://dinesh-stat.github.io/miclin/reference/mi_diagnose.md),
  [`mi_recommend()`](https://dinesh-stat.github.io/miclin/reference/mi_recommend.md),
  [`mi_impute()`](https://dinesh-stat.github.io/miclin/reference/mi_impute.md),
  [`mi_check()`](https://dinesh-stat.github.io/miclin/reference/mi_check.md)
  and
  [`mi_complete()`](https://dinesh-stat.github.io/miclin/reference/mi_complete.md)
  plan, run and check the imputation.

- [`tbl_summary_mi()`](https://dinesh-stat.github.io/miclin/reference/tbl_summary_mi.md),
  [`add_p_mi()`](https://dinesh-stat.github.io/miclin/reference/add_p_mi.md)
  and
  [`add_smd_mi()`](https://dinesh-stat.github.io/miclin/reference/add_smd_mi.md)
  make baseline tables pooled over imputations, before or after matching
  or weighting.

- [`ps_recommend()`](https://dinesh-stat.github.io/miclin/reference/ps_recommend.md),
  [`mi_match()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md),
  [`mi_weight()`](https://dinesh-stat.github.io/miclin/reference/mi_match.md),
  [`mi_balance()`](https://dinesh-stat.github.io/miclin/reference/mi_balance.md)
  and
  [`tbl_balance()`](https://dinesh-stat.github.io/miclin/reference/mi_balance.md)
  match or weight patients and check balance;
  [`mi_love_plot()`](https://dinesh-stat.github.io/miclin/reference/mi_love_plot.md)
  and
  [`mi_ps_plot()`](https://dinesh-stat.github.io/miclin/reference/mi_ps_plot.md)
  plot balance and overlap.

- [`mi_model()`](https://dinesh-stat.github.io/miclin/reference/mi_model.md),
  [`mi_cox()`](https://dinesh-stat.github.io/miclin/reference/mi_model.md),
  [`mi_finegray()`](https://dinesh-stat.github.io/miclin/reference/mi_model.md),
  [`tbl_cox_compare()`](https://dinesh-stat.github.io/miclin/reference/tbl_cox_compare.md),
  [`mi_km()`](https://dinesh-stat.github.io/miclin/reference/mi_km.md),
  [`mi_cif()`](https://dinesh-stat.github.io/miclin/reference/mi_km.md),
  [`tbl_km()`](https://dinesh-stat.github.io/miclin/reference/tbl_km.md)
  and
  [`tbl_cif()`](https://dinesh-stat.github.io/miclin/reference/tbl_km.md)
  fit and report outcome models and curves.

- [`ipcw_weights()`](https://dinesh-stat.github.io/miclin/reference/ip_weights.md),
  [`ipsw_weights()`](https://dinesh-stat.github.io/miclin/reference/ip_weights.md),
  [`ipmw_weights()`](https://dinesh-stat.github.io/miclin/reference/ip_weights.md)
  and
  [`combine_weights()`](https://dinesh-stat.github.io/miclin/reference/combine_weights.md)
  build other inverse probability weights.

- [`mi_report()`](https://dinesh-stat.github.io/miclin/reference/mi_report.md)
  drafts a methods paragraph.

## Credits

Please cite the packages that do the work, as well as miclin:

- 'mice' (van Buuren and Groothuis-Oudshoorn): multiple imputation and
  Rubin's rules
  ([`mice::mice()`](https://amices.org/mice/reference/mice.html),
  [`mice::pool()`](https://amices.org/mice/reference/pool.html)).

- 'MatchIt' and 'WeightIt' (Greifer and colleagues): matching and
  weighting; 'MatchThem' (Pishgar and colleagues): matching and
  weighting within imputed datasets.

- 'cobalt' (Greifer): balance statistics and plots.

- 'survival' (Therneau): Cox models, Kaplan-Meier and Aalen-Johansen
  curves, and the Fine-Gray data setup.

- 'gtsummary' and 'cards' (Sjoberg and colleagues): tables.

- 'survey' (Lumley): weighted summaries and generalized linear models.

Use `citation("mice")` and so on for the references.

## See also

[`mice::mice()`](https://amices.org/mice/reference/mice.html),
[`MatchIt::matchit()`](https://kosukeimai.github.io/MatchIt/reference/matchit.html),
[`WeightIt::weightit()`](https://ngreifer.github.io/WeightIt/reference/weightit.html),
[`MatchThem::matchthem()`](https://rdrr.io/pkg/MatchThem/man/matchthem.html),
[`cobalt::bal.tab()`](https://ngreifer.github.io/cobalt/reference/bal.tab.html),
[`survival::coxph()`](https://rdrr.io/pkg/survival/man/coxph.html),
[`gtsummary::tbl_summary()`](https://www.danieldsjoberg.com/gtsummary/reference/tbl_summary.html).

## Author

**Maintainer**: Dineshkumar M <dineshkumarm740@gmail.com>

Authors:

- Dineshkumar M <dineshkumarm740@gmail.com>
