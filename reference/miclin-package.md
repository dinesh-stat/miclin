# miclin: multiple imputation workflows for causal inference and clinical reporting

The package wraps 'mice' in a small set of verbs:

## Details

- [`mi_diagnose()`](https://dinesh-stat.github.io/miclin/reference/mi_diagnose.md)
  summarises missingness and variable types.

- [`mi_recommend()`](https://dinesh-stat.github.io/miclin/reference/mi_recommend.md)
  proposes the number of imputations `m`, a method per variable, a
  predictor matrix and `maxit`, each with a stated reason.

- [`mi_impute()`](https://dinesh-stat.github.io/miclin/reference/mi_impute.md)
  runs the imputation from that plan.

- [`mi_check()`](https://dinesh-stat.github.io/miclin/reference/mi_check.md)
  reports convergence and plausibility of the imputations.

- [`mi_complete()`](https://dinesh-stat.github.io/miclin/reference/mi_complete.md)
  extracts completed data.

- [`tbl_summary_mi()`](https://dinesh-stat.github.io/miclin/reference/tbl_summary_mi.md)
  and
  [`add_p_mi()`](https://dinesh-stat.github.io/miclin/reference/add_p_mi.md)
  make a 'gtsummary' baseline table with statistics and p-values pooled
  over imputations.

## See also

Useful links:

- <https://github.com/dinesh-stat/miclin>

- <https://dinesh-stat.github.io/miclin>

- Report bugs at <https://github.com/dinesh-stat/miclin/issues>

## Author

**Maintainer**: Jagadeesh M <maintainer@example.com>

Authors:

- Jagadeesh M <maintainer@example.com>
