## R CMD check results

0 errors | 0 warnings | 1 note

* This is a new release.

The NOTE (checking CRAN incoming feasibility) reports:

* New submission.
* Possibly misspelled words in DESCRIPTION: Aalen, Hippel, Kaplan, Leyrat,
  Royston, von, et, al. These are the surnames of cited authors
  (Nelson-Aalen, von Hippel, Kaplan-Meier, Leyrat et al., White and
  Royston) and the abbreviation "et al."; they are spelled correctly.

## Test environments

* local Windows 11, R 4.6.2: 0 errors | 0 warnings | 1 note
* win-builder, R-devel (2026-11-17 r90926 ucrt), x86_64-w64-mingw32:
  0 errors | 0 warnings | 1 note (the NOTE above), run on an earlier
  commit of this version, before the changes that followed an external
  code review; to be rerun before submission
* GitHub Actions (ubuntu-latest, macos-latest, windows-latest; R release)

## Notes

* The examples and vignettes use only the bundled simulated dataset
  `miclin_cohort` and run without network access.
* Slower examples are wrapped in `\donttest{}`.
