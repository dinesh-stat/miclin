# Contributing to miclin

Thank you for helping improve miclin. This page explains how to propose
a change.

## Fixing typos

You can fix typos, spelling mistakes or grammar in the documentation
directly on GitHub. Edit the roxygen comments in the `.R` files under
`R/`, not the `.Rd` files under `man/`, which are generated.

## Bigger changes

If you want to make a bigger change, please open an issue first and make
sure someone from the team agrees that it is needed. If you have found a
bug, please file an issue with a minimal [reproducible
example](https://www.tidyverse.org/help/#reprex), ideally using
`miclin_cohort` or a small simulated dataset. Please do not share
patient data.

### Pull request process

- Fork the package and clone it to your computer. Run
  `devtools::install_dev_deps()` and then `devtools::check()`: it should
  pass before you start.
- Create a Git branch for your pull request.
- Make your changes, commit them and open a pull request. The title
  should briefly describe the change; the body should contain
  `Fixes #issue-number`.
- Add a bullet to the top of `NEWS.md` describing the change.

### Code style

- Follow the [tidyverse style guide](https://style.tidyverse.org), use
  [roxygen2](https://roxygen2.r-lib.org/) for documentation and
  [testthat](https://testthat.r-lib.org/) (third edition) for tests.
- Give user-facing errors with
  [`cli::cli_abort()`](https://cli.r-lib.org/reference/cli_abort.html)
  and call functions from other packages with `pkg::fun()`.
- Statistical changes need a test that compares the result with a
  reference calculation (for example `survival`,
  [`mice::pool()`](https://amices.org/mice/reference/pool.html) or
  [`cobalt::bal.tab()`](https://ngreifer.github.io/cobalt/reference/bal.tab.html)).

## Code of Conduct

Please note that the miclin project is released with a [Contributor Code
of Conduct](https://dinesh-stat.github.io/miclin/CODE_OF_CONDUCT.md). By
contributing to this project you agree to abide by its terms.
