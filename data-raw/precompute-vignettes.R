# Precompute the slow vignette so R CMD check does not refit the models.
# Run from the package root after changing vignettes/causal-survival.Rmd.orig:
#   source("data-raw/precompute-vignettes.R")
old <- setwd("vignettes")
knitr::knit("causal-survival.Rmd.orig", "causal-survival.Rmd")
setwd(old)
