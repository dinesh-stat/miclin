# Simulates miclin_cohort: a synthetic observational cohort with a binary
# treatment, a time-to-event outcome and missing-at-random covariates.
# Run from the package root: source("data-raw/miclin_cohort.R")

set.seed(20261206)
n <- 1000

age <- round(rnorm(n, 65, 10))
sex <- factor(sample(c("Female", "Male"), n, replace = TRUE))
bmi <- round(rnorm(n, 28, 5), 1)
diabetes <- factor(rbinom(n, 1, plogis(-1.5 + 0.08 * (bmi - 28))),
                   labels = c("No", "Yes"))
stage <- factor(sample(c("I", "II", "III", "IV"), n, replace = TRUE,
                       prob = c(0.3, 0.3, 0.25, 0.15)),
                levels = c("I", "II", "III", "IV"), ordered = TRUE)
smoking <- factor(sample(c("Never", "Former", "Current"), n, replace = TRUE,
                         prob = c(0.5, 0.3, 0.2)),
                  levels = c("Never", "Former", "Current"))
egfr <- round(pmax(10, rnorm(n, 85 - 0.6 * (age - 65), 18)))
crp <- round(exp(rnorm(n, 1 + 0.2 * as.numeric(stage), 0.8)), 1)

# Treatment depends on age, stage and diabetes (confounding).
lp_trt <- -0.2 - 0.03 * (age - 65) + 0.4 * (as.numeric(stage) - 2) -
  0.3 * (diabetes == "Yes")
treated <- rbinom(n, 1, plogis(lp_trt))

# Weibull event times, true conditional HR for treatment = 0.7.
lp_out <- log(0.7) * treated + 0.03 * (age - 65) +
  0.5 * (as.numeric(stage) - 2) + 0.3 * (diabetes == "Yes") +
  0.25 * (smoking == "Current") - 0.01 * (egfr - 85) + 0.15 * log(crp)
shape <- 1.3
scale <- 8
t_event <- scale * (-log(runif(n)) / exp(lp_out))^(1 / shape)
t_cens <- pmin(runif(n, 2, 10), 10)
time <- round(pmin(t_event, t_cens), 2)
event <- as.integer(t_event <= t_cens)

miclin_cohort <- data.frame(
  id = sprintf("P%04d", seq_len(n)),
  age, sex, bmi, diabetes, stage, smoking, egfr, crp,
  treated, time, event
)

# Missing at random: depends on observed age, treatment and event.
mar <- function(lp) runif(n) < plogis(lp)
miclin_cohort$bmi[mar(-2.2 + 0.03 * (age - 65))] <- NA
miclin_cohort$smoking[mar(-1.8 + 0.5 * treated)] <- NA
miclin_cohort$egfr[mar(-2.0 + 0.6 * event)] <- NA
miclin_cohort$crp[mar(-1.5 - 0.02 * (age - 65))] <- NA

usethis::use_data(miclin_cohort, overwrite = TRUE)
