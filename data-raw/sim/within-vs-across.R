# Simulation: bias and coverage of the IPTW marginal hazard ratio when the
# propensity score is estimated within each imputation ("within") or
# averaged across imputations ("across"), compared with complete cases.
#
# Not run in R CMD check (data-raw/ is in .Rbuildignore). Run from the
# package root:
#   Rscript data-raw/sim/within-vs-across.R
# With the defaults (200 replicates, m = 10) it takes about an hour on one
# core; set N_REP lower for a quick look.

library(survival)
devtools::load_all(quiet = TRUE)

N_REP <- as.integer(Sys.getenv("MICLIN_SIM_REPS", "200"))
N <- 1000
M <- 10
SEED <- 20261207

# Same data-generating model as data-raw/miclin_cohort.R (true conditional
# HR 0.7), with `treated` optionally fixed for counterfactual draws.
gen_cohort <- function(n, treated = NULL) {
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
  if (is.null(treated)) {
    lp_trt <- -0.2 - 0.03 * (age - 65) + 0.4 * (as.numeric(stage) - 2) -
      0.3 * (diabetes == "Yes")
    treated <- rbinom(n, 1, plogis(lp_trt))
  } else {
    treated <- rep(treated, n)
  }
  lp_out <- log(0.7) * treated + 0.03 * (age - 65) +
    0.5 * (as.numeric(stage) - 2) + 0.3 * (diabetes == "Yes") +
    0.25 * (smoking == "Current") - 0.01 * (egfr - 85) + 0.15 * log(crp)
  t_event <- 8 * (-log(runif(n)) / exp(lp_out))^(1 / 1.3)
  t_cens <- pmin(runif(n, 2, 10), 10)
  d <- data.frame(
    id = sprintf("P%05d", seq_len(n)), age, sex, bmi, diabetes, stage,
    smoking, egfr, crp, treated,
    time = round(pmin(t_event, t_cens), 2),
    event = as.integer(t_event <= t_cens)
  )
  d$t_event <- t_event
  d
}

# Missing at random, as in miclin_cohort.
add_missing <- function(d) {
  n <- nrow(d)
  p_bmi <- plogis(-1.6 + 0.04 * (d$age - 65) + 0.5 * d$event)
  p_crp <- plogis(-1.4 + 0.4 * d$treated)
  p_smk <- plogis(-1.8 + 0.3 * (d$sex == "Male"))
  p_egfr <- plogis(-2 + 0.05 * (d$age - 65))
  d$bmi[runif(n) < p_bmi] <- NA
  d$crp[runif(n) < p_crp] <- NA
  d$smoking[runif(n) < p_smk] <- NA
  d$egfr[runif(n) < p_egfr] <- NA
  d
}

# True marginal HR: Cox fit to a large counterfactual population followed
# to the same administrative horizon (10 years), without censoring.
set.seed(SEED)
pop <- rbind(gen_cohort(2e5, treated = 1), gen_cohort(2e5, treated = 0))
pop$y <- pmin(pop$t_event, 10)
pop$d <- as.integer(pop$t_event <= 10)
true_log_hr <- unname(coef(coxph(Surv(y, d) ~ treated, data = pop)))
rm(pop)
cat("True marginal HR:", round(exp(true_log_hr), 4), "\n")

ps <- treated ~ age + sex + bmi + diabetes + stage + smoking + egfr + crp
one_rep <- function(r) {
  d <- add_missing(gen_cohort(N))
  d$t_event <- NULL
  imp <- mi_impute(d, treatment = "treated", time = "time", event = "event",
                   id = "id", m_rule = "fixed", m = M, seed = SEED + r,
                   check = FALSE)
  est <- function(fit) {
    s <- summary(fit$pooled, conf.int = TRUE)
    s <- s[s$term == "treated", ]
    c(est = s$estimate, lo = s[["2.5 %"]], hi = s[["97.5 %"]])
  }
  within <- est(mi_cox(mi_weight(imp, ps, approach = "within"),
                       Surv(time, event) ~ treated))
  across <- est(mi_cox(mi_weight(imp, ps, approach = "across"),
                       Surv(time, event) ~ treated))
  cc <- d[complete.cases(d), ]
  fcc <- mi_cox(mi_weight(cc, ps), Surv(time, event) ~ treated)
  b <- coef(fcc$fit)[["treated"]]
  se <- sqrt(vcov(fcc$fit)["treated", "treated"])
  data.frame(
    rep = r, method = c("within", "across", "complete_case"),
    est = c(within[["est"]], across[["est"]], b),
    lo = c(within[["lo"]], across[["lo"]], b - 1.96 * se),
    hi = c(within[["hi"]], across[["hi"]], b + 1.96 * se)
  )
}

set.seed(SEED + 1)
res <- do.call(rbind, lapply(seq_len(N_REP), function(r) {
  if (r %% 10 == 0) cat("replicate", r, "\n")
  tryCatch(one_rep(r), error = function(e) NULL)
}))

summary_tab <- do.call(rbind, lapply(split(res, res$method), function(x) {
  data.frame(
    method = x$method[1], n = nrow(x),
    bias = mean(x$est) - true_log_hr,
    emp_se = sd(x$est),
    coverage = mean(x$lo <= true_log_hr & x$hi >= true_log_hr),
    mean_ci_width = mean(x$hi - x$lo)
  )
}))
print(summary_tab, digits = 3)
dir.create("data-raw/sim/results", showWarnings = FALSE)
saveRDS(list(true_log_hr = true_log_hr, replicates = res, summary = summary_tab),
        "data-raw/sim/results/within-vs-across.rds")
