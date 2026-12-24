# Checks of analysis data shared by mi_model() and the curve functions.

# Rows of d that an analysis uses: those complete in the variables of the
# formula (and of `extra`, such as a cluster). Returns the rows kept and the
# number dropped, so the reported n is the number actually analysed.
analysis_rows <- function(d, formula, extra = character()) {
  vars <- intersect(unique(c(all.vars(formula), extra)), names(d))
  ok <- if (length(vars)) stats::complete.cases(d[vars]) else rep(TRUE, nrow(d))
  list(data = d[ok, , drop = FALSE], dropped = sum(!ok))
}

inform_dropped <- function(dropped, m, call = rlang::caller_env()) {
  k <- max(dropped)
  if (k == 0L) return(invisible())
  where <- if (m > 1L) " (most in one imputation)" else ""
  cli::cli_inform(c(
    "i" = "{k} row{?s} with missing values in the analysis variables \\
           {?was/were} dropped{where}."
  ), call = call)
}

is_surv_call <- function(lhs) {
  is.call(lhs) && deparse(lhs[[1]]) %in% c("Surv", "survival::Surv")
}

# Survival outcomes: times must be positive and finite, and a plain event
# column must not be a factor unless competing risks are analysed (survival
# would otherwise fit a multi-state model and ask for an id).
check_surv_data <- function(d, formula, family, call = rlang::caller_env()) {
  lhs <- formula[[2]]
  if (!is_surv_call(lhs)) return(invisible())
  args <- as.list(lhs)[-1]
  nm <- names(args) %||% rep("", length(args))
  args <- args[!nm %in% c("type", "origin")]
  timevars <- if (length(args) >= 3L) args[1:2] else args[1]
  for (a in timevars) {
    if (!is.name(a)) next
    v <- d[[as.character(a)]]
    if (!is.numeric(v)) next
    bad <- c(`non-finite` = sum(!is.finite(v)), `zero or negative` = sum(is.finite(v) & v <= 0))
    if (length(args) >= 3L && identical(a, args[[1]])) bad[2] <- sum(is.finite(v) & v < 0)
    if (any(bad > 0)) {
      bad <- bad[bad > 0]
      cli::cli_abort(c(
        "Survival times in {.val {as.character(a)}} must be positive and finite.",
        "x" = "Found {paste(bad, names(bad), collapse = ' and ')} value{?s}.",
        "i" = if ("zero or negative" %in% names(bad) && !any(v[is.finite(v)] < 0))
          "Times of 0 (an event or censoring on the day of entry) can be set to a \\
           small positive floor, for example {.code pmax({as.character(a)}, 0.5)} in \\
           days or half a day in the time unit used."
      ), call = call)
    }
  }
  ev <- args[[length(args)]]
  if (length(args) >= 2L && is.name(ev) && !family %in% c("finegray", "cif")) {
    v <- d[[as.character(ev)]]
    if (is.factor(v) || is.character(v)) {
      cli::cli_abort(c(
        "The event {.val {as.character(ev)}} is a {if (is.factor(v)) 'factor' else 'character'} \\
         with values {.val {sort(unique(as.character(v)))}}.",
        "i" = "Code it 0/1 (or logical) for this analysis, for example \\
               {.code Surv(time, {as.character(ev)} == \"<event>\")}.",
        "i" = "For competing risks use {.fn mi_finegray} or {.fn mi_cif}."
      ), call = call)
    }
  }
  invisible()
}

# Competing-risk status factor: the first level is censoring. A level named
# like censoring that is not first is an error, so that censoring is never
# analysed as a cause.
check_censor_first <- function(v, status, call = rlang::caller_env()) {
  lev <- levels(v)
  censor_like <- grepl("^(cens|censor|censored|censoring|no[ _.-]?event|event[ _.-]?free|0)$",
                       lev, ignore.case = TRUE)
  if (any(censor_like[-1])) {
    cli::cli_abort(c(
      "The first level of the status {.val {status}} must be censoring.",
      "x" = "Its levels are {.val {lev}}; {.val {lev[-1][censor_like[-1]]}} looks like \\
             censoring but is not first.",
      "i" = "Use {.code factor({status}, levels = c(\"{lev[-1][censor_like[-1]][1]}\", ...))}."
    ), call = call)
  }
  invisible()
}

# Event indicator of each row (NULL for linear models).
event_indicator <- function(d, formula, family, cause) {
  lhs <- formula[[2]]
  y <- if (is.call(lhs) && family %in% c("cox", "finegray", "km", "cif")) {
    utils::tail(all.vars(lhs), 1L)
  } else {
    all.vars(lhs)[1]
  }
  v <- d[[y]]
  if (is.null(v) || family == "linear") return(NULL)
  if (is.factor(v)) {
    if (is.null(cause)) return(as.integer(v) > 1L)
    return(v == cause)
  }
  if (is.logical(v)) return(v)
  if (!is.numeric(v)) return(NULL)
  v > 0
}

# Categorical variables on the right of a formula: factors, characters,
# logicals and numbers with two values (such as a 0/1 treatment).
categorical_rhs <- function(d, formula) {
  rhs <- intersect(all.vars(formula[[3]]), names(d))
  rhs[vapply(rhs, function(v) {
    x <- d[[v]]
    is.factor(x) || is.character(x) || is.logical(x) ||
      (is.numeric(x) && length(unique(x[!is.na(x)])) == 2L)
  }, logical(1))]
}

# Number of events at each level of each categorical right-hand variable.
events_by_level <- function(d, formula, family, cause) {
  ev <- event_indicator(d, formula, family, cause)
  if (is.null(ev)) return(list())
  vars <- categorical_rhs(d, formula)
  stats::setNames(lapply(vars, function(v) {
    x <- d[[v]]
    lev <- if (is.factor(x)) levels(droplevels(x)) else sort(unique(as.character(x)))
    k <- vapply(lev, function(l) sum(ev[as.character(x) == l], na.rm = TRUE), numeric(1))
    stats::setNames(k, lev)
  }), vars)
}

# Does any level of a categorical covariate have fewer than 5 events in
# some imputation?
has_sparse_events <- function(counts) {
  if (!length(counts) || !length(counts[[1]])) return(FALSE)
  any(vapply(counts, function(ci) any(unlist(ci) < 5), logical(1)))
}

# Smallest number of events at each level over imputations; levels with no
# events make the coefficients of that variable not estimable, levels with
# fewer than 5 give a warning.
sparse_events <- function(counts, call = rlang::caller_env()) {
  if (!length(counts) || !length(counts[[1]])) return(character())
  vars <- names(counts[[1]])
  low <- lapply(vars, function(v) {
    k <- Reduce(function(a, b) {
      nm <- union(names(a), names(b))
      stats::setNames(pmin(a[nm] %|NA|% Inf, b[nm] %|NA|% Inf), nm)
    }, lapply(counts, `[[`, v))
    k
  })
  names(low) <- vars
  none <- vars[vapply(low, function(k) any(k == 0), logical(1))]
  few <- setdiff(vars[vapply(low, function(k) any(k < 5), logical(1))], none)
  for (v in none) {
    lv <- names(low[[v]])[low[[v]] == 0]
    cli::cli_warn(c(
      "No events at {.field {v}} = {.val {lv}}: the effect of {.field {v}} is not estimable.",
      "i" = "Its estimates are reported as {.code NA}."
    ), call = call)
  }
  for (v in few) {
    k <- low[[v]]
    lv <- names(k)[k < 5]
    cli::cli_warn(c(
      "Fewer than 5 events at {.field {v}} = {.val {lv}} ({paste(k[k < 5], collapse = ', ')}).",
      "i" = "Estimates for {.field {v}} are unstable and their intervals unreliable."
    ), call = call)
  }
  none
}

`%|NA|%` <- function(x, y) {
  x[is.na(x)] <- y
  x
}

# Variables behind each coefficient of a fitted model, from the model
# matrix's assign attribute and the term labels (a coefficient stage_score is
# not part of a factor stage). NULL when the model matrix is not available.
term_variables <- function(fit) {
  mm <- tryCatch(stats::model.matrix(fit), error = function(e) NULL)
  tt <- tryCatch(stats::terms(fit), error = function(e) NULL)
  if (is.null(mm) || is.null(tt)) return(NULL)
  asg <- attr(mm, "assign")
  labs <- attr(tt, "term.labels")
  if (is.null(asg) || length(asg) != ncol(mm)) return(NULL)
  keep <- asg > 0 & asg <= length(labs)
  stats::setNames(lapply(asg[keep], function(a) all.vars(str2lang(labs[a]))),
                  colnames(mm)[keep])
}

# Model terms belonging to variables that are not estimable: by the model's
# term-to-variable map; else a term named like the variable or the variable
# followed by one of its levels; and when neither map nor levels are known,
# any term starting with the variable's name (blanking too much rather than
# showing an inestimable coefficient).
not_estimable_terms <- function(terms, vars, map = NULL, levels = NULL) {
  if (!length(vars)) return(rep(FALSE, length(terms)))
  vapply(terms, function(t) {
    if (!is.null(map) && !is.null(map[[t]])) return(any(map[[t]] %in% vars))
    any(vapply(vars, function(v) {
      lv <- levels[[v]]
      if (is.null(lv)) startsWith(t, v) else t == v || t %in% paste0(v, lv)
    }, logical(1)))
  }, logical(1), USE.NAMES = FALSE)
}

blank_not_estimable <- function(out, x) {
  ne <- not_estimable_terms(as.character(out$term), x$not_estimable %||% character(),
                            x$term_vars, x$term_levels)
  if (any(ne)) {
    cols <- setdiff(names(out), c("term", "df", "fmi"))
    cols <- cols[vapply(out[cols], is.numeric, logical(1))]
    out[ne, cols] <- NA_real_
  }
  out
}

# With weights, every level of a categorical right-hand variable must have
# some weight: otherwise its group drops out without notice.
check_level_weights <- function(d, formula, what, call = rlang::caller_env()) {
  for (v in categorical_rhs(d, formula)) {
    x <- as.character(d[[v]])
    tot <- tapply(d$weights, x, sum)
    if (any(tot <= 0)) {
      cli::cli_abort(c(
        "The {what} are all zero for {.field {v}} = {.val {names(tot)[tot <= 0]}}.",
        "i" = "That group cannot be analysed; check the weights."
      ), call = call)
    }
  }
  invisible()
}
