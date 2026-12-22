#' Sequential risk-set matching
#'
#' `mi_riskset_match()` matches each exposed patient, on the date they
#' become exposed (the index date), to controls drawn from the patients who
#' are eligible on that date: not yet exposed, in follow-up, equal on the
#' `exact` keys and close on a numeric key whose tolerance widens in tiers.
#' Exposed patients are processed in order of index date, so the risk set
#' of each one is fixed on its own date (sequential, or time-dependent,
#' matching).
#'
#' @section Eligibility:
#' On the index date \eqn{d} of an exposed patient, a control
#' * is not that patient;
#' * has no exposure date, or one strictly after \eqn{d} (patients exposed
#'   later can serve as controls before then);
#' * is in follow-up: `entry <= d <= exit`;
#' * has the same values of every `exact` key (missing values never match);
#' * passes `eligible(case, candidates)`, when given;
#' * with `reuse = FALSE`, has not been drawn as a control before.
#'
#' An exposed patient whose exposure date is outside their own follow-up is
#' not matched and is counted as excluded.
#'
#' @section Tiers and draws:
#' With `tier_var`, controls are drawn first among those with
#' `abs(tier_var - case value) <= tiers[1]`; if fewer than `ratio` are
#' found, the tolerance widens to `tiers[2]`, and so on, each control
#' keeping the tier it was found in (`.tier`). Without `tier_var` there is a
#' single tier. A control appears at most once in a set; with `reuse = TRUE`
#' (the default) it can be drawn again for later sets. Within a tier, the
#' candidates are sorted by `id` (numerically for numeric ids, otherwise by
#' a locale-independent radix sort) and drawn at random with
#' [sample.int()], so a given `seed` gives the same sets on any machine; the
#' session's random number stream is left as it was.
#'
#' @section Analysis:
#' Every member of a set starts follow-up at the set's index date
#' (`.index_date`). A control who becomes exposed later keeps their
#' `exposure_date`: censor their follow-up as a control at that date, and
#' cluster the variance on the patient id, since patients can appear in
#' several sets. On imputed data the sets differ between imputations (the
#' random draws continue from one imputation to the next, and imputed
#' `exact` or `tier_var` values change who is eligible), so the result is
#' one matched data set per imputation: fit the model in each and pool by
#' Rubin's rules, as in the example.
#'
#' @param x A data frame with one row per patient, or a `mids` or `mi_mids`
#'   object.
#' @param id Name of the patient identifier column.
#' @param exposure_date Name of the column with the date (or time) the
#'   patient becomes exposed; `NA` for never exposed. For imputed data it is
#'   always taken from the original data, since `NA` means never exposed,
#'   not missing.
#' @param entry,exit Names of the columns with the start and end of
#'   follow-up (enrolment). Dates or numbers, like `exposure_date`.
#' @param exact Names of columns that must match exactly.
#' @param tier_var Name of a numeric column (such as birth year) matched
#'   within widening tolerances.
#' @param tiers Increasing, non-negative tolerances for `tier_var`, such as
#'   `c(0, 1, 2, 5)`.
#' @param ratio Number of controls per exposed patient.
#' @param reuse May a control be drawn for more than one set?
#' @param eligible Optional function `function(case, candidates)` returning
#'   a logical vector, one value per row of `candidates` (a data frame of
#'   the eligible controls), for further eligibility rules; `case` is the
#'   exposed patient's row.
#' @param seed Seed for the random draws.
#' @return For a data frame, an object of class `"mi_riskset"`: a data frame
#'   of the matched sets with the columns of `x` and `.set` (set number),
#'   `.role` (`"case"` or `"control"`), `.tier` (the tolerance a control was
#'   found at; `NA` for cases) and `.index_date`. Sets with no control are
#'   left out. The attribute `"summary"` gives, per tier, the controls drawn
#'   and the exposed patients whose set was completed at that tier, and the
#'   attribute `"counts"` the numbers of exposed patients fully matched,
#'   partly matched, unmatched and excluded. For imputed data, an object of
#'   class `"mi_riskset_list"`: a list of such data frames, one per
#'   imputation.
#' @export
#' @examples
#' set.seed(1)
#' n <- 400
#' pop <- data.frame(
#'   id = sprintf("P%03d", seq_len(n)),
#'   sex = sample(c("F", "M"), n, replace = TRUE),
#'   birth_year = sample(1950:1980, n, replace = TRUE),
#'   entry = 0,
#'   exit = round(stats::runif(n, 5, 10), 2),
#'   event = stats::rbinom(n, 1, 0.3)  # outcome at exit
#' )
#' pop$exposure_date <- ifelse(stats::runif(n) < 0.2,
#'                             round(stats::runif(n, 0, 5), 2), NA)
#' ms <- mi_riskset_match(pop, id = "id", exposure_date = "exposure_date",
#'                        entry = "entry", exit = "exit", exact = "sex",
#'                        tier_var = "birth_year", tiers = c(0, 1, 2, 5),
#'                        ratio = 2, seed = 42)
#' ms
#' head(ms[, c("id", ".set", ".role", ".tier", ".index_date")])
#' \donttest{
#' # Imputed data: match in each imputation, fit, pool by Rubin's rules
#' imp <- mice::mice(transform(pop, birth_year = replace(birth_year, 1:20, NA)),
#'                   m = 2, maxit = 2, printFlag = FALSE, seed = 1,
#'                   predictorMatrix = matrix(0, 7, 7))
#' msl <- mi_riskset_match(imp, id = "id", exposure_date = "exposure_date",
#'                         entry = "entry", exit = "exit", exact = "sex",
#'                         tier_var = "birth_year", tiers = c(0, 2), seed = 42)
#' msl
#' # Cox model in each matched data set: follow-up from the index date, a
#' # control who becomes exposed later is censored then, variance
#' # clustered on the patient
#' fits <- lapply(msl, function(ms) {
#'   ms$exposed <- as.integer(ms$.role == "case")
#'   later <- ms$.role == "control" & !is.na(ms$exposure_date) &
#'     ms$exposure_date < ms$exit
#'   ms$stop <- ifelse(later, ms$exposure_date, ms$exit)
#'   ms$event[later] <- 0L
#'   survival::coxph(survival::Surv(stop - .index_date, event) ~ exposed,
#'                   data = ms, cluster = id)
#' })
#' summary(mice::pool(mice::as.mira(fits)))
#' }
mi_riskset_match <- function(x, id, exposure_date, entry, exit, exact = NULL,
                             tier_var = NULL, tiers = 0, ratio = 1L, reuse = TRUE,
                             eligible = NULL, seed = NULL) {
  if (!is.data.frame(x) && !mice::is.mids(x)) {
    cli::cli_abort("{.arg x} must be a data frame or a {.cls mids} object.")
  }
  for (a in list(id = id, exposure_date = exposure_date, entry = entry, exit = exit)) {
    if (!is.character(a) || length(a) != 1L) {
      cli::cli_abort("{.arg id}, {.arg exposure_date}, {.arg entry} and {.arg exit} must be single column names.")
    }
  }
  if (!is.null(exact) && !is.character(exact)) {
    cli::cli_abort("{.arg exact} must be column names.")
  }
  if (!is.null(tier_var) && (!is.character(tier_var) || length(tier_var) != 1L)) {
    cli::cli_abort("{.arg tier_var} must be a single column name.")
  }
  if (!is.numeric(tiers) || !length(tiers) || anyNA(tiers) || any(tiers < 0) ||
      is.unsorted(tiers, strictly = TRUE)) {
    cli::cli_abort("{.arg tiers} must be increasing, non-negative tolerances.")
  }
  if (is.null(tier_var) && length(tiers) > 1L) {
    cli::cli_abort("{.arg tiers} needs {.arg tier_var}.")
  }
  check_count(ratio, "ratio")
  if (!is.logical(reuse) || length(reuse) != 1L || is.na(reuse)) {
    cli::cli_abort("{.arg reuse} must be {.code TRUE} or {.code FALSE}.")
  }
  if (!is.null(eligible) && !is.function(eligible)) {
    cli::cli_abort("{.arg eligible} must be a function {.code function(case, candidates)}.")
  }
  args <- list(id = id, exposure_date = exposure_date, entry = entry, exit = exit,
               exact = exact, tier_var = tier_var, tiers = tiers,
               ratio = as.integer(ratio), reuse = reuse, eligible = eligible)
  with_kept_seed(seed, {
    if (mice::is.mids(x)) {
      m <- x$m
      out <- lapply(seq_len(m), function(i) {
        d <- mice::complete(x, action = i)
        # NA means never exposed: keep the observed dates, even if the
        # imputation model filled them in.
        if (exposure_date %in% names(x$data)) d[[exposure_date]] <- x$data[[exposure_date]]
        riskset_one(d, args, imputation = i)
      })
      structure(out, class = "mi_riskset_list", m = m, ratio = as.integer(ratio),
                seed = seed)
    } else {
      riskset_one(x, args)
    }
  })
}

riskset_one <- function(d, args, imputation = NULL, call = rlang::caller_env(2)) {
  d <- as.data.frame(d)
  where <- if (!is.null(imputation)) paste0(" (imputation ", imputation, ")") else ""
  check_columns(c(args$id, args$exposure_date, args$entry, args$exit, args$exact,
                  args$tier_var), d, "x", call = call)
  idv <- d[[args$id]]
  if (anyNA(idv) || anyDuplicated(idv)) {
    cli::cli_abort("{.arg id} must be unique and not missing, one row per patient{where}.",
                   call = call)
  }
  ex <- d[[args$exposure_date]]
  en <- d[[args$entry]]
  ex_end <- d[[args$exit]]
  if (anyNA(en) || anyNA(ex_end)) {
    cli::cli_abort("{.arg entry} and {.arg exit} must not be missing{where}.", call = call)
  }
  if (any(en > ex_end)) {
    cli::cli_abort("{.arg entry} must not be after {.arg exit}{where}.", call = call)
  }
  tv <- NULL
  if (!is.null(args$tier_var)) {
    tv <- d[[args$tier_var]]
    if (!is.numeric(tv)) cli::cli_abort("{.arg tier_var} must be numeric.", call = call)
  }
  n <- nrow(d)
  # Locale-independent order of the ids.
  id_rank <- if (is.numeric(idv)) rank(idv, ties.method = "first") else
    match(as.character(idv), sort(as.character(idv), method = "radix"))
  # Exact-key groups (rows with a missing key match nobody).
  key <- if (length(args$exact)) {
    kd <- d[, args$exact, drop = FALSE]
    k <- do.call(paste, c(lapply(kd, function(v) as.character(v)), sep = "\r"))
    k[!stats::complete.cases(kd)] <- NA_character_
    k
  } else {
    rep("all", n)
  }
  by_key <- split(seq_len(n), factor(key, exclude = NA))

  exposed <- which(!is.na(ex))
  in_fu <- en[exposed] <= ex[exposed] & ex[exposed] <= ex_end[exposed]
  excluded <- exposed[!in_fu]
  cases <- exposed[in_fu]
  cases <- cases[order(ex[cases], id_rank[cases])]
  used <- logical(n)
  ntier <- length(args$tiers)
  drawn <- integer(ntier)
  completed <- integer(ntier)
  sets <- vector("list", length(cases))
  n_full <- n_part <- n_none <- 0L
  for (s in seq_along(cases)) {
    i <- cases[s]
    di <- ex[i]
    pool <- if (is.na(key[i])) integer() else by_key[[key[i]]]
    pool <- pool[pool != i & (is.na(ex[pool]) | ex[pool] > di) &
                   en[pool] <= di & ex_end[pool] >= di]
    if (!args$reuse) pool <- pool[!used[pool]]
    if (!is.null(args$eligible) && length(pool)) {
      ok <- args$eligible(d[i, , drop = FALSE], d[pool, , drop = FALSE])
      if (!is.logical(ok) || length(ok) != length(pool)) {
        cli::cli_abort("{.arg eligible} must return one logical value per candidate.",
                       call = call)
      }
      pool <- pool[!is.na(ok) & ok]
    }
    if (!is.null(tv)) pool <- pool[!is.na(tv[pool])]
    chosen <- integer()
    tier_of <- numeric()
    for (t in seq_len(ntier)) {
      need <- args$ratio - length(chosen)
      if (need <= 0L) break
      cand <- if (is.null(tv)) pool else
        pool[abs(tv[pool] - tv[i]) <= args$tiers[t] + 1e-9]
      cand <- setdiff(cand, chosen)
      if (!length(cand)) next
      cand <- cand[order(id_rank[cand])]
      take <- if (length(cand) <= need) cand else cand[sample.int(length(cand), need)]
      take <- take[order(id_rank[take])]
      chosen <- c(chosen, take)
      tier_of <- c(tier_of, rep(args$tiers[t], length(take)))
      drawn[t] <- drawn[t] + length(take)
      if (length(chosen) >= args$ratio) completed[t] <- completed[t] + 1L
    }
    if (!length(chosen)) {
      n_none <- n_none + 1L
      next
    }
    if (length(chosen) < args$ratio) n_part <- n_part + 1L else n_full <- n_full + 1L
    used[chosen] <- TRUE
    rows <- d[c(i, chosen), , drop = FALSE]
    rows$.role <- c("case", rep("control", length(chosen)))
    rows$.tier <- c(NA_real_, if (is.null(tv)) rep(NA_real_, length(chosen)) else tier_of)
    rows$.index_date <- rep(di, length(chosen) + 1L)
    sets[[s]] <- rows
  }
  keep <- !vapply(sets, is.null, logical(1))
  out <- do.call(rbind, sets[keep])
  if (is.null(out)) {
    out <- d[0, , drop = FALSE]
    out$.role <- character()
    out$.tier <- numeric()
    out$.index_date <- ex[0]
  }
  sizes <- vapply(sets[keep], nrow, integer(1))
  out <- cbind(out[, setdiff(names(out), c(".role", ".tier", ".index_date")), drop = FALSE],
               .set = rep(seq_along(sizes), sizes), out[, c(".role", ".tier", ".index_date")])
  rownames(out) <- NULL
  summ <- data.frame(tier = if (is.null(tv)) NA_real_ else args$tiers,
                     controls = drawn, sets_completed = completed)
  counts <- c(exposed = length(exposed), full = n_full, partial = n_part,
              unmatched = n_none, excluded = length(excluded))
  structure(out, class = c("mi_riskset", "data.frame"), summary = summ, counts = counts,
            ratio = args$ratio, tier_var = args$tier_var, exact = args$exact,
            reuse = args$reuse, unmatched_ids = idv[setdiff(cases, cases[keep])],
            excluded_ids = idv[excluded])
}

#' @export
print.mi_riskset <- function(x, n = 6L, ...) {
  cn <- attr(x, "counts")
  if (is.null(cn)) return(NextMethod())
  cli::cli_h1("Sequential risk-set matching")
  cli::cli_bullets(c(
    "*" = "{cn[['exposed']]} exposed patient{?s}: {cn[['full']]} matched to {attr(x, 'ratio')} control{?s}, {cn[['partial']]} to fewer, {cn[['unmatched']]} unmatched, {cn[['excluded']]} excluded (exposure outside follow-up).",
    "*" = "Exact keys: {if (length(attr(x, 'exact'))) attr(x, 'exact') else 'none'}; controls {if (isTRUE(attr(x, 'reuse'))) 'may be reused across sets' else 'used at most once'}.",
    "*" = "{nrow(x)} rows in {length(unique(x$.set))} set{?s}."
  ))
  if (!is.null(attr(x, "tier_var"))) {
    cli::cli_text("")
    cli::cli_text("Controls by tolerance of {.field {attr(x, 'tier_var')}}:")
    print(attr(x, "summary"), row.names = FALSE)
  }
  if (nrow(x)) {
    cli::cli_text("")
    cli::cli_text("First {min(n, nrow(x))} row{?s}:")
    print(utils::head(as.data.frame(unclass(x))[, names(x), drop = FALSE], n))
  }
  invisible(x)
}

#' @export
print.mi_riskset_list <- function(x, ...) {
  cli::cli_h1("Sequential risk-set matching on {attr(x, 'm')} imputations")
  cn <- do.call(rbind, lapply(x, attr, "counts"))
  rownames(cn) <- paste("imputation", seq_len(nrow(cn)))
  print(cn)
  invisible(x)
}
