# tbl_summary_mi() for complete data -----------------------------------------

tbl_summary_df <- function(data, by, include, statistic, digits, label, type,
                           value, sort, percent, missing, drop_empty_levels = TRUE,
                           call = rlang::caller_env()) {
  check_data_frame(data, call = call)
  check_columns(by, data, "by", call = call)
  if (length(by) > 1L) {
    cli::cli_abort("{.arg by} must be a single column name.", call = call)
  }
  include <- include %||% setdiff(names(data), by)
  check_columns(include, data, "include", call = call)
  include <- setdiff(include, by)
  cols <- c(by, include)
  args <- list(by = by, include = include, statistic = statistic,
               digits = digits, label = label, type = type, value = value,
               sort = sort, percent = percent)
  args <- args[!vapply(args, is.null, logical(1))]
  d <- data[, cols, drop = FALSE]
  if (drop_empty_levels) d <- set_levels(d, used_levels(list(d)))
  x <- observed_note(summary_tbl(d, args, missing = if (missing == "original") "ifany" else "no"))
  x$inputs_mi <- list(data = d, observed = d, by = by, include = include,
                      statistic = statistic, digits = digits, label = label,
                      type = type, value = value, sort = sort,
                      percent = percent, missing = missing)
  x$call_list <- list(tbl_summary_mi = match.call())
  class(x) <- c("tbl_summary_mi", class(x))
  x
}

# tbl_summary_mi() for matched or weighted data --------------------------------

tbl_summary_causal <- function(x, by, include, statistic, digits, label, type,
                               value, sort, percent, show,
                               call = rlang::caller_env()) {
  rlang::check_installed("survey", reason = "for weighted summary tables.")
  check_svy_stack()
  info <- causal_info(x)
  if (is_mi_causal(x)) {
    base <- x$object
    if (!mice::is.mids(base)) {
      cli::cli_abort("Cannot find the imputed data inside {.arg data}.", call = call)
    }
    obs <- base$data
  } else {
    base <- causal_base_data(x, call = call)
    obs <- base
  }
  check_columns(by, obs, "by", call = call)
  if (length(by) > 1L) {
    cli::cli_abort("{.arg by} must be a single column name.", call = call)
  }
  if (is_continuous_treatment(x) && identical(by, causal_info(x)$treatment)) {
    cli::cli_abort(c("A continuous treatment cannot split the table into columns.",
                     "i" = "Use {.fn mi_balance} for treatment-covariate correlations."),
                   call = call)
  }
  include <- include %||% setdiff(all.vars(info$formula[[3]]), ".")
  check_columns(include, obs, "include", call = call)
  include <- setdiff(include, c(by, "weights", "subclass", "distance"))
  include <- include[!is_helper_col(include)]
  if (length(include) == 0L) {
    cli::cli_abort("No variables left to summarise.", call = call)
  }
  cols <- c(by, include)
  args <- list(by = by, include = include, statistic = statistic,
               digits = digits, label = label, type = type, value = value,
               sort = sort, percent = percent)
  args <- args[!vapply(args, is.null, logical(1))]

  if (show == "observed") {
    return(summary_tbl(obs[, cols, drop = FALSE], args, missing = "ifany"))
  }

  m <- n_imputations(x)
  completed <- lapply(seq_len(m), function(i) {
    d <- causal_data(x, i)[, c(cols, "weights"), drop = FALSE]
    for (v in cols) {
      lab <- attr(obs[[v]], "label", exact = TRUE)
      if (!is.null(lab)) attr(d[[v]], "label") <- lab
    }
    d
  })

  first <- svy_tbl(completed[[1]], args)
  resolved <- first$inputs
  resolved$data <- NULL
  resolved$missing <- NULL
  rest <- svy_fast_tables(first, completed, args)
  if (is.null(rest)) rest <- lapply(completed[-1], svy_tbl, args = resolved)
  tbls <- c(list(first), rest)
  pooled <- pool_ards(lapply(tbls, function(t) t$cards$tbl_svysummary))

  rendered <- do.call(gtsummary::tbl_ard_summary, list(
    cards = pooled, by = by, statistic = resolved$statistic,
    type = resolved$type, missing = "no", include = include
  ))
  out <- splice_stats(first, rendered)
  out$cards$tbl_svysummary <- pooled
  out <- pool_header_n(out, tbls)
  out <- add_ess_header(out, x, by, info)
  out$inputs$data <- x
  out$inputs_mi <- list(data = x, observed = obs, by = by, include = include,
                        statistic = statistic, digits = digits, label = label,
                        type = type, value = value, sort = sort,
                        percent = percent, missing = "no",
                        pool_quantiles = "average", weighted = TRUE)
  out$call_list <- list(tbl_summary_mi = match.call())
  class(out) <- c("tbl_summary_mi", "tbl_svysummary", "tbl_summary", "gtsummary")

  how <- if (info$type == "matching") {
    paste0("matching (", info$method, ")")
  } else {
    paste0("weighting (", info$method, ")")
  }
  out <- gtsummary::modify_source_note(out, if (m > 1L) {
    paste0("Weighted statistics averaged over m = ", m, " imputations; weights from ",
           how, ", estimand ", estimand_label(x),
           "; medians, percentiles and ranges averaged over imputations. ",
           rounding_note())
  } else {
    paste0("Weighted statistics; weights from ", how, ", estimand ",
           estimand_label(x), ". ", rounding_note())
  })

  if (show == "both") {
    before_data <- if (mice::is.mids(base)) as_plain_mids(base) else base[, cols, drop = FALSE]
    before_args <- c(list(data = before_data), args,
                     list(missing = "no", show = "imputed"))
    before <- do.call(tbl_summary_mi, before_args)
    before$inputs_mi$smd_source <- x
    after <- if (info$type == "matching") "**After matching**" else "**After weighting**"
    return(merge_parts(list(before, out), c("**Before**", after)))
  }
  out
}

# gtsummary::tbl_svysummary() itself fails ("columns are not present") with
# cards >= 0.9.0 and cardx < 0.3.3, whose survey methods predate the stricter
# ARD checks of cards 0.9.0; cardx 0.3.3 works with it. Say so before
# building the table rather than letting the error surface from deep inside.
svy_stack_broken <- function(cards = utils::packageVersion("cards"),
                             cardx = utils::packageVersion("cardx")) {
  cards >= "0.9.0" && cardx < "0.3.3"
}

check_svy_stack <- function(call = rlang::caller_env()) {
  if (!rlang::is_installed("cardx") || !rlang::is_installed("cards")) return(invisible())
  if (svy_stack_broken()) {
    cli::cli_abort(c(
      "Weighted summary tables need {.pkg cardx} 0.3.3 or later with {.pkg cards} \\
       {utils::packageVersion('cards')}.",
      "x" = "{.pkg cardx} {utils::packageVersion('cardx')} is installed; with it \\
             {.fn gtsummary::tbl_svysummary} fails.",
      "i" = "Update it with {.code install.packages(\"cardx\")}."
    ), call = call)
  }
  invisible()
}

svy_tbl <- function(d, args) {
  design <- survey::svydesign(ids = ~1, weights = ~weights, data = d)
  args$data <- design
  args$missing <- "no"
  do.call(gtsummary::tbl_svysummary, args)
}

# Average the weighted Ns shown in the column headers over imputations.
pool_header_n <- function(x, tbls) {
  stat_cols <- c("modify_stat_N", "modify_stat_n", "modify_stat_p")
  hdr <- x$table_styling$header
  for (sc in intersect(stat_cols, names(hdr))) {
    vals <- vapply(tbls, function(t) as.numeric(t$table_styling$header[[sc]]),
                   numeric(nrow(hdr)))
    hdr[[sc]] <- rowMeans(matrix(vals, nrow = nrow(hdr)))
  }
  x$table_styling$header <- hdr
  stat <- grep("^stat_[0-9]+$", hdr$column, value = TRUE)
  if (identical(stat, "stat_0")) {
    x <- gtsummary::modify_header(x, stat_0 = "**N = {style_number(N)}**")
  } else {
    labels <- stats::setNames(
      as.list(rep("**{level}**  \nN = {style_number(n)}", length(stat))), stat
    )
    x <- do.call(gtsummary::modify_header, c(list(x), labels))
  }
  x
}

# Add the effective sample size of each arm to the column headers when the
# columns are the treatment arms.
add_ess_header <- function(x, obj, by, info) {
  if (!identical(by, info$treatment)) return(x)
  e <- mi_ess(obj)
  if (n_imputations(obj) > 1L) e <- e[e$imputation == "mean", , drop = FALSE]
  hdr <- x$table_styling$header
  stat <- grep("^stat_[0-9]+$", hdr$column, value = TRUE)
  lev <- hdr$modify_stat_level[match(stat, hdr$column)]
  if (is.null(lev)) return(x)
  k <- match(as.character(unlist(lev)), as.character(e$arm))
  if (anyNA(k)) return(x)
  labels <- stats::setNames(as.list(paste0(
    "**{level}**  \nN = {style_number(n)}; ESS = ", gtsummary::style_number(e$ess[k])
  )), stat)
  x <- do.call(gtsummary::modify_header, c(list(x), labels))
  gtsummary::modify_footnote_header(
    x, footnote = paste0("ESS: effective sample size (Kish)",
                         if (n_imputations(obj) > 1L) ", averaged over imputations" else ""),
    columns = dplyr::all_of(stat), replace = FALSE
  )
}

# tbl_merge() that remembers its parts, so add_smd_mi() can rebuild it.
merge_parts <- function(parts, spanners) {
  out <- gtsummary::tbl_merge(parts, tab_spanner = spanners)
  out$mi_parts <- list(tbls = parts, spanners = spanners)
  out
}

#' Add standardized mean differences to a summary table
#'
#' `add_smd_mi()` adds a column of standardized mean differences (SMDs)
#' between the two groups of a [tbl_summary_mi()] table, averaged over the
#' imputations.
#'
#' SMDs are computed with [cobalt::bal.tab()], so they match [mi_balance()]
#' and [tbl_balance()]:
#'
#' * On imputed data (a `mids`): unadjusted SMDs, using the pooled standard
#'   deviation, averaged over imputations.
#' * After [mi_match()] or [mi_weight()]: the adjusted (matched or weighted)
#'   SMDs; in the "Before" part of `show = "both"` the unadjusted SMDs of
#'   the same balance table.
#'
#' Continuous variables use the standardized difference in means; binary
#' variables the standardized difference in proportions, shown on the
#' variable's row; variables with three or more levels get one SMD per
#' level. Differences are treated minus control (second group minus first).
#'
#' On a table from `tbl_summary_mi(show = "both")` the SMD column is added to
#' every imputed part.
#'
#' @param x A table from [tbl_summary_mi()] with a binary `by` variable.
#' @return `x` with an `smd` column.
#' @export
#' @examples
#' \donttest{
#' imp <- mi_impute(miclin_cohort, treatment = "treated", time = "time",
#'                  event = "event", id = "id", m_rule = "fixed", m = 2,
#'                  seed = 1, check = FALSE)
#' w <- mi_weight(imp, treated ~ age + sex + bmi + stage + smoking)
#' tbl_summary_mi(w, by = "treated", show = "both") |>
#'   add_smd_mi()
#' }
add_smd_mi <- function(x) {
  if (!is.null(x$mi_parts)) {
    parts <- lapply(x$mi_parts$tbls, function(p) {
      if (inherits(p, "tbl_summary_mi")) add_smd_mi(p) else p
    })
    return(merge_parts(parts, x$mi_parts$spanners))
  }
  if (!inherits(x, "tbl_summary_mi")) {
    cli::cli_abort("{.arg x} must be a table from {.fn tbl_summary_mi}.")
  }
  if ("add_smd_mi" %in% names(x$call_list)) {
    cli::cli_abort("{.fn add_smd_mi} has already been called on this table.")
  }
  a <- x$inputs_mi
  by <- a$by
  if (is.null(by)) {
    cli::cli_abort("{.fn add_smd_mi} needs a table made with {.arg by}.")
  }
  src <- a$smd_source %||% a$data
  vars <- a$include
  if (is_causal(src)) {
    info <- causal_info(src)
    if (!identical(by, info$treatment)) {
      cli::cli_abort("{.arg by} must be the treatment {.val {info$treatment}} to compute SMDs.")
    }
    ps_vars <- all.vars(info$formula[[3]])
    extra <- setdiff(vars, ps_vars)
    bal_args <- list(strip_mi_causal(src), stats = "mean.diffs",
                     binary = "std", un = TRUE)
    if (length(extra)) {
      bal_args$addl <- stats::as.formula(paste("~", paste(extra, collapse = " + ")))
    }
    bal <- do.call(cobalt::bal.tab, bal_args)
    which <- if (is.null(a$smd_source)) "Mean.Diff.Adj" else "Mean.Diff.Un"
    what <- if (is.null(a$smd_source)) {
      if (info$type == "matching") "after matching" else "after weighting"
    } else {
      "before adjustment"
    }
  } else {
    obs <- if (mice::is.mids(src)) src$data[[by]] else src[[by]]
    if (length(unique(obs[!is.na(obs)])) != 2L) {
      cli::cli_abort("{.fn add_smd_mi} supports only a binary {.arg by} variable.")
    }
    f <- stats::as.formula(paste(by, "~", paste(vars, collapse = " + ")))
    bal <- if (mice::is.mids(src)) {
      cobalt::bal.tab(f, data = mice::complete(src, action = "long"), imp = ".imp",
                      stats = "mean.diffs", binary = "std", s.d.denom = "pooled")
    } else {
      cobalt::bal.tab(f, data = src, stats = "mean.diffs", binary = "std",
                      s.d.denom = "pooled")
    }
    which <- "Mean.Diff.Un"
    what <- "unadjusted"
  }
  across <- bal$Balance.Across.Imputations
  if (is.null(across)) {
    across <- bal$Balance
    which <- sub("^Mean\\.", "", which)
  }
  smd <- stats::setNames(across[[which]], rownames(across))

  x <- gtsummary::modify_table_body(x, function(tb) {
    tb$smd <- smd_for_rows(tb, smd)
    tb
  })
  x <- gtsummary::modify_header(x, smd = "**SMD**")
  x <- gtsummary::modify_fmt_fun(x, smd = gtsummary::label_style_number(digits = 3))
  m <- n_imputations(src)
  x <- gtsummary::modify_footnote_header(
    x,
    footnote = paste0("Standardized mean difference ", what, " (second group minus first), ",
                      if (m > 1L) paste0("averaged over m = ", m, " imputations, "),
                      "from cobalt::bal.tab(); ",
                      "binary variables: standardized difference in proportions; ",
                      "categorical variables: one per level"),
    columns = "smd"
  )
  x$call_list$add_smd_mi <- match.call()
  x
}

# Place cobalt's SMDs on table rows: the variable's own name on its label
# row; "var_level" names on level rows, or on the label row when a binary
# variable has a single cobalt row.
smd_for_rows <- function(tb, smd) {
  out <- rep(NA_real_, nrow(tb))
  for (v in unique(tb$variable)) {
    rows <- which(tb$variable == v)
    label_row <- rows[tb$row_type[rows] == "label"]
    level_rows <- rows[tb$row_type[rows] == "level"]
    if (v %in% names(smd)) {
      out[label_row] <- smd[[v]]
      next
    }
    lvl_names <- paste0(v, "_", tb$label[level_rows])
    hit <- lvl_names %in% names(smd)
    if (sum(hit) == 1L && length(level_rows) == 2L) {
      out[label_row] <- smd[[lvl_names[hit]]]
    } else if (any(hit)) {
      out[level_rows[hit]] <- smd[lvl_names[hit]]
    } else if (length(label_row)) {
      # A dichotomous row shows one level; cobalt names it var_level.
      cand <- grep(paste0("^", v, "_"), names(smd), value = TRUE)
      if (length(cand) == 1L) out[label_row] <- smd[[cand]]
    }
  }
  unname(out)
}

# Weighted summaries of imputations 2..m without tbl_svysummary() --------

# tbl_svysummary() spends most of its time assembling its analysis results
# data (ARD), a cost paid again for every imputation. The first imputation's
# table gives the ARD, and for each later imputation svy_fast_tables()
# recomputes each numeric statistic in it directly from the completed data
# (weighted counts, proportions and their survey standard errors, means,
# variances, quantiles by survey's "math" rule, minima and maxima). It
# returns NULL, so that the caller builds the tables with tbl_svysummary()
# as before, when
# * the ARD holds a statistic or context this does not compute, or
#   percentages are not by column;
# * the recomputed statistics of the first imputation differ from those of
#   tbl_svysummary() (a check against a change in 'cardx' or 'survey').
# Set options(miclin.fast_tables = FALSE) to always use tbl_svysummary().
svy_fast_tables <- function(first, completed, args) {
  if (!isTRUE(getOption("miclin.fast_tables", TRUE)) || length(completed) < 2L) {
    return(NULL)
  }
  if (!is.null(args$percent) && !identical(args$percent, "column")) return(NULL)
  ard <- first$cards$tbl_svysummary
  plan <- svy_plan(ard)
  if (is.null(plan)) return(NULL)
  hdr <- first$table_styling$header
  if (!all(c("modify_stat_N", "modify_stat_level") %in% names(hdr))) return(NULL)

  ref <- vapply(ard$stat[plan$row], as.numeric, numeric(1))
  own <- tryCatch(svy_values(plan, completed[[1]]), error = function(e) NULL)
  if (is.null(own) || !identical(is.na(own), is.na(ref)) ||
      !isTRUE(all.equal(own, ref, tolerance = 1e-8))) {
    return(NULL)
  }
  head1 <- svy_header(hdr, plan, own)
  if (is.null(head1) || !isTRUE(all.equal(head1, hdr, tolerance = 1e-8))) return(NULL)

  lapply(completed[-1], function(d) {
    v <- svy_values(plan, d)
    a <- ard
    a$stat[plan$row] <- as.list(v)
    list(cards = list(tbl_svysummary = a),
         table_styling = list(header = svy_header(hdr, plan, v)))
  })
}

svy_level <- function(e) {
  if (is.null(e) || length(e) != 1L) NA_character_ else as.character(e)
}

# One row per numeric statistic of the ARD: where it is and what it is.
svy_plan <- function(ard) {
  numeric_row <- which(vapply(ard$stat, is_scalar_number, logical(1)))
  if (!length(numeric_row)) return(NULL)
  ctx <- ard$context[numeric_row]
  name <- ard$stat_name[numeric_row]
  quant <- name == "median" | grepl("^p[0-9]{1,3}$", name)
  cat_stats <- c("n", "N", "p", "p.std.error", "n_unweighted", "N_unweighted",
                 "p_unweighted")
  ok <- (ctx == "missing" & name %in% c("N_obs", "N_miss", "N_nonmiss", "p_miss",
                                         "p_nonmiss", "N_obs_unweighted",
                                         "N_miss_unweighted", "N_nonmiss_unweighted",
                                         "p_miss_unweighted", "p_nonmiss_unweighted")) |
    (ctx %in% c("categorical", "dichotomous") & name %in% cat_stats) |
    (ctx == "continuous" & (name %in% c("mean", "sd", "var", "sum", "min", "max") | quant)) |
    (ctx == "total_n" & name %in% c("N", "N_unweighted"))
  if (!all(ok)) return(NULL)
  group <- if ("group1" %in% names(ard)) ard$group1[numeric_row] else rep(NA_character_, length(ctx))
  glev <- if ("group1_level" %in% names(ard)) {
    vapply(ard$group1_level[numeric_row], svy_level, character(1))
  } else {
    rep(NA_character_, length(ctx))
  }
  if ("group2" %in% names(ard) && any(!is.na(ard$group2[numeric_row]))) return(NULL)
  vlev <- vapply(ard$variable_level[numeric_row], svy_level, character(1))
  prob <- ifelse(name == "median", 0.5,
                 suppressWarnings(as.numeric(sub("^p", "", name))) / 100)
  data.frame(row = numeric_row, context = ctx, stat_name = name,
             group = group, group_level = glev, variable = ard$variable[numeric_row],
             variable_level = vlev, quantile = ifelse(quant, prob, NA_real_),
             stringsAsFactors = FALSE)
}

# survey's qrule = "math" quantile (survey:::qrule_math()).
svy_quantile_math <- function(x, w, p) {
  keep <- w != 0
  x <- x[keep]
  w <- w[keep]
  if (!length(x)) return(NA_real_)
  o <- order(x)
  x <- x[o]
  cw <- cumsum(w[o])
  tot <- cw[length(cw)]
  below <- which(cw <= p * tot)
  pos <- if (length(below)) max(below) else 1L
  nxt <- if (pos == length(x)) pos else pos + 1L
  if (p - cw[pos] / tot <= 0) x[pos] else x[nxt]
}

# Recompute every statistic of the plan from one completed data set.
svy_values <- function(plan, d) {
  w <- d$weights
  n_all <- nrow(d)
  masks <- list()
  in_group <- function(g, lev) {
    if (is.na(g)) return(rep(TRUE, n_all))
    key <- paste(g, lev, sep = "\r")
    if (is.null(masks[[key]])) {
      masks[[key]] <<- !is.na(d[[g]]) & as.character(d[[g]]) == lev
    }
    masks[[key]]
  }
  chars <- list()
  as_chr <- function(v) {
    if (is.null(chars[[v]])) chars[[v]] <<- as.character(d[[v]])
    chars[[v]]
  }
  out <- numeric(nrow(plan))
  for (r in seq_len(nrow(plan))) {
    p <- plan[r, ]
    name <- p$stat_name
    if (p$context == "total_n") {
      out[r] <- if (name == "N") sum(w) else n_all
      next
    }
    g <- in_group(p$group, p$group_level)
    x <- d[[p$variable]]
    miss <- is.na(x)
    if (p$context == "missing") {
      wo <- sum(w[g])
      wm <- sum(w[g & miss])
      uo <- sum(g)
      um <- sum(g & miss)
      out[r] <- switch(name,
        N_obs = wo, N_miss = wm, N_nonmiss = wo - wm,
        p_miss = wm / wo, p_nonmiss = (wo - wm) / wo,
        N_obs_unweighted = uo, N_miss_unweighted = um,
        N_nonmiss_unweighted = uo - um,
        p_miss_unweighted = um / uo, p_nonmiss_unweighted = (uo - um) / uo)
      next
    }
    keep <- g & !miss
    if (p$context %in% c("categorical", "dichotomous")) {
      hit <- keep & as_chr(p$variable) == p$variable_level
      hit[is.na(hit)] <- FALSE
      nw <- sum(w[hit])
      Nw <- sum(w[keep])
      out[r] <- switch(name,
        n = nw, N = Nw, p = nw / Nw,
        n_unweighted = sum(hit), N_unweighted = sum(keep),
        p_unweighted = sum(hit) / sum(keep),
        p.std.error = {
          # linearization SE of the domain proportion, as svyby(svymean):
          # the domain (and its rows with a value) is a subpopulation of
          # all rows of the design
          ph <- nw / Nw
          u <- w[keep] * (hit[keep] - ph) / Nw
          m <- n_all
          sqrt(m / (m - 1) * sum(u^2))
        })
      next
    }
    xs <- as.numeric(x[keep])
    ws <- w[keep]
    out[r] <- if (!is.na(p$quantile)) {
      svy_quantile_math(xs, ws, p$quantile)
    } else {
      switch(name,
        mean = sum(ws * xs) / sum(ws),
        sum = sum(ws * xs),
        min = if (any(ws > 0)) min(xs[ws > 0]) else NA_real_,
        max = if (any(ws > 0)) max(xs[ws > 0]) else NA_real_,
        var = , sd = {
          nn <- sum(ws != 0)
          v <- if (nn > 1L) {
            mu <- sum(ws * xs) / sum(ws)
            sum(ws * (xs - mu)^2 * nn / (nn - 1)) / sum(ws)
          } else {
            NA_real_
          }
          if (name == "sd") sqrt(v) else v
        })
    }
  }
  out
}

# The header statistics (N, and n and p of each column) from recomputed
# ARD values: the counts of the `by` variable without a group.
svy_header <- function(hdr, plan, values) {
  byrows <- plan$context == "categorical" & is.na(plan$group)
  tot <- values[plan$context == "total_n" & plan$stat_name == "N"]
  if (length(tot) != 1L) return(NULL)
  hdr$modify_stat_N[] <- tot
  stat <- !is.na(hdr$modify_stat_level)
  for (i in which(stat)) {
    lev <- as.character(hdr$modify_stat_level[[i]])
    for (s in c("n", "p")) {
      col <- paste0("modify_stat_", s)
      if (!col %in% names(hdr)) next
      v <- values[byrows & plan$stat_name == s & plan$variable_level == lev]
      if (length(v) != 1L) return(NULL)
      hdr[[col]][i] <- v
    }
  }
  hdr
}
