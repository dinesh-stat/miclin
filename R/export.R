#' Export tables and plots to Word or Excel
#'
#' `mi_export()` writes gtsummary tables made by the package (or any
#' gtsummary table), data frames such as the output of [tidy()], and ggplot
#' figures such as [mi_km_plot()] to one Word (`.docx`) or Excel (`.xlsx`)
#' file. The format follows the extension of `path`.
#'
#' * **Word**: each table is converted with [gtsummary::as_flex_table()]
#'   (data frames with [flextable::flextable()]) and added to a document
#'   made with 'officer', with its footnotes and source notes; each name of
#'   `x` becomes a heading above its table. Plots are added as images.
#'   Needs 'flextable' and 'officer'.
#' * **Excel**: each table goes to its own worksheet, named after the names
#'   of `x` (or `Table 1`, `Table 2`, ...), with the column headers in bold,
#'   the levels of categorical variables indented and the footnotes and
#'   source notes under the table. Plots are saved as images on their own
#'   worksheet. Needs 'openxlsx'.
#'
#' Markdown in headers (such as `**Characteristic**`) is removed in Excel;
#' Word keeps gtsummary's formatting.
#'
#' @param x A gtsummary table, a data frame, a ggplot, or a (preferably
#'   named) list of them.
#' @param path File to write, ending in `.docx` or `.xlsx`.
#' @param title Optional title written at the top of a Word document (and
#'   above the table on each Excel worksheet).
#' @param overwrite Replace `path` if it exists?
#' @param landscape For Word: use landscape pages, for wide tables.
#' @param width,height Size of plots in inches.
#' @return `path`, invisibly.
#' @export
#' @examples
#' cc <- miclin_cohort[stats::complete.cases(miclin_cohort), ]
#' km <- mi_km(cc, survival::Surv(time, event) ~ treated)
#' tables <- list("Survival by arm" = tbl_km(km, times = c(1, 3, 5)),
#'                "Curve data" = tidy(km, times = c(1, 3, 5)))
#' if (requireNamespace("openxlsx", quietly = TRUE)) {
#'   mi_export(tables, tempfile(fileext = ".xlsx"))
#' }
#' if (requireNamespace("flextable", quietly = TRUE) &&
#'     requireNamespace("officer", quietly = TRUE)) {
#'   mi_export(tables, tempfile(fileext = ".docx"), title = "Results")
#' }
mi_export <- function(x, path, title = NULL, overwrite = FALSE,
                      landscape = FALSE, width = 7, height = 5) {
  items <- export_items(x)
  if (!is.character(path) || length(path) != 1L || is.na(path) || !nzchar(path)) {
    cli::cli_abort("{.arg path} must be a single file name.")
  }
  ext <- tolower(if (grepl(".", basename(path), fixed = TRUE)) sub(".*\\.", "", basename(path)) else "")
  if (!ext %in% c("docx", "xlsx")) {
    cli::cli_abort(c(
      "{.arg path} must end in {.file .docx} or {.file .xlsx}.",
      "x" = "Got {.file {basename(path)}}."
    ))
  }
  if (file.exists(path) && !isTRUE(overwrite)) {
    cli::cli_abort(c(
      "{.file {path}} already exists.",
      "i" = "Use {.code overwrite = TRUE} to replace it."
    ))
  }
  if (!is.null(title) && (!is.character(title) || length(title) != 1L)) {
    cli::cli_abort("{.arg title} must be a single string.")
  }
  if (any(vapply(items, inherits, logical(1), "ggplot"))) {
    rlang::check_installed("ggplot2", reason = "to export plots.")
  }
  if (ext == "docx") {
    export_docx(items, path, title, landscape, width, height)
  } else {
    export_xlsx(items, path, title, width, height)
  }
  invisible(path)
}

# A named list of tables and plots, with default names.
export_items <- function(x, call = rlang::caller_env()) {
  single <- inherits(x, c("gtsummary", "ggplot")) || is.data.frame(x)
  items <- if (single) list(x) else x
  if (!is.list(items) || length(items) == 0L) {
    cli::cli_abort("{.arg x} must be a gtsummary table, a data frame, a ggplot, or a list of them.",
                   call = call)
  }
  ok <- vapply(items, function(i) inherits(i, c("gtsummary", "ggplot")) || is.data.frame(i),
               logical(1))
  if (!all(ok)) {
    bad <- vapply(items[!ok], function(i) class(i)[1], character(1))
    cli::cli_abort(c(
      "Every element of {.arg x} must be a gtsummary table, a data frame or a ggplot.",
      "x" = "Found {.cls {unique(bad)}}."
    ), call = call)
  }
  nm <- names(items) %||% rep("", length(items))
  nm[is.na(nm)] <- ""
  default <- paste(ifelse(vapply(items, inherits, logical(1), "ggplot"), "Figure", "Table"),
                   seq_along(items))
  nm[!nzchar(nm)] <- default[!nzchar(nm)]
  names(items) <- nm
  items
}

# Footnotes, abbreviations and source notes of a gtsummary table.
table_notes <- function(tbl) {
  ts <- tbl$table_styling
  pick <- function(df, col) {
    if (is.null(df) || !nrow(df) || !col %in% names(df)) return(character())
    keep <- if ("remove" %in% names(df)) !df$remove else rep(TRUE, nrow(df))
    unique(stats::na.omit(df[[col]][keep]))
  }
  notes <- c(pick(ts$footnote_header, "footnote"),
             pick(ts$footnote_spanning_header, "footnote"),
             pick(ts$footnote_body, "footnote"),
             if (!is.null(ts$abbreviation) && nrow(ts$abbreviation))
               paste("Abbreviations:", paste(pick(ts$abbreviation, "abbreviation"), collapse = ", ")),
             pick(ts$source_note, "source_note"))
  strip_md(notes[nzchar(notes)])
}

strip_md <- function(x) {
  x <- gsub("\\*\\*|__", "", x)
  x <- gsub("(^|[^*])\\*([^*]+)\\*", "\\1\\2", x)
  gsub("\\s*\n\\s*", " ", x)
}

# A gtsummary table as a plain data frame: headers without markdown and the
# levels of categorical variables indented.
gtsummary_frame <- function(tbl) {
  df <- as.data.frame(gtsummary::as_tibble(tbl, col_labels = TRUE), check.names = FALSE,
                      stringsAsFactors = FALSE)
  names(df) <- strip_md(names(df))
  body <- tbl$table_body
  if ("row_type" %in% names(body) && nrow(body) == nrow(df) && ncol(df) > 0L) {
    lvl <- !is.na(body$row_type) & body$row_type != "label"
    df[[1]][lvl] <- paste0("    ", df[[1]][lvl])
  }
  df[] <- lapply(df, function(v) if (is.character(v)) strip_md(v) else v)
  df
}

export_docx <- function(items, path, title, landscape, width, height) {
  rlang::check_installed(c("flextable", "officer"), reason = "to write Word files.")
  doc <- officer::read_docx()
  if (!is.null(title)) doc <- officer::body_add_par(doc, title, style = "heading 1")
  for (k in seq_along(items)) {
    it <- items[[k]]
    doc <- officer::body_add_par(doc, names(items)[k], style = "heading 2")
    if (inherits(it, "ggplot")) {
      doc <- officer::body_add_gg(doc, it, width = width, height = height)
    } else {
      ft <- if (inherits(it, "gtsummary")) gtsummary::as_flex_table(it) else
        flextable::autofit(flextable::flextable(as.data.frame(it)))
      doc <- flextable::body_add_flextable(doc, ft)
    }
    doc <- officer::body_add_par(doc, "")
  }
  if (landscape) {
    doc <- officer::body_set_default_section(
      doc, officer::prop_section(page_size = officer::page_size(orient = "landscape"))
    )
  }
  print(doc, target = path)
  invisible(path)
}

export_xlsx <- function(items, path, title, width, height) {
  rlang::check_installed("openxlsx", reason = "to write Excel files.")
  wb <- openxlsx::createWorkbook()
  sheets <- sheet_names(names(items))
  bold <- openxlsx::createStyle(textDecoration = "bold")
  head <- openxlsx::createStyle(textDecoration = "bold", border = "bottom")
  note <- openxlsx::createStyle(fontColour = "#555555", textDecoration = "italic")
  tmp <- character()
  on.exit(unlink(tmp), add = TRUE)
  for (k in seq_along(items)) {
    it <- items[[k]]
    sh <- sheets[k]
    openxlsx::addWorksheet(wb, sh)
    row <- 1L
    for (txt in c(title, names(items)[k])) {
      openxlsx::writeData(wb, sh, txt, startRow = row)
      openxlsx::addStyle(wb, sh, bold, rows = row, cols = 1)
      row <- row + 1L
    }
    row <- row + 1L
    if (inherits(it, "ggplot")) {
      f <- tempfile(fileext = ".png")
      tmp <- c(tmp, f)
      ggplot2::ggsave(f, it, width = width, height = height, dpi = 150)
      openxlsx::insertImage(wb, sh, f, startRow = row, width = width, height = height)
      next
    }
    if (inherits(it, "gtsummary")) {
      df <- gtsummary_frame(it)
      notes <- table_notes(it)
    } else {
      df <- as.data.frame(it, stringsAsFactors = FALSE)
      notes <- character()
    }
    openxlsx::writeData(wb, sh, df, startRow = row, headerStyle = head, keepNA = FALSE)
    openxlsx::setColWidths(wb, sh, cols = seq_len(max(1L, ncol(df))), widths = "auto")
    row <- row + nrow(df) + 2L
    for (n in notes) {
      openxlsx::writeData(wb, sh, n, startRow = row)
      openxlsx::addStyle(wb, sh, note, rows = row, cols = 1)
      row <- row + 1L
    }
  }
  openxlsx::saveWorkbook(wb, path, overwrite = TRUE)
  invisible(path)
}

# Valid, unique Excel worksheet names: at most 31 characters, none of
# []:*?/\ and not blank.
sheet_names <- function(x) {
  x <- gsub("[][*?/\\\\:]", "-", x)
  x <- trimws(substr(x, 1L, 31L))
  x[!nzchar(x)] <- "Sheet"
  out <- character(length(x))
  for (i in seq_along(x)) {
    cand <- x[i]
    k <- 1L
    while (tolower(cand) %in% tolower(out[seq_len(i - 1L)])) {
      k <- k + 1L
      suffix <- paste0(" (", k, ")")
      cand <- paste0(substr(x[i], 1L, 31L - nchar(suffix)), suffix)
    }
    out[i] <- cand
  }
  out
}
