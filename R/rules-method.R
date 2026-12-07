# Choose a mice method for one variable, with a reason.
#
# `info` is one row of mi_diagnose()$variables. `numeric_binary` tells whether
# a binary variable is stored as a number (mice's logreg needs a factor).
choose_method <- function(info, numeric_binary = FALSE, high_dim = FALSE,
                          sparse_n = 10L) {
  type <- info$type
  if (type == "date") {
    return(c(method = "", reason = "date; not imputed or used as a predictor"))
  }
  if (info$n_missing == 0L) {
    return(c(method = "", reason = "no missing values"))
  }
  if (type == "other") {
    return(c(method = "", reason = "unsupported type; not imputed"))
  }
  sparse <- type %in% c("binary", "nominal", "ordinal") &&
    !is.na(info$min_level_n) && info$min_level_n < sparse_n
  if (sparse) {
    return(c(method = "cart",
             reason = paste0("a level has under ", sparse_n,
                             " cases; regression models would be unstable")))
  }
  if (high_dim) {
    return(c(method = "cart",
             reason = "many predictors relative to rows; cart selects them"))
  }
  switch(
    type,
    continuous = c(method = "pmm",
                   reason = "continuous; pmm keeps observed values, robust to skew"),
    count = c(method = "pmm",
              reason = "count with many zeros; pmm avoids impossible values"),
    binary = if (numeric_binary) {
      c(method = "pmm",
        reason = "0/1 stored as a number; pmm keeps values in {0, 1}")
    } else {
      c(method = "logreg", reason = "binary factor")
    },
    nominal = c(method = "polyreg", reason = "unordered factor, 3+ levels"),
    ordinal = c(method = "polr", reason = "ordered factor, 3+ levels")
  )
}

# Pairs of numeric columns with |r| above a threshold.
collinear_pairs <- function(data, threshold = 0.95) {
  num <- names(data)[vapply(data, is.numeric, logical(1))]
  if (length(num) < 2L) return(character())
  r <- suppressWarnings(cor(data[num], use = "pairwise.complete.obs"))
  idx <- which(abs(r) > threshold & upper.tri(r), arr.ind = TRUE)
  if (nrow(idx) == 0L) return(character())
  paste(rownames(r)[idx[, 1]], colnames(r)[idx[, 2]], sep = " ~ ")
}
