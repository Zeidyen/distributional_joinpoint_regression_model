#' Distributional features from a table of yearly summaries
#'
#' For agencies that hold summaries rather than individual records: build a `dj_features`
#' object from a table with one row per period and feature.
#'
#' @param data A data frame.
#' @param period,feature,estimate,se Names of the columns holding the period (numeric, e.g.
#'   year), the feature name, the estimate and its standard error. Estimates should be on the
#'   log scale: the log median for the level, log(upper/median) and log(median/lower) for the
#'   tails, so that slopes are growth rates.
#' @return An object of class `dj_features`: a data frame with columns `period`, `feature`,
#'   `estimate` and `se`.
#' @seealso [dj_features()] to compute features from survey microdata; [dj_fit()].
#' @examples
#' head(brfss_bmi)
#' ft <- dj_features_table(brfss_bmi)
#' ft
#' @export
dj_features_table <- function(data, period = "period", feature = "feature", estimate = "estimate",
                              se = "se") {
  stopifnot(is.data.frame(data), all(c(period, feature, estimate, se) %in% names(data)))
  out <- data.frame(period = as.numeric(data[[period]]), feature = as.character(data[[feature]]),
                    estimate = as.numeric(data[[estimate]]), se = as.numeric(data[[se]]),
                    stringsAsFactors = FALSE)
  if (anyNA(out)) stop("missing values in the table")
  if (any(out$se <= 0)) stop("standard errors must be positive")
  dup <- duplicated(out[c("period", "feature")])
  if (any(dup)) stop("more than one row for the same period and feature")
  out <- out[order(out$feature, out$period), ]
  rownames(out) <- NULL
  .new_features(out, probs = NULL, cov = NULL, source = "table")
}

.new_features <- function(df, probs, cov, source, n = NULL) {
  structure(df, class = c("dj_features", "data.frame"), probs = probs, cov = cov,
            source = source, n = n)
}

#' @export
print.dj_features <- function(x, ...) {
  per <- range(x$period)
  cat(sprintf("Distributional features: %d periods (%g-%g), features: %s\n",
              length(unique(x$period)), per[1], per[2], paste(unique(x$feature), collapse = ", ")))
  pr <- attr(x, "probs")
  if (!is.null(pr)) cat("Percentiles:", paste(sprintf("%s = %g", names(pr), pr), collapse = ", "), "\n")
  print(utils::head(as.data.frame(x), 6), row.names = FALSE)
  if (nrow(x) > 6) cat(sprintf("... %d more rows\n", nrow(x) - 6))
  invisible(x)
}
