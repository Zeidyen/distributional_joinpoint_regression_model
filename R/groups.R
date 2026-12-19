#' Compare two groups
#'
#' Compares the trends of the same features in two disjoint groups (e.g. men and women) through the
#' difference series \eqn{z^A_t - z^B_t}. Shocks common to a survey year affect both groups and
#' largely cancel in the difference, so group comparisons are often far more precise than either
#' group's own trend. For each feature it reports:
#' \itemize{
#'   \item the trend of the gap: the slope of a straight line fitted to the difference series, as a
#'     percent per period. It is the difference between the groups' growth rates; a positive value
#'     means the feature grew faster in group A.
#'   \item a parallelism test: a permutation test of a constant difference (parallel trends) against
#'     a joinpoint model for the difference with up to `kmax` joinpoints, as in the test of
#'     parallelism of the Joinpoint software.
#'   \item the common-joinpoint test of [dj_common_test()] between the two groups' series, when both
#'     have a selected joinpoint.
#' }
#' The variance of the difference is taken as the sum of the two groups' variances, ignoring any
#' covariance between their estimates (from shared strata, clusters or weight calibration). Fixed
#' steps and the autocorrelation `rho` are those of the fits.
#'
#' @param fit_a,fit_b `dj_fit` objects for the two groups, covering the same periods with the same
#'   settings.
#' @param features Features to compare (default: all features fitted in both, median and tails first).
#' @param labels Names of the two groups.
#' @param kmax Largest number of joinpoints in the alternative of the parallelism test.
#' @param nperm Permutations for the parallelism test.
#' @param nperm_common Permutations for the common-joinpoint test.
#' @param nboot Bootstrap replicates for the interval of the gap trend.
#' @param seed Optional random seed.
#' @return An object of class `dj_groups`: a data frame with one row per feature, with the gap trend
#'   (`gap_trend`, percent per period) and its parametric and bootstrap 95% intervals, the
#'   parallelism p-value and the common-joinpoint p-value, and the groups' joinpoints. Attribute
#'   `tests` holds the full common-joinpoint test results.
#' @examples
#' men <- dj_features_table(subset(brfss_bmi_sex, group == "men"))
#' women <- dj_features_table(subset(brfss_bmi_sex, group == "women"))
#' fm <- dj_fit(men, steps = 2011, nperm = 999, nboot = 199, seed = 1)
#' fw <- dj_fit(women, steps = 2011, nperm = 999, nboot = 199, seed = 1)
#' dj_compare_groups(fm, fw, labels = c("men", "women"), nperm = 499, nperm_common = 999, seed = 1)
#' @export
dj_compare_groups <- function(fit_a, fit_b, features = NULL, labels = c("A", "B"), kmax = 2,
                              nperm = 1999, nperm_common = 9999, nboot = 999, seed = NULL) {
  stopifnot(inherits(fit_a, "dj_fit"), inherits(fit_b, "dj_fit"), length(labels) == 2)
  sa <- fit_a$settings
  sb <- fit_b$settings
  if (sa$rho != sb$rho || sa$gap != sb$gap || !identical(sa$steps, sb$steps))
    stop("the two fits must use the same rho, gap and steps")
  std <- c("median", "upper", "lower")
  both <- intersect(names(fit_a$fits), names(fit_b$fits))
  feats <- if (is.null(features)) c(intersect(std, both), setdiff(both, std)) else features
  if (!all(feats %in% names(fit_a$fits)) || !all(feats %in% names(fit_b$fits)))
    stop("features must be fitted in both groups")
  if (!is.null(seed)) set.seed(seed)
  rows <- list()
  tests <- list()
  for (f in feats) {
    a <- fit_a$fits[[f]]
    b <- fit_b$fits[[f]]
    if (!identical(a$period, b$period)) stop("the two groups must cover the same periods")
    t <- a$period
    d <- a$estimate - b$estimate
    sd <- sqrt(a$se^2 + b$se^2)
    e0 <- .dj_engine(t, sd, kmax = 0, gap = sa$gap, rho = sa$rho, steps = a$steps)
    trend <- .inference(e0, d, numeric(0), list(range(t)), nboot = nboot)$rows[1, ]
    par_p <- .parallel_p(t, d, sd, a$steps, kmax, sa$gap, sa$rho, nperm)
    ct <- if (length(a$knots) && length(b$knots)) {
      dj_common_test(fit_a, f, f, fit2 = fit_b, labels = paste(labels, f), nperm = nperm_common)
    } else NULL
    tests[[f]] <- ct
    kn <- function(v) if (length(v)) paste(.lab(v), collapse = ", ") else "none"
    rows[[f]] <- data.frame(feature = f, gap_trend = trend$estimate,
                            param_lower = trend$param_lower, param_upper = trend$param_upper,
                            boot_lower = trend$boot_lower, boot_upper = trend$boot_upper,
                            parallel_p = par_p, common_p = if (is.null(ct)) NA_real_ else ct$p_value,
                            joinpoints_a = kn(a$knots), joinpoints_b = kn(b$knots),
                            stringsAsFactors = FALSE)
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  structure(out, class = c("dj_groups", "data.frame"), labels = labels, tests = tests,
            settings = list(rho = sa$rho, steps = sa$steps, kmax = kmax, nperm = nperm,
                            nperm_common = nperm_common))
}

# Permutation test of a constant difference (intercept and steps only) against a joinpoint model
# with 0 to kmax joinpoints for the difference, after whitening at rho.
.parallel_p <- function(t, d, se, steps, kmax, gap, rho, nperm) {
  eng <- .dj_engine(t, se, kmax = kmax, gap = gap, rho = rho, steps = steps)
  X0 <- eng$P %*% (.dj_design(t, numeric(0), eng$steps)[, -2, drop = FALSE] * eng$sw)
  Q0 <- qr.Q(qr(X0))
  sse0 <- function(Y) rowSums((Y - (Y %*% Q0) %*% t(Q0))^2)
  sse1 <- function(Y) do.call(pmin, lapply(0:eng$kmax, function(k) .rowmin(.sse_many(eng, Y, k))))
  yt <- matrix(.tr(eng, d), 1)
  stat <- (sse0(yt) - sse1(yt)) / sse1(yt)
  e0 <- as.vector(yt - (yt %*% Q0) %*% t(Q0))
  fit0 <- as.vector(yt) - e0
  idx <- .perm_index(eng$n, nperm)
  Yp <- matrix(fit0, nperm, eng$n, byrow = TRUE) + matrix(e0[idx], nperm, eng$n)
  (sum((sse0(Yp) - sse1(Yp)) / sse1(Yp) >= stat) + 1) / (nperm + 1)
}

#' @export
print.dj_groups <- function(x, digits = 3, ...) {
  lab <- attr(x, "labels")
  s <- attr(x, "settings")
  cat(sprintf("Comparison of %s and %s (difference %s - %s; rho = %g)\n\n", lab[1], lab[2], lab[1], lab[2],
              s$rho))
  fmt <- function(v) formatC(v, format = "f", digits = digits, flag = "+")
  tab <- data.frame(feature = x$feature,
                    `gap trend` = fmt(x$gap_trend),
                    `95% CI` = paste0("(", fmt(x$boot_lower), ", ", fmt(x$boot_upper), ")"),
                    `parallel p` = format.pval(x$parallel_p, digits = 2),
                    a = x$joinpoints_a, b = x$joinpoints_b,
                    `common p` = ifelse(is.na(x$common_p), "-", format.pval(x$common_p, digits = 2)),
                    check.names = FALSE)
  names(tab)[5:6] <- lab
  print(tab, row.names = FALSE, right = FALSE)
  cat(sprintf("\nGap trend: difference in growth rates, %% per period (positive: faster in %s).\n", lab[1]))
  cat(sprintf("%s, %s: each group's selected joinpoints. Parallel p: test of a constant difference.\n",
              lab[1], lab[2]))
  cat("Common p: common-joinpoint test of a shared joinpoint (not computed when a group has none).\n")
  invisible(x)
}
