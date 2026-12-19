#' Fit a joinpoint model to each distributional feature
#'
#' Each feature gets its own log-linear joinpoint model, fitted by weighted least squares with
#' weights 1/SE^2 and a dispersion factor. The number of joinpoints is chosen by the sequential
#' permutation tests of the Joinpoint software (Kim et al. 2000), assuming independent periods.
#' Annual percent changes (APCs), average annual percent changes (AAPCs) and joinpoint years are
#' then reported with parametric and bootstrap intervals.
#'
#' By default the intervals allow for serially correlated year effects: the model is whitened
#' with a Prais-Winsten transform at `rho = 0.45`, an upper bound for the year-to-year
#' autocorrelation. In simulation this kept interval coverage and test sizes at their nominal
#' levels for any autocorrelation up to the bound, at the cost of wider intervals when the true
#' autocorrelation is smaller (Anafo and Odoi). Set `rho = 0` for the independence analysis of
#' the Joinpoint software.
#'
#' @param x A `dj_features` object from [dj_features()] or [dj_features_table()].
#' @param features Which features to fit (default: all).
#' @param kmax Largest number of joinpoints considered.
#' @param gap Minimum number of periods between joinpoints and from the series' ends.
#' @param steps Periods at which a known artefact (e.g. a change in survey weighting) shifts the
#'   series; each enters the model as a fixed step and is excluded from APCs and AAPCs. A
#'   joinpoint one period before a step cannot be distinguished from one at the step (the two
#'   give the same fitted values), so that period is not a candidate.
#' @param rho Autocorrelation used for inference (Prais-Winsten); 0 assumes independence.
#' @param ranges List of `c(start, end)` intervals for AAPCs. Default: the whole series and its
#'   last ten periods.
#' @param nperm Permutations per selection test. The default, 4,999, keeps the Monte Carlo error of
#'   a p-value near the significance level small (about 0.002); the paper used 499. A selection
#'   test whose p-value lies very close to its level can still be decided differently with another
#'   `seed`, so check the seed-sensitivity of any decision that matters.
#' @param nboot Bootstrap replicates for intervals.
#' @param alpha Significance level for selection and 1 - coverage of intervals.
#' @param seed Optional random seed, for reproducible permutations and bootstrap draws.
#' @return An object of class `dj_fit`.
#' @references Kim HJ, Fay MP, Feuer EJ, Midthune DN (2000). Permutation tests for joinpoint
#'   regression with applications to cancer rates. Statistics in Medicine 19:335-351.
#'
#'   Clegg LX, Hankey BF, Tiwari R, Feuer EJ, Edwards BK (2009). Estimating average annual per
#'   cent change in trend analysis. Statistics in Medicine 28:3670-3682.
#' @examples
#' ft <- dj_features_table(brfss_bmi)
#' fit <- dj_fit(ft, steps = 2011, nperm = 199, nboot = 199, seed = 1)
#' summary(fit)
#' @export
dj_fit <- function(x, features = NULL, kmax = 3, gap = 3, steps = NULL, rho = 0.45,
                   ranges = NULL, nperm = 4999, nboot = 999, alpha = 0.05, seed = NULL) {
  stopifnot(inherits(x, "dj_features"), rho >= 0, rho < 1)
  if (!is.null(seed)) set.seed(seed)
  feats <- if (is.null(features)) unique(x$feature) else features
  if (!all(feats %in% x$feature)) stop("unknown feature: ", paste(setdiff(feats, x$feature), collapse = ", "))
  per <- sort(unique(x$period))
  if (is.null(ranges)) ranges <- list(range(per), c(max(per) - min(9, length(per) - 1), max(per)))
  fits <- list()
  for (f in feats) {
    d <- x[x$feature == f, ]
    d <- d[order(d$period), ]
    eng0 <- .dj_engine(d$period, d$se, kmax = kmax, gap = gap, rho = 0, steps = steps)
    sel <- .select(eng0, d$estimate, nperm = nperm, alpha = alpha)
    eng <- if (rho == 0) eng0 else .dj_engine(d$period, d$se, kmax = kmax, gap = gap, rho = rho, steps = steps)
    inf <- .inference(eng, d$estimate, sel$knots, ranges, nboot = nboot, alpha = alpha)
    X <- .dj_design(d$period, sel$knots, eng$steps)
    fits[[f]] <- list(feature = f, period = d$period, estimate = d$estimate, se = d$se,
                      knots = sel$knots, phi = sel$phi, steps = eng$steps, rho = rho,
                      apc = inf$rows, knot_ci = inf$knots, beta = inf$beta, vcov = inf$vcov,
                      df = inf$df, fitted = as.vector(X %*% inf$beta))
  }
  structure(list(fits = fits, features = x,
                 settings = list(kmax = kmax, gap = gap, steps = steps, rho = rho, ranges = ranges,
                                 nperm = nperm, nboot = nboot, alpha = alpha)),
            class = "dj_fit")
}

#' @export
print.dj_fit <- function(x, ...) {
  s <- x$settings
  cat(sprintf("Distributional joinpoint fit: %d features; rho = %g; kmax = %d\n",
              length(x$fits), s$rho, s$kmax))
  for (f in x$fits) {
    kn <- if (length(f$knots)) paste(.lab(f$knots), collapse = ", ") else "none"
    cat(sprintf("  %-10s joinpoints: %s\n", f$feature, kn))
  }
  invisible(x)
}

#' Summarise a distributional joinpoint fit
#'
#' @param object A `dj_fit` object.
#' @param digits Number of decimals for percent changes.
#' @param ... Unused.
#' @return Invisibly, the table from [dj_table()]; printed in the layout of the Joinpoint
#'   software: joinpoints with intervals, then APC by segment and AAPCs with intervals.
#' @export
summary.dj_fit <- function(object, digits = 3, ...) {
  s <- object$settings
  cat(sprintf("Distributional joinpoint regression (intervals allow for AR(1) year effects with rho = %g)\n\n",
              s$rho))
  for (f in object$fits) {
    kn <- if (nrow(f$knot_ci)) paste(sprintf("%s (%s-%s)", .lab(f$knot_ci$joinpoint), .lab(f$knot_ci$lower),
                                             .lab(f$knot_ci$upper)), collapse = ", ") else "none"
    cat(sprintf("%s  [joinpoints: %s; dispersion %.2f]\n", f$feature, kn, f$phi))
    r <- f$apc
    fmt <- function(v) formatC(v, format = "f", digits = digits, flag = "+")
    tab <- data.frame(period = r$term, estimate = fmt(r$estimate),
                      `95% CI` = paste0("(", fmt(r$boot_lower), ", ", fmt(r$boot_upper), ")"),
                      check.names = FALSE)
    print(tab, row.names = FALSE, right = FALSE)
    cat("\n")
  }
  invisible(dj_table(object))
}

#' Results of a distributional joinpoint fit as one data frame
#'
#' @param x A `dj_fit` object.
#' @return A data frame with one row per feature and segment or AAPC range: estimate (percent
#'   per period), parametric and bootstrap 95% intervals and p-value, plus the joinpoints.
#'   Suitable for `write.csv()`.
#' @export
dj_table <- function(x) {
  stopifnot(inherits(x, "dj_fit"))
  do.call(rbind, lapply(x$fits, function(f) {
    kn <- if (length(f$knots)) paste(.lab(f$knots), collapse = " ") else ""
    data.frame(feature = f$feature, f$apc, joinpoints = kn, dispersion = f$phi, rho = f$rho,
               stringsAsFactors = FALSE, row.names = NULL)
  }))
}
