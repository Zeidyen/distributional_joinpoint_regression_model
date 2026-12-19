#' Common-joinpoint test
#'
#' Tests whether two series changed trend in the same period: \eqn{H_0}: at least one joinpoint of
#' the first series falls in the same period as one of the second, all other joinpoints and all
#' slopes being free. Each series keeps the number of joinpoints selected for it by [dj_fit()], so a
#' feature with several turning points is not forced into one. The two series can be two features
#' of the same distribution (e.g. the median and the upper tail) or the same feature in two groups
#' (pass the second group's fit as `fit2`).
#'
#' The statistic \eqn{C} is the proportional increase in the scaled residual sum of squares from
#' forcing the two series to share at least one joinpoint: the best joint fit with a shared
#' joinpoint against the best separate fits, each series' residual sum of squares divided by its
#' dispersion. Its null distribution comes from permuting the residuals of the restricted fit, with
#' the same permutation for both series so that their within-period correlation is kept. With
#' `rho > 0` everything is done after Prais-Winsten whitening, as in [dj_fit()].
#'
#' The test conditions on the numbers of joinpoints selected for the two series and does not carry
#' the uncertainty of that choice. Only a rejection is informative: because the tail features are
#' ratios to the median, a joinpoint in the median alone produces one in the same period in a tail
#' ratio, so a non-rejection is not evidence that the two series turned together. The test is not
#' defined when either series has no selected joinpoint.
#'
#' @param fit A `dj_fit` object.
#' @param feature1,feature2 The two features. `feature2` is taken from `fit2` when that is given.
#' @param fit2 Optional second `dj_fit`, for comparing a feature between two groups. Both fits must
#'   cover the same periods, with the same steps and minimum gap.
#' @param labels Names for the two series in the output.
#' @param rho Autocorrelation used for whitening (default: the value used in `fit`).
#' @param nperm Number of permutations.
#' @param seed Optional random seed.
#' @return An object of class `dj_test` with the statistic, the p-value, the numbers of joinpoints,
#'   the separate best joinpoints of each series and the restricted (shared) fit.
#' @references Kim D, Oka T, Estrada F, Perron P (2020). Inference related to common breaks in a
#'   multivariate system with joined segmented trends with applications to global and hemispheric
#'   temperatures. Journal of Econometrics 214:130-152.
#' @seealso [dj_compare_groups()] for comparing two groups.
#' @examples
#' fit <- dj_fit(dj_features_table(brfss_bmi), steps = 2011, nperm = 999, seed = 1)
#' dj_common_test(fit, "median", "upper", nperm = 999, seed = 1)
#' @export
dj_common_test <- function(fit, feature1, feature2, fit2 = NULL, labels = c(feature1, feature2),
                           rho = fit$settings$rho, nperm = 9999, seed = NULL) {
  fit2 <- if (is.null(fit2)) fit else fit2
  stopifnot(inherits(fit, "dj_fit"), inherits(fit2, "dj_fit"), length(labels) == 2, rho >= 0, rho < 1)
  a <- fit$fits[[feature1]]
  b <- fit2$fits[[feature2]]
  if (is.null(a)) stop("unknown feature: ", feature1)
  if (is.null(b)) stop("unknown feature: ", feature2)
  if (!identical(a$period, b$period)) stop("the two series must cover the same periods")
  if (!identical(a$steps, b$steps) || fit$settings$gap != fit2$settings$gap)
    stop("the two fits must use the same steps and minimum gap")
  k <- c(length(a$knots), length(b$knots))
  if (any(k == 0))
    stop("the test needs at least one selected joinpoint in each series; none was selected for ",
         paste(labels[k == 0], collapse = " and "))
  if (!is.null(seed)) set.seed(seed)
  gap <- fit$settings$gap
  e1 <- .dj_engine(a$period, a$se, kmax = k[1], gap = gap, rho = rho, steps = a$steps)
  e2 <- .dj_engine(b$period, b$se, kmax = k[2], gap = gap, rho = rho, steps = b$steps)
  res <- .common_core(e1, a$estimate, k[1], e2, b$estimate, k[2], nperm)
  structure(c(list(labels = labels, k = k, rho = rho, nperm = nperm), res), class = "dj_test")
}

# For each candidate period, the indices of the k-joinpoint sets that contain it.
.membership <- function(eng, k) {
  ix <- eng$idx[[k + 1]]
  lapply(seq_along(eng$cands), function(j) which(rowSums(ix == j) > 0))
}

.rowmin <- function(M) M[cbind(seq_len(nrow(M)), max.col(-M, ties.method = "first"))]

# The common-joinpoint statistic and its permutation p-value (port of coincidence_multi_p in the
# paper's jp_engine.py).  Permutations are processed in chunks to bound memory.
.common_core <- function(e1, y1, k1, e2, y2, k2, nperm, block = 1) {
  s1 <- .sse(e1, y1, k1)
  s2 <- .sse(e2, y2, k2)
  ph1 <- min(s1) / (e1$n - e1$npar0 - 2 * k1)
  ph2 <- min(s2) / (e2$n - e2$npar0 - 2 * k2)
  m1 <- .membership(e1, k1)
  m2 <- .membership(e2, k2)
  ok <- which(lengths(m1) > 0 & lengths(m2) > 0)
  stat <- function(A, B) {
    sep <- .rowmin(A) / ph1 + .rowmin(B) / ph2
    com <- do.call(pmin, lapply(ok, function(j) .rowmin(A[, m1[[j]], drop = FALSE]) / ph1 +
                                  .rowmin(B[, m2[[j]], drop = FALSE]) / ph2))
    (com - sep) / sep
  }
  obs <- stat(matrix(s1, 1), matrix(s2, 1))
  # restricted fit: the shared period with the smallest joint cost (the earliest if tied)
  cost <- vapply(ok, function(j) min(s1[m1[[j]]]) / ph1 + min(s2[m2[[j]]]) / ph2, 0)
  j <- ok[which.min(cost)]
  r1 <- e1$sets[[k1 + 1]][m1[[j]][which.min(s1[m1[[j]]])], ]
  r2 <- e2$sets[[k2 + 1]][m2[[j]][which.min(s2[m2[[j]]])], ]
  d1 <- .white_resid(e1, y1, r1)
  d2 <- .white_resid(e2, y2, r2)
  f1 <- .tr(e1, y1) - d1
  f2 <- .tr(e2, y2) - d2
  idx <- .perm_index(e1$n, nperm, block)
  size <- max(1, floor(2e6 / max(ncol(e1$Hr) * k1, ncol(e2$Hr) * k2, nrow(e1$sets[[k1 + 1]]),
                                 nrow(e2$sets[[k2 + 1]]))))
  sims <- numeric(nperm)
  for (a in seq(1, nperm, by = size)) {
    rows <- a:min(nperm, a + size - 1)
    ix <- idx[rows, , drop = FALSE]
    Y1 <- matrix(f1, length(rows), e1$n, byrow = TRUE) + matrix(d1[ix], length(rows), e1$n)
    Y2 <- matrix(f2, length(rows), e2$n, byrow = TRUE) + matrix(d2[ix], length(rows), e2$n)
    sims[rows] <- stat(.sse_many(e1, Y1, k1), .sse_many(e2, Y2, k2))
  }
  list(statistic = obs, p_value = (sum(sims >= obs) + 1) / (nperm + 1),
       separate = list(e1$sets[[k1 + 1]][which.min(s1), ], e2$sets[[k2 + 1]][which.min(s2), ]),
       restricted = list(shared = e1$cands[j], sets = list(r1, r2)))
}

#' @export
print.dj_test <- function(x, digits = 3, ...) {
  lab <- x$labels
  kn <- function(v) paste(.lab(v), collapse = ", ")
  cat(sprintf("Common-joinpoint test: %s vs %s (rho = %g, %s permutations)\n", lab[1], lab[2], x$rho,
              format(x$nperm, big.mark = ",")))
  cat(sprintf("  joinpoints as selected: %d and %d\n", x$k[1], x$k[2]))
  cat(sprintf("  separate fits:   %s: %s;  %s: %s\n", lab[1], kn(x$separate[[1]]), lab[2], kn(x$separate[[2]])))
  cat(sprintf("  restricted fit:  shared period %s;  %s: %s;  %s: %s\n", .lab(x$restricted$shared),
              lab[1], kn(x$restricted$sets[[1]]), lab[2], kn(x$restricted$sets[[2]])))
  cat(sprintf("  C = %s, p = %s\n", format(x$statistic, digits = digits), format.pval(x$p_value, digits = digits)))
  cat("  (a small p is evidence that the two series turned in different periods; a large p is not\n",
      "  evidence that they turned together)\n", sep = "")
  invisible(x)
}
