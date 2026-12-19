#' Distributional features from survey microdata or census records
#'
#' For each period, estimates the median and two outer percentiles of an outcome and returns
#' three features on the log scale: the log median (level), log(upper / median) (relative
#' upper-tail spread) and log(median / lower) (relative lower-tail spread), with design-based
#' standard errors and their within-period covariance.
#'
#' Percentiles are weighted empirical quantiles, \eqn{\hat Q(\lambda) = \inf\{y : \hat F(y) \ge
#' \lambda\}}. Their standard errors follow Woodruff (1952): each log percentile is linearised
#' through the weighted distribution function, with the derivative of the log quantile function
#' estimated by a difference quotient over \eqn{\pm\Delta}, \eqn{\Delta = \min\{1.96\,
#' \mathrm{SE}(\hat F), \lambda/2, (1-\lambda)/2\}}. The linearised values of all percentiles are
#' formed jointly, so the ratio features carry the covariance between their numerator and
#' denominator. For a survey design the covariance is computed by [survey::svytotal()] on the
#' period's domain, so strata, clusters, finite-population corrections and the treatment of
#' single-PSU strata follow the design object and `options("survey.lonely.psu")`. For a data
#' frame (a census, or a simple random sample) every record is treated as its own sampling unit.
#' Each period is a separate sample, so if stratum or cluster codes recur across periods they
#' should be made unique to their period (as in [survey_sim]).
#'
#' @param data A survey design from [survey::svydesign()] (linearisation designs), or a data frame
#'   for census or simple-random-sample data.
#' @param formula One-sided formula naming the outcome, e.g. `~bmi`. The outcome must be positive.
#' @param period One-sided formula naming the period variable (numeric), e.g. `~year`.
#' @param probs Named percentile levels: `median` is required; `lower` and/or `upper` give the
#'   tail features. Outer percentiles (e.g. 0.05 and 0.95, or 0.01 and 0.99) describe the tails
#'   better but need larger samples.
#' @param weights For a data frame: optional one-sided formula naming a weight variable.
#' @param standardise Optional [dj_standard()] specification for direct standardisation of the
#'   whole distribution.
#' @return A `dj_features` object (see [dj_features_table()]); attribute `cov` holds the
#'   within-period covariance matrix of the features for each period.
#' @references Woodruff RS (1952). Confidence intervals for medians and other position measures.
#'   Journal of the American Statistical Association 47:635-646.
#' @examples
#' library(survey)
#' des <- svydesign(ids = ~psu, strata = ~stratum, weights = ~weight, data = survey_sim,
#'                  nest = TRUE)
#' ft <- dj_features(des, ~y, ~year, probs = c(lower = 0.10, median = 0.50, upper = 0.90))
#' ft
#' @export
dj_features <- function(data, formula, period, probs = c(lower = 0.10, median = 0.50, upper = 0.90),
                        weights = NULL, standardise = NULL) {
  if (is.null(names(probs)) || !"median" %in% names(probs) ||
      !all(names(probs) %in% c("lower", "median", "upper")))
    stop("probs must be named, with 'median' and at least one of 'lower' and 'upper'")
  probs <- probs[intersect(c("lower", "median", "upper"), names(probs))]
  is_design <- inherits(data, "survey.design2")
  if (inherits(data, "survey.design") && !is_design)
    stop("please use a linearisation design from survey::svydesign()")
  if (!is_design && !is.data.frame(data)) stop("data must be a survey design or a data frame")
  vars <- if (is_design) data$variables else data
  y <- stats::model.frame(formula, vars, na.action = stats::na.pass)[[1]]
  per <- stats::model.frame(period, vars, na.action = stats::na.pass)[[1]]
  w <- if (is_design) stats::weights(data) else if (is.null(weights)) rep(1, length(y)) else
    stats::model.frame(weights, vars, na.action = stats::na.pass)[[1]]
  ok <- !is.na(y) & !is.na(per) & !is.na(w) & w > 0
  if (any(y[ok] <= 0)) stop("the outcome must be positive (features are on the log scale)")
  if (!is.null(standardise)) w <- .standardise_weights(standardise, vars, per, w, ok)
  periods <- sort(unique(per[ok]))
  L <- .contrast_matrix(names(probs))
  rows <- list(); covs <- list(); n <- integer(0)
  for (p in periods) {
    sel <- ok & per == p
    est <- .period_quantiles(y, w, sel, probs, if (is_design) data else NULL)
    z <- as.vector(L %*% est$q)
    V <- L %*% est$V %*% t(L)
    dimnames(V) <- list(rownames(L), rownames(L))
    rows[[length(rows) + 1]] <- data.frame(period = p, feature = rownames(L), estimate = z,
                                           se = sqrt(diag(V)), stringsAsFactors = FALSE)
    covs[[as.character(p)]] <- V
    n[as.character(p)] <- sum(sel)
  }
  out <- do.call(rbind, rows)
  out <- out[order(out$feature, out$period), ]
  rownames(out) <- NULL
  .new_features(out, probs = probs, cov = covs, source = if (is_design) "survey" else "data", n = n)
}

# Contrasts turning log percentiles (in the order lower, median, upper) into features.
.contrast_matrix <- function(nm) {
  m <- length(nm)
  L <- matrix(0, 0, m)
  rn <- character(0)
  j <- match("median", nm)
  e <- function(i) { v <- numeric(m); v[i] <- 1; v }
  L <- rbind(L, e(j)); rn <- c(rn, "median")
  if ("upper" %in% nm) { L <- rbind(L, e(match("upper", nm)) - e(j)); rn <- c(rn, "upper") }
  if ("lower" %in% nm) { L <- rbind(L, e(j) - e(match("lower", nm))); rn <- c(rn, "lower") }
  rownames(L) <- rn
  L
}

# Log percentiles of one period and their joint linearised covariance.
.period_quantiles <- function(y, w, sel, probs, design) {
  ys <- y[sel]; ws <- w[sel]; W <- sum(ws)
  o <- order(ys); yo <- ys[o]; cw <- cumsum(ws[o]) / W
  Q <- function(u) yo[min(findInterval(u, cw, left.open = TRUE) + 1, length(yo))]
  d <- NULL
  if (!is.null(design)) { d <- subset(design, sel); d$prob <- 1 / ws }
  var_of <- function(X) {
    if (is.null(d)) {                                          # each record its own sampling unit
      Zc <- sweep(X * ws, 2, colMeans(X * ws))
      return(crossprod(Zc) * nrow(X) / (nrow(X) - 1))
    }
    .design_var(d, X)
  }
  ind <- sapply(probs, function(u) (ys <= Q(u)) - u)
  seF <- sqrt(diag(as.matrix(var_of(ind / W))))
  qs <- numeric(length(probs)); infl <- matrix(0, length(ys), length(probs))
  for (i in seq_along(probs)) {
    u <- probs[[i]]
    dd <- min(1.96 * seF[i], u / 2, (1 - u) / 2)
    D <- (log(Q(u + dd)) - log(Q(u - dd))) / (2 * dd)
    qs[i] <- log(Q(u))
    infl[, i] <- -D * ind[, i] / W
  }
  list(q = qs, V = matrix(var_of(infl), length(probs), length(probs)))
}

# Design-based covariance of the totals of the columns of X over a (domain) design.  Fast path
# for with-replacement linearisation without finite-population correction: PSU totals of the
# weighted values, centred within strata, with the PSUs of each stratum that have no members
# in the domain counted as zero totals (as survey::svytotal does for subsets).  Other designs
# go to survey::svytotal().
.design_var <- function(d, X) {
  lonely <- getOption("survey.lonely.psu", "fail")
  if (!is.null(d$fpc$popsize) || !lonely %in% c("fail", "certainty", "remove")) {
    cn <- paste0(".dj", seq_len(ncol(X)))
    for (j in seq_len(ncol(X))) d$variables[[cn[j]]] <- X[, j]
    return(stats::vcov(survey::svytotal(stats::as.formula(paste("~", paste(cn, collapse = "+"))), d)))
  }
  keep <- is.finite(d$prob) & d$prob > 0
  Z <- X[keep, , drop = FALSE] / d$prob[keep]
  st <- if (isTRUE(d$has.strata)) as.character(d$strata[[1]])[keep] else rep("1", sum(keep))
  cl <- as.character(d$cluster[[1]])[keep]
  nh_row <- d$fpc$sampsize[keep, 1]
  key <- paste(st, cl, sep = "\r")
  tot <- rowsum(Z, key, reorder = FALSE)
  first <- !duplicated(key)
  st_psu <- st[first]; nh <- nh_row[first]
  V <- matrix(0, ncol(X), ncol(X))
  for (h in unique(st_psu)) {
    rows <- which(st_psu == h)
    n_h <- nh[rows[1]]
    if (n_h < 2) {
      if (lonely == "fail") stop("Stratum (", h, ") has only one PSU; see options('survey.lonely.psu')")
      next
    }
    Th <- tot[rows, , drop = FALSE]
    mean_h <- colSums(Th) / n_h
    Tc <- sweep(Th, 2, mean_h)
    V <- V + n_h / (n_h - 1) * (crossprod(Tc) + (n_h - length(rows)) * tcrossprod(mean_h))
  }
  V
}

#' Direct standardisation of a whole distribution
#'
#' Specifies a standard population for [dj_features()]. Within each period, the weights are
#' rescaled within cells (e.g. age group by sex) so that the weighted cell shares equal the
#' standard shares. Every percentile, and hence every feature, is then standardised consistently,
#' as joinpoint analyses of age-adjusted rates are.
#'
#' @param cells One-sided formula naming the cell variables, e.g. `~agegrp + sex`.
#' @param reference Either a period (the standard is that period's weighted cell shares) or a
#'   named numeric vector of shares whose names match the cells (levels joined by ":").
#' @return A specification to pass as `standardise` to [dj_features()].
#' @examples
#' library(survey)
#' des <- svydesign(ids = ~psu, strata = ~stratum, weights = ~weight, data = survey_sim, nest = TRUE)
#' ft <- dj_features(des, ~y, ~year, standardise = dj_standard(~agegrp, reference = 2005))
#' ft
#' @export
dj_standard <- function(cells, reference) {
  structure(list(cells = cells, reference = reference), class = "dj_standard")
}

.standardise_weights <- function(spec, vars, per, w, ok) {
  stopifnot(inherits(spec, "dj_standard"))
  cf <- stats::model.frame(spec$cells, vars, na.action = stats::na.pass)
  cell <- do.call(paste, c(lapply(cf, as.character), sep = ":"))
  cell[apply(is.na(cf), 1, any)] <- NA
  share <- function(sel) { s <- tapply(w[sel], cell[sel], sum); s / sum(s) }
  std <- if (is.numeric(spec$reference) && length(spec$reference) == 1 && is.null(names(spec$reference))) {
    if (!spec$reference %in% per[ok]) stop("reference period not in the data")
    share(ok & per == spec$reference & !is.na(cell))
  } else {
    r <- spec$reference / sum(spec$reference)
    if (is.null(names(r))) stop("reference shares must be named by cell")
    r
  }
  out <- w
  for (p in unique(per[ok])) {
    sel <- ok & per == p & !is.na(cell)
    sh <- share(sel)
    missing_cells <- setdiff(names(std), names(sh))
    if (length(missing_cells)) stop("period ", p, " has no observations in cells: ",
                                     paste(missing_cells, collapse = ", "))
    out[sel] <- w[sel] * (std[cell[sel]] / sh[cell[sel]])
    out[ok & per == p & is.na(cell)] <- 0                      # cases without a cell drop out
  }
  out
}
