#' Plot a distributional joinpoint fit
#'
#' One panel per feature, as in the figures of Anafo and Odoi: each period's estimate with its 95%
#' sampling interval (estimate plus or minus 1.96 standard errors), the fitted joinpoint model, a
#' pointwise 95% band for the fitted trend, and dotted lines at the joinpoints labelled with their
#' years. The band is conditional on the joinpoints and uses the same error model as the
#' parametric intervals of [dj_fit()], including the autocorrelation `rho`. Fixed steps are marked
#' by dashed lines, and the fitted line is broken at each of them.
#'
#' @param x A `dj_fit` object.
#' @param features Features to plot (default: all, with the median, upper and lower tails first).
#' @param exp_median If `TRUE`, the feature named `median` is shown as the median itself rather
#'   than as its logarithm. The other features stay on the log scale.
#' @param band,bars Draw the band for the fitted trend, and the sampling intervals?
#' @param col Colour of the points, lines and band.
#' @param main Panel titles, one per feature (default: a description of each feature).
#' @param xlab Label for the x axis.
#' @param ylab Labels for the y axes, one per feature.
#' @param legend Position of the legend in the first panel, as for [graphics::legend()]. `NA`
#'   chooses a lower corner away from the trend; `NULL` omits the legend.
#' @param ... Further graphical parameters for [graphics::plot.default()].
#' @return `x`, invisibly.
#' @examples
#' fit <- dj_fit(dj_features_table(brfss_bmi), steps = 2011, seed = 1)
#' plot(fit, xlab = "Survey year")
#' plot(fit, features = "median", main = "Median BMI, US adults")
#' @export
plot.dj_fit <- function(x, features = NULL, exp_median = TRUE, band = TRUE, bars = TRUE,
                        col = "#1f77b4", main = NULL, xlab = "Period", ylab = NULL, legend = NA,
                        ...) {
  std <- c("median", "upper", "lower")
  feats <- if (is.null(features)) c(intersect(std, names(x$fits)), setdiff(names(x$fits), std)) else features
  if (!all(feats %in% names(x$fits)))
    stop("unknown feature: ", paste(setdiff(feats, names(x$fits)), collapse = ", "))
  probs <- attr(x$features, "probs")
  if (is.null(main)) main <- vapply(feats, .panel_title, "", probs = probs)
  if (is.null(ylab)) ylab <- vapply(feats, .panel_ylab, "", exp_median = exp_median)
  if (length(main) != length(feats) || length(ylab) != length(feats))
    stop("main and ylab need one entry per feature")
  op <- graphics::par(mfrow = c(length(feats), 1), mar = c(2.5, 4.5, 2.5, 1), oma = c(3, 0, 0, 0))
  on.exit(graphics::par(op))
  fill <- grDevices::adjustcolor(col, alpha.f = 0.18)
  z <- stats::qnorm(0.975)
  for (i in seq_along(feats)) {
    f <- x$fits[[feats[i]]]
    tf <- if (exp_median && f$feature == "median") exp else identity
    t <- f$period
    X <- .dj_design(t, f$knots, f$steps)
    half <- stats::qt(0.975, f$df) * sqrt(rowSums((X %*% f$vcov) * X))
    lo <- f$estimate - z * f$se
    hi <- f$estimate + z * f$se
    ylim <- range(tf(c(f$estimate, f$fitted, if (bars) c(lo, hi), if (band) c(f$fitted - half, f$fitted + half))))
    graphics::plot(t, tf(f$estimate), type = "n", ylim = ylim, xlab = "", ylab = ylab[i],
                   main = main[i], ...)
    piece <- findInterval(t, f$steps)                     # the fitted line jumps at each step
    for (s in unique(piece)) {
      m <- piece == s
      if (band) graphics::polygon(c(t[m], rev(t[m])), tf(c(f$fitted[m] - half[m], rev(f$fitted[m] + half[m]))),
                                  col = fill, border = NA)
      graphics::lines(t[m], tf(f$fitted[m]), col = col, lwd = 1.5)
    }
    if (bars) graphics::segments(t, tf(lo), t, tf(hi), col = col, lwd = 0.8)
    graphics::points(t, tf(f$estimate), pch = 19, cex = 0.6, col = col)
    if (length(f$steps)) graphics::abline(v = f$steps - 0.5, lty = 2, col = "grey40")
    if (length(f$knots)) {
      graphics::abline(v = f$knots, lty = 3, col = col)
      graphics::text(f$knots, graphics::par("usr")[4], .lab(f$knots), adj = c(-0.15, 1.4), cex = 0.75,
                     col = col)
    }
    if (i == 1 && !is.null(legend)) {
      pos <- if (is.na(legend)) {
        if (utils::tail(f$fitted, 1) >= f$fitted[1]) "bottomright" else "bottomleft"
      } else legend
      lab <- c(if (bars) "estimate with 95% sampling interval" else "estimate", "fitted joinpoint model",
               if (band) "95% band for the fitted trend")
      graphics::legend(pos, legend = lab, bty = "n", cex = 0.8,
                       col = c(col, col, if (band) fill), pch = c(19, NA, if (band) 15),
                       pt.cex = c(0.6, NA, if (band) 2), lty = c(NA, 1, if (band) NA),
                       lwd = c(NA, 1.5, if (band) NA))
    }
  }
  steps <- x$fits[[feats[1]]]$steps
  note <- paste0("dotted lines: joinpoints", if (length(steps)) "; dashed lines: fixed steps")
  graphics::mtext(paste0(xlab, "   (", note, ")"), side = 1, outer = TRUE, line = 1, cex = 0.8)
  invisible(x)
}

.panel_title <- function(feature, probs) {
  pct <- function(nm) if (!is.null(probs) && nm %in% names(probs)) sprintf("p%g", 100 * probs[[nm]]) else
    paste(nm, "percentile")
  switch(feature,
         median = "Level: median",
         upper = sprintf("Upper tail: log(%s / median)", pct("upper")),
         lower = sprintf("Lower tail: log(median / %s)", pct("lower")),
         feature)
}

.panel_ylab <- function(feature, exp_median) {
  switch(feature,
         median = if (exp_median) "median" else "log median",
         upper = , lower = "log ratio",
         "estimate")
}
