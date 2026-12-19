test_that("plot.dj_fit draws the requested features and returns the fit invisibly", {
  fit <- dj_fit(dj_features_table(brfss_bmi), steps = 2011, nperm = 99, nboot = 99, seed = 1)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_invisible(plot(fit))
  expect_identical(plot(fit), fit)
  expect_silent(plot(fit, features = "median", band = FALSE, bars = FALSE, legend = NULL))
  expect_silent(plot(fit, exp_median = FALSE, legend = "topleft"))
  expect_error(plot(fit, features = "mean"), "unknown feature")
  expect_error(plot(fit, main = "one title"), "one entry per feature")
})

test_that("the trend band uses the fitted model's covariance", {
  fit <- dj_fit(dj_features_table(brfss_bmi), features = "median", steps = 2011, nperm = 99,
                nboot = 99, seed = 1)
  f <- fit$fits$median
  X <- .dj_design(f$period, f$knots, f$steps)
  expect_equal(f$fitted, as.vector(X %*% f$beta))
  expect_equal(dim(f$vcov), c(ncol(X), ncol(X)))
  expect_true(all(rowSums((X %*% f$vcov) * X) > 0))
})
