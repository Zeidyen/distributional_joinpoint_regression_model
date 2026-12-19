# dj_common_test() and dj_compare_groups() must reproduce the paper's Python engine
# (inst/validation/reference_common.json): the common-joinpoint statistic and the separate and
# restricted joinpoint sets for every test in the paper's applications, and the gap trends with
# their parametric intervals.  The permutation p-values are compared, within Monte Carlo error, by
# inst/validation/validate_common.R.
ref_file <- system.file("validation", "reference_common.json", package = "djoinpoint")

# the Python grid also allows the period before a step, which ties with the step itself
to_step <- function(k, step) {
  k <- as.numeric(unlist(k))
  if (!is.null(step)) k[k == step - 1] <- step
  k
}

test_that("common-joinpoint statistic and fits match the Python engine", {
  skip_if_not_installed("jsonlite")
  skip_if(ref_file == "")
  ref <- jsonlite::fromJSON(ref_file, simplifyVector = FALSE)
  for (s in ref$common) {
    t <- unlist(s$period)
    step <- if (is.null(s$step)) NULL else s$step
    for (rho in names(s$rho)) {
      r <- s$rho[[rho]]
      e1 <- .dj_engine(t, unlist(s$se1), kmax = s$k1, rho = as.numeric(rho), steps = step)
      e2 <- .dj_engine(t, unlist(s$se2), kmax = s$k2, rho = as.numeric(rho), steps = step)
      res <- .common_core(e1, unlist(s$y1), s$k1, e2, unlist(s$y2), s$k2, nperm = 1)
      lab <- paste(s$tag, "rho", rho)
      expect_equal(res$statistic, r$C, tolerance = 1e-8, label = paste(lab, "C"))
      expect_equal(as.numeric(res$separate[[1]]), to_step(r$separate[[1]], step), label = paste(lab, "separate 1"))
      expect_equal(as.numeric(res$separate[[2]]), to_step(r$separate[[2]], step), label = paste(lab, "separate 2"))
      expect_equal(as.numeric(res$restricted$sets[[1]]), to_step(r$restricted[[1]], step), label = paste(lab, "restricted 1"))
      expect_equal(as.numeric(res$restricted$sets[[2]]), to_step(r$restricted[[2]], step), label = paste(lab, "restricted 2"))
    }
  }
})

test_that("gap trends and intervals match the Python engine", {
  skip_if_not_installed("jsonlite")
  skip_if(ref_file == "")
  ref <- jsonlite::fromJSON(ref_file, simplifyVector = FALSE)
  for (g in ref$gaps) {
    t <- unlist(g$period)
    d <- unlist(g$ya) - unlist(g$yb)
    sd <- sqrt(unlist(g$sa)^2 + unlist(g$sb)^2)
    e0 <- .dj_engine(t, sd, kmax = 0, rho = g$rho, steps = g$step)
    row <- .inference(e0, d, numeric(0), list(range(t)), nboot = 2)$rows[1, ]
    lab <- paste(g$pair, g$feature)
    expect_equal(row$estimate, g$trend, tolerance = 1e-8, label = paste(lab, "trend"))
    expect_equal(row$param_lower, g$lo, tolerance = 1e-8, label = paste(lab, "lower"))
    expect_equal(row$param_upper, g$hi, tolerance = 1e-8, label = paste(lab, "upper"))
  }
})

test_that("dj_common_test and dj_compare_groups check their inputs", {
  fit <- dj_fit(dj_features_table(brfss_bmi), steps = 2011, nperm = 99, nboot = 9, seed = 1)
  expect_error(dj_common_test(fit, "median", "mean"), "unknown feature")
  expect_error(dj_common_test(fit, "median", "lower", nperm = 9), "none was selected for lower")
  ct <- dj_common_test(fit, "median", "upper", nperm = 99, seed = 1)
  expect_s3_class(ct, "dj_test")
  expect_true(ct$p_value > 0 && ct$p_value <= 1)
  expect_output(print(ct), "Common-joinpoint test")
  bw <- dj_fit(dj_features_table(birthweight_us), nperm = 99, nboot = 9, seed = 1)
  expect_error(dj_common_test(fit, "median", "median", fit2 = bw), "same periods")
  expect_error(dj_compare_groups(fit, bw), "same rho, gap and steps")
})
