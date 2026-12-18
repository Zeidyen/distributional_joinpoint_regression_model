# The engine must reproduce the paper's Python engine (inst/validation/reference.json):
# minimum residual sums of squares and best joinpoint sets for k = 0..3, and APC/AAPC estimates,
# parametric intervals and dispersion at the paper's joinpoints, with and without whitening.
ref_file <- system.file("validation", "reference.json", package = "djoinpoint")

test_that("grid search and parametric inference match the Python engine", {
  skip_if_not_installed("jsonlite")
  skip_if(ref_file == "")
  ref <- jsonlite::fromJSON(ref_file, simplifyVector = FALSE)
  for (s in ref) {
    t <- unlist(s$period); y <- unlist(s$y); se <- unlist(s$se)
    steps <- if (is.null(s$step)) NULL else s$step
    ranges <- lapply(s$ranges, unlist)
    for (rho in names(s$rho)) {
      r <- s$rho[[rho]]
      eng <- djoinpoint:::.dj_engine(t, se, kmax = 3, rho = as.numeric(rho), steps = steps)
      for (k in 0:3) {
        b <- djoinpoint:::.best(eng, y, k)
        rb <- r$best[[as.character(k)]]
        expect_equal(b$sse, rb$sse, tolerance = 1e-8, label = paste(s$name, rho, "sse k", k))
        # the Python grid also allows the period before a step, which ties with the step itself
        pk <- as.numeric(unlist(rb$knots))
        if (!is.null(steps)) pk[pk %in% (steps - 1)] <- pk[pk %in% (steps - 1)] + 1
        expect_equal(as.numeric(b$knots), pk, label = paste(s$name, rho, "knots k", k))
      }
      inf <- djoinpoint:::.inference(eng, y, as.numeric(unlist(s$knots)), ranges, nboot = 2)
      rows <- r$rows
      expect_equal(nrow(inf$rows), length(rows))
      expect_equal(inf$rows$estimate, vapply(rows, `[[`, 0, "est"), tolerance = 1e-8, label = paste(s$name, rho, "APC"))
      expect_equal(inf$rows$param_lower, vapply(rows, `[[`, 0, "lo"), tolerance = 1e-8, label = paste(s$name, rho, "lower"))
      expect_equal(inf$rows$param_upper, vapply(rows, `[[`, 0, "hi"), tolerance = 1e-8, label = paste(s$name, rho, "upper"))
      expect_equal(inf$phi, r$phi, tolerance = 1e-8, label = paste(s$name, rho, "phi"))
      expect_equal(inf$df, r$df)
    }
  }
})
