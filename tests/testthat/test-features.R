des <- survey::svydesign(ids = ~psu, strata = ~stratum, weights = ~weight, data = survey_sim, nest = TRUE)

test_that("features are log weighted percentiles and their ratios", {
  ft <- dj_features(des, ~y, ~year)
  for (yr in c(2005, 2015, 2024)) {
    d <- survey_sim[survey_sim$year == yr, ]
    o <- order(d$y)
    cw <- cumsum(d$weight[o]) / sum(d$weight)
    q <- function(u) d$y[o][which(cw >= u)[1]]
    est <- function(f) ft$estimate[ft$period == yr & ft$feature == f]
    expect_equal(est("median"), log(q(0.5)))
    expect_equal(est("upper"), log(q(0.9) / q(0.5)))
    expect_equal(est("lower"), log(q(0.5) / q(0.1)))
  }
  expect_equal(attr(ft, "n")[["2010"]], sum(survey_sim$year == 2010))
})

test_that("the fast design variance equals survey::svytotal on a period's domain", {
  d <- subset(des, year == 2015)
  set.seed(1)
  X <- matrix(rnorm(nrow(d$variables) * 3), ncol = 3)
  dd <- d
  for (j in 1:3) dd$variables[[paste0("x", j)]] <- X[, j]
  expect_equal(.design_var(d, X), unclass(stats::vcov(survey::svytotal(~x1 + x2 + x3, dd))),
               tolerance = 1e-10, ignore_attr = TRUE)
})

test_that("a data frame gives the same features as a design of independent records", {
  d <- survey_sim[survey_sim$year == 2010, ]
  a <- dj_features(d, ~y, ~year, weights = ~weight)
  b <- dj_features(survey::svydesign(ids = ~1, weights = ~weight, data = d), ~y, ~year)
  expect_equal(a$estimate, b$estimate)
  expect_equal(a$se, b$se, tolerance = 1e-10)
})

test_that("standardisation sets every period's cell shares to the standard", {
  vars <- survey_sim
  w <- .standardise_weights(dj_standard(~agegrp, reference = 2005), vars, vars$year, vars$weight,
                            rep(TRUE, nrow(vars)))
  ref <- tapply(vars$weight[vars$year == 2005], vars$agegrp[vars$year == 2005], sum)
  ref <- ref / sum(ref)
  for (yr in c(2010, 2024)) {
    s <- tapply(w[vars$year == yr], vars$agegrp[vars$year == yr], sum)
    expect_equal(as.vector(s / sum(s)), as.vector(ref))
  }
  shares <- c(`18-44` = 0.5, `45-64` = 0.3, `65+` = 0.2)
  w2 <- .standardise_weights(dj_standard(~agegrp, reference = shares), vars, vars$year, vars$weight,
                             rep(TRUE, nrow(vars)))
  s <- tapply(w2[vars$year == 2015], vars$agegrp[vars$year == 2015], sum)
  expect_equal(as.vector(s / sum(s)), as.vector(shares))
  expect_s3_class(dj_features(des, ~y, ~year, standardise = dj_standard(~agegrp, reference = 2005)),
                  "dj_features")
})

test_that("dj_features checks its inputs", {
  expect_error(dj_features(des, ~y, ~year, probs = c(lower = 0.1, upper = 0.9)), "median")
  expect_error(dj_features(list(), ~y, ~year), "survey design or a data frame")
  bad <- survey_sim[survey_sim$year == 2010, ]
  bad$y[1] <- -1
  expect_error(dj_features(bad, ~y, ~year), "positive")
})
