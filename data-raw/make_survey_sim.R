# Builds the synthetic survey microdata `survey_sim`: 20 yearly samples (2005-2024), each with 6
# strata of 10 clusters (PSUs) of 40 respondents.  The outcome is a positive, right-skewed
# measurement resembling BMI, from a two-piece lognormal distribution:
#   log y = mu_t + age + sex + cluster effect + s * z,  z ~ N(0, 1),  s = s_lo (z < 0) or s_up,t (z > 0)
# so the median is exp(mu_t + ...), the lower tail depends on s_lo and the upper tail on s_up,t.
# Planted trends: the median grows 0.8% a year until 2014 and is flat after; the upper tail
# widens from 2012 (s_up grows by 0.005 a year); the lower tail is constant.  The population
# ages (65+ from 15% to 25%) and older people are oversampled, so weights matter and so does
# age standardisation.  Run from the package root: Rscript data-raw/make_survey_sim.R
set.seed(20261219)
years <- 2005:2024
H <- 6; C <- 10; m <- 40
ages <- c("18-44", "45-64", "65+")
age_eff <- c(0, 0.06, 0.03)
rows <- list()
for (yr in years) {
  pop <- c(0.55 - 0.10 * (yr - 2005) / 19, 0.30, 0.15 + 0.10 * (yr - 2005) / 19)   # population shares
  smp <- c(0.40, 0.33, 0.27)                                                          # sample shares
  mu <- log(25) + 0.008 * (yr - 2005) - 0.008 * max(yr - 2014, 0) + rnorm(1, 0, 0.002)
  s_up <- 0.17 + 0.005 * max(yr - 2012, 0)
  for (h in seq_len(H)) {
    base <- c(800, 1200, 1500, 2000, 2600, 3200)[h]
    for (c in seq_len(C)) {
      n <- m
      a <- sample(3, n, replace = TRUE, prob = smp)
      sex <- sample(c("men", "women"), n, replace = TRUE)
      z <- rnorm(n)
      logy <- mu + age_eff[a] + 0.01 * (sex == "men") + rnorm(1, 0, 0.02) + ifelse(z < 0, 0.13, s_up) * z
      w <- base * (pop[a] / smp[a]) * exp(rnorm(n, 0, 0.25))
      rows[[length(rows) + 1]] <- data.frame(year = yr, stratum = sprintf("%d-%d", yr, h), psu = c,
                                             weight = round(w, 1), sex = sex,
                                             agegrp = factor(ages[a], levels = ages),
                                             y = round(exp(logy), 1), stringsAsFactors = FALSE)
    }
  }
}
survey_sim <- do.call(rbind, rows)
rownames(survey_sim) <- NULL
save(survey_sim, file = "data/survey_sim.rda", compress = "xz")
cat("rows:", nrow(survey_sim), " file size:", file.size("data/survey_sim.rda"), "bytes\n")
