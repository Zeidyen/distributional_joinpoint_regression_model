# Compares dj_features() with the paper's Python feature code on raw BRFSS BMI (three years).
# Needs the BRFSS extracts of the paper's project; not run on CRAN.
suppressMessages({devtools::load_all("~/djoinpoint", quiet = TRUE); library(survey)})
options(survey.lonely.psu = "certainty")      # single-PSU strata contribute nothing, as in the paper
ref <- jsonlite::fromJSON("~/djoinpoint/inst/validation/reference_features.json", simplifyVector = FALSE)
proj <- "~/Downloads/distributional-joinpoint/data/brfss_v3"
for (r in ref) {
  d <- read.csv(gzfile(file.path(path.expand(proj), r$file)))
  d <- d[d$state <= 56 & !is.na(d$bmi) & d$bmi >= 12 & d$bmi < 100, ]
  d$h <- as.character(d$stratum); d$c <- paste(d$state, d$psu, sep = ":")
  des <- svydesign(ids = ~c, strata = ~h, weights = ~weight, data = d, nest = TRUE)
  t0 <- Sys.time()
  ft <- dj_features(des, ~bmi, ~year, probs = c(lower = 0.10, median = 0.50, upper = 0.99))
  el <- format(Sys.time() - t0)
  est <- setNames(ft$estimate, ft$feature)[c("median", "upper", "lower")]
  V <- attr(ft, "cov")[[1]][c("median", "upper", "lower"), c("median", "upper", "lower")]
  Vr <- matrix(unlist(r$cov), 3, 3, byrow = TRUE)
  cat(sprintf("%d (n = %d, %s): max |estimate diff| %.2e; max relative covariance diff %.2e\n", r$year, r$n, el,
              max(abs(est - unlist(r$est))), max(abs(V - Vr) / max(abs(Vr)))))
}
