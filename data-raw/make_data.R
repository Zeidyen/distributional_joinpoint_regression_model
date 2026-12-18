# Builds the bundled yearly feature tables from the analysis outputs of the paper's project
# (~/Downloads/distributional-joinpoint).  Run from the package root: Rscript data-raw/make_data.R
proj <- path.expand("~/Downloads/distributional-joinpoint")
long <- function(d, cols, group = NULL) {
  out <- do.call(rbind, lapply(names(cols), function(f) data.frame(
    period = d$year, feature = f, estimate = d[[cols[[f]][1]]], se = d[[cols[[f]][2]]])))
  if (!is.null(group)) out <- cbind(group = group, out)
  out[order(out$feature, out$period), ]
}
A <- read.csv(file.path(proj, "brfss_deheaped_agestd.csv"))
brfss_bmi <- long(A, list(median = c("dh_log_p50", "se_dh_log_p50"), upper = c("dh_upper", "se_dh_upper"),
                          lower = c("dh_lower", "se_dh_lower")))
G <- read.csv(file.path(proj, "brfss_deheaped_groups.csv"))
brfss_bmi_sex <- do.call(rbind, lapply(c("men", "women"), function(g)
  long(G[G$group == g, ], list(median = c("dh_log_p50", "se_dh_log_p50"), upper = c("dh_upper", "se_dh_upper"),
                               lower = c("dh_lower", "se_dh_lower")), group = g)))
N <- read.csv(file.path(proj, "natality_features.csv"))
N <- N[N$version == "singletons", ]
birthweight_us <- long(N, list(median = c("log_p50", "se_log_p50"), lower = c("lower", "se_lower"),
                               upper = c("upper", "se_upper")))
for (nm in c("brfss_bmi", "brfss_bmi_sex", "birthweight_us")) {
  x <- get(nm); rownames(x) <- NULL; assign(nm, x)
}
dir.create("data", showWarnings = FALSE)
save(brfss_bmi, file = "data/brfss_bmi.rda", compress = "xz")
save(brfss_bmi_sex, file = "data/brfss_bmi_sex.rda", compress = "xz")
save(birthweight_us, file = "data/birthweight_us.rda", compress = "xz")
cat("rows:", nrow(brfss_bmi), nrow(brfss_bmi_sex), nrow(birthweight_us), "\n")
