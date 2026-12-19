# Monte Carlo check of the permutation p-values of the common-joinpoint and parallelism tests
# against the paper's Python results (reference_common.json; 9,999 and 1,999 permutations).
# Each R p-value uses 9,999 permutations; z is the difference divided by its Monte Carlo
# standard error.  Run after installing the package:  Rscript inst/validation/validate_common.R
library(djoinpoint)
ref <- jsonlite::fromJSON(system.file("validation", "reference_common.json", package = "djoinpoint"),
                          simplifyVector = FALSE)
N <- 9999
z <- function(p, q, nq) {
  pp <- (p + q) / 2
  (p - q) / sqrt(max(pp * (1 - pp), 1 / N) * (1 / N + 1 / nq))
}
set.seed(20261219)
out <- list()
for (s in ref$common) {
  t <- unlist(s$period)
  step <- if (is.null(s$step)) NULL else s$step
  for (rho in names(s$rho)) {
    e1 <- djoinpoint:::.dj_engine(t, unlist(s$se1), kmax = s$k1, rho = as.numeric(rho), steps = step)
    e2 <- djoinpoint:::.dj_engine(t, unlist(s$se2), kmax = s$k2, rho = as.numeric(rho), steps = step)
    p <- djoinpoint:::.common_core(e1, unlist(s$y1), s$k1, e2, unlist(s$y2), s$k2, nperm = N)$p_value
    q <- s$rho[[rho]]$p
    out[[length(out) + 1]] <- data.frame(test = "common", case = s$tag, rho = rho, p_R = p, p_python = q,
                                         z = z(p, q, 9999))
  }
}
for (g in ref$gaps) {
  t <- unlist(g$period)
  d <- unlist(g$ya) - unlist(g$yb)
  sd <- sqrt(unlist(g$sa)^2 + unlist(g$sb)^2)
  p <- djoinpoint:::.parallel_p(t, d, sd, g$step, kmax = 2, gap = 3, rho = g$rho, nperm = N)
  out[[length(out) + 1]] <- data.frame(test = "parallel", case = paste(g$pair, g$feature), rho = format(g$rho),
                                       p_R = p, p_python = g$parallel_p, z = z(p, g$parallel_p, 1999))
}
res <- do.call(rbind, out)
print(res, digits = 3, row.names = FALSE)
cat(sprintf("\n%d p-values; largest |z| = %.2f; |z| > 2 in %d, > 3 in %d\n", nrow(res), max(abs(res$z)),
            sum(abs(res$z) > 2), sum(abs(res$z) > 3)))
