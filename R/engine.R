# Internal joinpoint engine: a port of the validated Python engine (jp_engine.py) used for the
# paper.  Model for one feature z_t with standard error s_t:
#   z_t = b0 + b1 (t - t1) + sum_j d_j (t - tau_j)_+ + sum_m eta_m D_mt + e_t,  Var(e_t) = phi s_t^2,
# fitted by weighted least squares, optionally after Prais-Winsten whitening with a fixed rho.
# Joinpoints lie on whole periods from the 3rd to the 4th-last (for gap = 3), at least `gap`
# apart.  Every candidate set is evaluated exactly: the base columns are projected out of the
# weighted, whitened series, so a set of k joinpoints needs only a k x k inverse.

.pinv <- function(A, tol = 1e-10) {
  s <- svd(A)
  keep <- s$d > tol * max(s$d)
  if (!any(keep)) return(matrix(0, ncol(A), nrow(A)))
  s$v[, keep, drop = FALSE] %*% (t(s$u[, keep, drop = FALSE]) / s$d[keep])
}

.prais_winsten <- function(n, rho) {
  P <- diag(n)
  if (rho != 0) {
    P[1, 1] <- sqrt(1 - rho^2)
    P[cbind(2:n, 1:(n - 1))] <- -rho
  }
  P
}

.dj_design <- function(t, knots, steps, t0 = t[1]) {
  X <- cbind(1, t - t0)
  for (k in knots) X <- cbind(X, pmax(t - k, 0))
  for (s in steps) X <- cbind(X, as.numeric(t >= s))
  unname(X)
}

.combos <- function(cands, k, gap) {
  if (k == 0) return(matrix(numeric(0), 1, 0))
  if (length(cands) < k) return(matrix(numeric(0), 0, k))
  cm <- t(utils::combn(cands, k))
  if (k > 1) cm <- cm[apply(cm, 1, function(r) all(diff(r) >= gap)), , drop = FALSE]
  cm
}

# Build an engine for one series.
.dj_engine <- function(t, se, kmax = 3, gap = 3, rho = 0, steps = NULL, cands = NULL) {
  t <- as.numeric(t)
  n <- length(t)
  steps <- steps[steps > min(t) & steps <= max(t)]
  sw <- 1 / as.numeric(se)
  P <- .prais_winsten(n, rho)
  if (is.null(cands)) cands <- seq(t[1] + gap - 1, t[n] - gap, by = 1)
  # a joinpoint one period before a step gives the same fit as one at the step, since
  # (t - (s - 1))_+ = (t - s)_+ + 1{t >= s}; keep only the one at the step
  cands <- setdiff(cands, steps - 1)
  Bt <- P %*% (.dj_design(t, numeric(0), steps) * sw)
  sv <- svd(Bt)
  Q <- sv$u[, sv$d > 1e-10 * sv$d[1], drop = FALSE]
  Ht <- P %*% (outer(t, cands, function(a, b) pmax(a - b, 0)) * sw)
  Hr <- Ht - Q %*% crossprod(Q, Ht)
  Gh <- crossprod(Hr)
  sets <- list(); idx <- list(); G <- list()
  for (k in 0:kmax) {
    cm <- .combos(cands, k, gap)
    if (nrow(cm) == 0) { kmax <- k - 1; break }
    sets[[k + 1]] <- cm
    if (k > 0) {
      ix <- matrix(match(cm, cands), nrow(cm), k)
      idx[[k + 1]] <- ix
      # entries of each set's k x k inverse, one column per (a, b) pair
      Gs <- matrix(0, nrow(ix), k * k)
      for (s in seq_len(nrow(ix))) Gs[s, ] <- as.vector(.pinv(Gh[ix[s, ], ix[s, ], drop = FALSE]))
      G[[k + 1]] <- Gs
    }
  }
  structure(list(t = t, n = n, se = as.numeric(se), sw = sw, rho = rho, steps = steps, P = P,
                 Pinv = solve(P), cands = cands, gap = gap, Q = Q, Hr = Hr, kmax = kmax,
                 sets = sets, idx = idx, G = G, npar0 = 2 + length(steps)),
            class = "dj_engine")
}

.tr <- function(eng, y) as.vector(eng$P %*% (as.numeric(y) * eng$sw))

.Xt <- function(eng, knots) eng$P %*% (.dj_design(eng$t, knots, eng$steps) * eng$sw)

# Residual sums of squares of every k-joinpoint set (columns) for every transformed series (rows).
.sse_many <- function(eng, Yt, k) {
  Yt <- if (is.matrix(Yt)) Yt else matrix(Yt, nrow = 1)
  S <- nrow(eng$sets[[k + 1]])
  out <- matrix(0, nrow(Yt), S)
  step <- max(1, floor(4e6 / max(1, S * max(k, 1))))
  for (a in seq(1, nrow(Yt), by = step)) {
    rows <- a:min(nrow(Yt), a + step - 1)
    R <- Yt[rows, , drop = FALSE]
    R <- R - (R %*% eng$Q) %*% t(eng$Q)
    rr <- rowSums(R^2)
    if (k == 0) { out[rows, ] <- rr; next }
    h <- R %*% eng$Hr
    ix <- eng$idx[[k + 1]]
    Gs <- eng$G[[k + 1]]
    q <- matrix(0, length(rows), S)
    for (a2 in 1:k) for (b2 in 1:k) {
      q <- q + h[, ix[, a2], drop = FALSE] * h[, ix[, b2], drop = FALSE] *
        rep(Gs[, (b2 - 1) * k + a2], each = length(rows))
    }
    out[rows, ] <- rr - q
  }
  out
}

.sse <- function(eng, y, k) .sse_many(eng, .tr(eng, y), k)[1, ]

.best <- function(eng, y, k) {
  s <- .sse(eng, y, k)
  i <- which.min(s)
  list(sse = s[i], knots = eng$sets[[k + 1]][i, ])
}

.fit_beta <- function(eng, y, knots) {
  qr.coef(qr(.Xt(eng, knots)), .tr(eng, y))
}

.white_resid <- function(eng, y, knots) {
  X <- .Xt(eng, knots)
  as.vector(.tr(eng, y) - X %*% qr.coef(qr(X), .tr(eng, y)))
}

.perm_index <- function(n, nperm, block = 1) {
  if (block <= 1) return(t(replicate(nperm, sample.int(n))))
  starts <- seq(1, n, by = block)
  blocks <- lapply(starts, function(s) s:min(s + block - 1, n))
  t(replicate(nperm, unlist(blocks[sample.int(length(blocks))])))
}

# Permutation p-value for H0: k0 joinpoints against Ha: k1 (Kim et al. 2000).
.perm_p <- function(eng, y, k0, k1, nperm, block = 1) {
  b0 <- .best(eng, y, k0); b1 <- .best(eng, y, k1)
  stat <- (b0$sse - b1$sse) / b1$sse
  e <- .white_resid(eng, y, b0$knots)
  fitt <- .tr(eng, y) - e
  idx <- .perm_index(eng$n, nperm, block)
  Yt <- matrix(fitt, nperm, eng$n, byrow = TRUE) + matrix(e[idx], nperm, eng$n)
  s0 <- apply(.sse_many(eng, Yt, k0), 1, min)
  s1 <- apply(.sse_many(eng, Yt, k1), 1, min)
  (sum((s0 - s1) / s1 >= stat) + 1) / (nperm + 1)
}

# Number of joinpoints by the sequential min-vs-max permutation procedure (Kim et al. 2000, 2022).
.select <- function(eng, y, nperm = 499, alpha = 0.05, block = 1) {
  ka <- 0; kb <- eng$kmax
  while (ka < kb) {
    if (.perm_p(eng, y, ka, kb, nperm, block) <= alpha / (eng$kmax - ka)) ka <- ka + 1 else kb <- kb - 1
  }
  b <- .best(eng, y, ka)
  list(knots = b$knots, phi = b$sse / (eng$n - eng$npar0 - 2 * ka))
}

# Rows of segment slopes, then each AAPC as a length-weighted mix (Clegg et al. 2009).
.contrasts <- function(eng, knots, ranges) {
  k <- length(knots)
  p <- eng$npar0 + k
  seg <- matrix(0, k + 1, p)
  for (j in 0:k) seg[j + 1, 2:(2 + j)] <- 1
  edges <- c(eng$t[1], knots, eng$t[eng$n])
  avg <- matrix(0, 0, p)
  for (r in ranges) {
    w <- pmax(pmin(edges[-1], r[2]) - pmax(edges[-length(edges)], r[1]), 0)
    avg <- rbind(avg, (w %*% seg) / (r[2] - r[1]))
  }
  list(seg = seg, avg = avg)
}

.lab <- function(x) ifelse(x == round(x), sprintf("%d", as.integer(round(x))), sprintf("%.2f", x))

# APC/AAPC with parametric t and residual-bootstrap intervals, and bootstrap intervals for the
# joinpoint years (locations re-estimated in each replicate with k fixed).
.inference <- function(eng, y, knots, ranges, nboot = 999, alpha = 0.05, block = 1) {
  k <- length(knots)
  df <- eng$n - eng$npar0 - 2 * k
  X <- .Xt(eng, knots)
  beta <- qr.coef(qr(X), .tr(eng, y))
  e <- as.vector(.tr(eng, y) - X %*% beta)
  phi <- sum(e^2) / df
  V <- phi * .pinv(crossprod(X))
  cc <- .contrasts(eng, knots, ranges)
  C <- rbind(cc$seg, cc$avg)
  est <- as.vector(C %*% beta)
  se <- sqrt(rowSums((C %*% V) * C))
  tc <- stats::qt(1 - alpha / 2, df)
  pval <- 2 * stats::pt(abs(est / se), df, lower.tail = FALSE)
  fitt <- .tr(eng, y) - e
  if (block <= 1) {
    ib <- matrix(sample.int(eng$n, nboot * eng$n, replace = TRUE), nboot, eng$n)
  } else {
    starts <- seq(1, eng$n, by = block)
    ib <- t(replicate(nboot, {
      pick <- sample(starts, length(starts), replace = TRUE)
      pmin(as.vector(outer(0:(block - 1), pick, "+")), eng$n)[1:eng$n]
    }))
  }
  Yt <- matrix(fitt, nboot, eng$n, byrow = TRUE) + matrix(e[ib], nboot, eng$n)
  Y <- t(eng$Pinv %*% t(Yt)) / matrix(eng$sw, nboot, eng$n, byrow = TRUE)
  best <- if (k > 0) apply(.sse_many(eng, Yt, k), 1, which.min) else rep(1, nboot)
  boot <- matrix(0, nboot, nrow(C))
  bk <- matrix(0, nboot, k)
  for (r in seq_len(nboot)) {
    ks <- eng$sets[[k + 1]][best[r], ]
    b <- .fit_beta(eng, Y[r, ], ks)
    c2 <- .contrasts(eng, ks, ranges)
    boot[r, ] <- as.vector(rbind(c2$seg, c2$avg) %*% b)
    if (k > 0) bk[r, ] <- ks
  }
  q <- c(alpha / 2, 1 - alpha / 2)
  lo_hi <- apply(boot, 2, stats::quantile, probs = q, names = FALSE)
  pct <- function(v) 100 * expm1(v)
  edges <- c(eng$t[1], knots, eng$t[eng$n])
  terms <- c(paste(.lab(edges[-length(edges)]), .lab(edges[-1]), sep = "-"),
             vapply(ranges, function(r) paste0("AAPC ", .lab(r[1]), "-", .lab(r[2])), ""))
  rows <- data.frame(term = terms, type = c(rep("APC", k + 1), rep("AAPC", length(ranges))),
                     estimate = pct(est),
                     param_lower = pct(est - tc * se), param_upper = pct(est + tc * se),
                     boot_lower = pct(lo_hi[1, ]), boot_upper = pct(lo_hi[2, ]),
                     p_value = pval, stringsAsFactors = FALSE)
  kci <- if (k > 0) data.frame(joinpoint = knots,
                               lower = apply(bk, 2, stats::quantile, probs = q[1], names = FALSE),
                               upper = apply(bk, 2, stats::quantile, probs = q[2], names = FALSE)) else
    data.frame(joinpoint = numeric(0), lower = numeric(0), upper = numeric(0))
  list(rows = rows, knots = kci, phi = phi, df = df, beta = beta, vcov = V)
}
