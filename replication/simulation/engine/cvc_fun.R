## Cross-validation with confidence (Lei, 2020): confidence set of candidate resolutions.
## H0_m: candidate m is not worse than any other. T_m = max_j sqrt(n) mean(xi_mj) / sd(xi_mj);
## Gaussian multiplier bootstrap with centering within folds. Candidate m is kept if p > alpha.
cvc <- function(L, fold, alpha = 0.10, B = 5000, seed = 1) {
  set.seed(seed); n <- nrow(L); M <- ncol(L); Z <- matrix(rnorm(n * B), n, B); p <- numeric(M)
  for (m in 1:M) { o <- setdiff(1:M, m); X <- L[, m] - L[, o, drop = FALSE]
    mu <- colMeans(X); s <- apply(X, 2, sd); s[s == 0] <- Inf
    Tm <- max(sqrt(n) * mu / s)
    Xc <- X; for (v in unique(fold)) { i <- fold == v; Xc[i, ] <- sweep(X[i, , drop = FALSE], 2, colMeans(X[i, , drop = FALSE])) }
    Tb <- apply(crossprod(Z, sweep(Xc, 2, s, "/")) / sqrt(n), 1, max)
    p[m] <- mean(Tb >= Tm) }
  p }
