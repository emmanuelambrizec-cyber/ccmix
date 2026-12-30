## Weighted Spearman's rho at many anchors: weighted mid-ranks followed by weighted Pearson correlation,
## the same quantity as wCorr::weightedCorr(method = "Spearman"), vectorized over the anchors.
wspearman_mat <- function(x, y, Wm) {   # Wm: n x M weights (normalized columns)
  ox <- order(x); oy <- order(y)
  Rx <- apply(Wm[ox, , drop = FALSE], 2, function(w) cumsum(w) - w / 2)[order(ox), , drop = FALSE]
  Ry <- apply(Wm[oy, , drop = FALSE], 2, function(w) cumsum(w) - w / 2)[order(oy), , drop = FALSE]
  mx <- colSums(Wm * Rx); my <- colSums(Wm * Ry)
  Rx <- sweep(Rx, 2, mx); Ry <- sweep(Ry, 2, my)
  colSums(Wm * Rx * Ry) / sqrt(colSums(Wm * Rx^2) * colSums(Wm * Ry^2))
}
## u, anchors: vectors (p = 1) or matrices n x p and M x p (p = 2); radial Epanechnikov kernel of radius h.
kw <- function(u, anchors, h) {
  K <- if (is.null(dim(u))) pmax(1 - (outer(u, anchors, "-") / h)^2, 0) else {
    d2 <- 0; for (q in seq_len(ncol(u))) d2 <- d2 + outer(u[, q], anchors[, q], "-")^2; pmax(1 - d2 / h^2, 0) }
  m <- colSums(K)
  W <- sweep(K, 2, ifelse(m == 0, 1, m), "/"); W[, m == 0] <- 1 / NROW(u)
  attr(W, "empty") <- m == 0; W
}
curve_h <- function(x, y, u, anchors, h, min_neff = 25) {
  W <- kw(u, anchors, h); neff <- 1 / colSums(W^2); ok <- !attr(W, "empty") & neff >= min_neff
  rho <- rep(NA_real_, NCOL(W)); if (any(ok)) rho[ok] <- wspearman_mat(x, y, W[, ok, drop = FALSE])
  list(rho = rho, ok = ok)
}
