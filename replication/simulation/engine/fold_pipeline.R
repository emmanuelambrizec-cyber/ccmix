## Clustering, absorption, component fits and held-out Brier scores for one training/evaluation split.
##   - Hierarchy: parent function (hierarchy.R) on the candidate-copula dissimilarity.
##   - Absorption of immature groups into mature groups by the L2 distance between the local copula
##     of the immature group and the copula fitted to the merged group.
##   - Components: VineCopula::BiCopSelect with families c(1:10)[-6], AIC, no independence test.
##   - Weights lambda(v) from balls of the dissimilarity over the training labels; empty ball -> global proportions.
## Requires dstar_engine.R, param_engine.R, hierarchy.R, VineCopula and digest.

FAMILYSET <- c(1:10)[-6]

.key <- function(idx) digest::digest(sort(as.integer(idx)), algo = "xxhash64")

fit_bicop <- function(idx, Utr, cache) {
  k <- .key(idx)
  if (!is.null(cache$fit[[k]])) return(cache$fit[[k]])
  u1 <- pmin(pmax(Utr$h12[idx], 1e-8), 1 - 1e-8); u2 <- pmin(pmax(Utr$h32[idx], 1e-8), 1 - 1e-8)
  f <- VineCopula::BiCopSelect(u1, u2, familyset = FAMILYSET, selectioncrit = "AIC", indeptest = FALSE)
  f <- list(family = f$family, par = f$par, par2 = f$par2, familyname = f$familyname)
  cache$fit[[k]] <- f
  f
}

## Points of the multi-anchor local copula of group S, over the training sample.
local_multi_points <- function(S_idx, Utr, h) {
  K <- kernel_V(cond_mat(Utr), cond_mat(Utr)[S_idx, , drop = FALSE], h)
  m <- colSums(K); if (any(m == 0)) stop("Anchor with an empty kernel window.")
  w <- rowMeans(sweep(K, 2, m, "/")); w <- w / sum(w)
  wecdf <- function(z) { o <- order(z); zs <- z[o]; ends <- c(which(diff(zs) != 0), length(z))
    cu <- pmin(1, cumsum(w[o])); F <- numeric(length(z)); F[o] <- rep(cu[ends], diff(c(0L, ends))); F }
  P <- cbind(wecdf(Utr$h12), wecdf(Utr$h32), w)
  P[w > 0, , drop = FALSE]
}

absorb_exact <- function(groups, Utr, h, m_min, ctx, cache) {
  ## groups: named list of index vectors (into the training sample)
  n_abs <- 0L
  repeat {
    sz <- vapply(groups, length, 1L)
    mat <- names(groups)[sz >= m_min]; imm <- names(groups)[sz < m_min]
    if (!length(imm)) break
    if (!length(mat)) stop("No mature groups.")
    rows <- list()
    for (s in imm) {
      Sidx <- groups[[s]]; sk <- .key(Sidx)
      prep <- NULL
      for (mg in mat) {
        Cidx <- c(groups[[mg]], Sidx); dk <- paste(sk, .key(Cidx))
        d <- cache$dist[[dk]]
        if (is.null(d)) {
          if (is.null(prep)) {
            P <- local_multi_points(Sidx, Utr, h)
            prep <- list(P = P, sq = step_square(P),
                         L1 = make_L(P[, 1], ctx$N, ctx$Q), L2 = make_L(P[, 2], ctx$N, ctx$Q))
          }
          tab <- cop_table(fit_bicop(Cidx, Utr, cache), ctx)
          cr <- sum(prep$P[, 3] * G_at_L(tab, prep$L1, prep$L2))
          d <- sqrt(max(prep$sq - 2 * cr + tab$I2, 0))
          cache$dist[[dk]] <- d
        }
        rows[[length(rows) + 1L]] <- data.frame(imm = s, mat = mg, n_imm = length(Sidx),
                                                n_mat = length(groups[[mg]]), d = d, stringsAsFactors = FALSE)
      }
    }
    if (is.function(cache$saver) && proc.time()[3] - cache$last_save > 120) { cache$saver(); cache$last_save <- proc.time()[3] }
    pr <- do.call(rbind, rows)
    b <- pr[order(pr$d, -pr$n_imm, -pr$n_mat, pr$imm, pr$mat)[1], ]
    groups[[b$mat]] <- c(groups[[b$mat]], groups[[b$imm]]); groups[[b$imm]] <- NULL
    n_abs <- n_abs + 1L
  }
  attr(groups, "n_absorptions") <- n_abs
  groups
}

## Held-out Brier score of the mixture for every radius in tau_grid (matrix n_te x length(tau_grid)).
## With an oracle, also the true pointwise risk.
brier_mixture_tau <- function(groups, fits_tab, Dx, Wte, tau_grid, ctx, oracle = NULL) {
  K <- length(groups); n_tr <- ncol(Dx); n_te <- nrow(Dx)
  lab <- integer(n_tr); for (l in seq_len(K)) lab[groups[[l]]] <- l
  glob <- tabulate(lab, K) / n_tr
  M <- gram_param(fits_tab, ctx)
  L1 <- make_L(Wte[, 1], ctx$N, ctx$Q); L2 <- make_L(Wte[, 2], ctx$N, ctx$Q)
  g <- vapply(fits_tab, function(tb) G_at_L(tb, L1, L2), numeric(n_te))
  if (is.null(dim(g))) g <- matrix(g, ncol = K)
  T3 <- (1 - Wte[, 1]) * (1 - Wte[, 2])
  pnt <- !is.null(oracle) && identical(oracle$type, "point")
  if (pnt) { TI <- truth_inner(fits_tab, oracle$theta, ctx) }   # exact truth at each point (FR settings)
  if (!is.null(oracle) && !pnt) {
    ## <C_l, C_true(. | v)> = sum_c beta_c(v) <C_l, B_c>,  ||C_true||^2 = beta' Gb beta
    Mlb <- vapply(fits_tab, function(tb) vapply(oracle$tabs, function(ob)
      drop(crossprod(ctx$q0, (tb$C * ob$C) %*% ctx$q0)), 1), numeric(length(oracle$tabs)))
    Mlb <- matrix(Mlb, nrow = length(oracle$tabs))
  }
  S <- R <- matrix(NA_real_, n_te, length(tau_grid))
  for (t in seq_len(n_te)) {
    o <- order(Dx[t, ]); ds <- Dx[t, o]
    cum <- apply(outer(lab[o], seq_len(K), "=="), 2, cumsum)
    if (is.null(dim(cum))) cum <- matrix(cum, ncol = K)
    cnt <- findInterval(tau_grid, ds)
    Lam <- matrix(glob, length(tau_grid), K, byrow = TRUE)
    pos <- cnt > 0
    Lam[pos, ] <- cum[cnt[pos], , drop = FALSE] / cnt[pos]
    S[t, ] <- rowSums((Lam %*% M) * Lam) - 2 * drop(Lam %*% g[t, ]) + T3[t]
    if (pnt) R[t, ] <- rowSums((Lam %*% M) * Lam) - 2 * drop(Lam %*% TI$PM[t, ]) + TI$PT[t]
    if (!is.null(oracle) && !pnt) {
      b <- oracle$beta[t, ]
      R[t, ] <- rowSums((Lam %*% M) * Lam) - 2 * drop(Lam %*% crossprod(Mlb, b)) +
        drop(crossprod(b, oracle$Gb %*% b))
    }
  }
  list(S = S, R = if (is.null(oracle)) NULL else R, lambda_glob = glob)
}
