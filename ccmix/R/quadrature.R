## Quadrature engine for parametric copulas (VineCopula families) on the fixed grid t_k = k/N.
## Every integral of a parametric copula used by the procedure reduces to linear functionals of its values on this grid:
##   G(x) = int_{[x1,1]x[x2,1]} C  (cross term with step copulas and the Brier score),  I2 = int C^2,  M_lr = int C_l C_r (Gram matrix).
## Composite 4-point rule on full intervals and exact integration of a cubic Lagrange interpolant on partial ones; error about 1e-9 for N = 512.

.gl4 <- list(x = c(-0.8611363115940526, -0.3399810435848563, 0.3399810435848563, 0.8611363115940526),
             w = c(0.3478548451374538, 0.6521451548625461, 0.6521451548625461, 0.3478548451374538))

## Q[k, ] = weights such that sum_j Q[k, j] f(t_j) ~= int_{t_k}^1 f   (k = 0..N, indices 1..N+1)
make_Q <- function(N) {
  d <- 1 / N
  J <- matrix(0, N, N + 1)                         # J[k, ] -> int_{t_{k-1}}^{t_k}
  for (k in 1:N) {                                 # interval [t_{k-1}, t_k], 0-based nodes k-1, k
    i0 <- k - 1
    if (i0 == 0) { idx <- 0:3; cf <- c(9, 19, -5, 1) }
    else if (i0 == N - 1) { idx <- (N - 3):N; cf <- c(1, -5, 19, 9) }
    else { idx <- (i0 - 1):(i0 + 2); cf <- c(-1, 13, 13, -1) }
    J[k, idx + 1] <- cf * d / 24
  }
  Q <- matrix(0, N + 1, N + 1)
  for (k in N:1) Q[k, ] <- Q[k + 1, ] + J[k, ]
  Q
}

## Rows L(x): sum_j L[p, j] f(t_j) ~= int_{x_p}^1 f.
make_L <- function(x, N, Q) {
  x <- pmin(pmax(as.numeric(x), 0), 1)
  a <- pmin(pmax(ceiling(x * N - 1e-12), 0), N)    # first node >= x (0-based)
  L <- Q[a + 1, , drop = FALSE]
  part <- which(a > 0 & (a / N - x) > 0)
  if (length(part)) {
    for (p in part) {
      ap <- a[p]; s <- min(max(ap - 2, 0), N - 3); nodes <- s:(s + 3)
      lo <- x[p]; hi <- ap / N
      z <- (hi + lo) / 2 + (hi - lo) / 2 * .gl4$x
      tn <- nodes / N
      wv <- numeric(4)
      for (i in 1:4) {
        li <- rep(1, 4)
        for (j in setdiff(1:4, i)) li <- li * (z - tn[j]) / (tn[i] - tn[j])
        wv[i] <- sum(.gl4$w * li) * (hi - lo) / 2
      }
      L[p, nodes + 1] <- L[p, nodes + 1] + wv
    }
  }
  L
}

## C_theta on the (N+1) x (N+1) grid; rows = u, columns = v.
cop_grid_values <- function(fit, N) {
  t <- (0:N) / N; ti <- t[2:N]
  fam <- fit$family; par <- fit$par; par2 <- fit$par2
  C <- matrix(0, N + 1, N + 1)
  C[N + 1, ] <- t; C[, N + 1] <- t
  if (fam == 0) {
    C[2:N, 2:N] <- outer(ti, ti)
  } else if (fam == 1) {
    x <- stats::qnorm(ti)
    g <- expand.grid(a = x, b = x)
    C[2:N, 2:N] <- matrix(pbivnorm::pbivnorm(g$a, g$b, rho = par), N - 1, N - 1)
  } else if (fam == 2) {
    ## C(u, v) = int_0^u h(v | s) ds,  h(v|s) = P(V <= v | U = s) (Student t, closed form)
    nu <- par2; rho <- par
    ## h(v|s) behaves like s^(1/nu) near s = 0 and 1 (t tails): the first and last intervals
    ## use a geometric subdivision (40 levels) to keep the accuracy.
    s <- as.vector(outer((.gl4$x + 1) / 2, 1:(N - 2), "+")) / N   # interior intervals
    ws <- rep(.gl4$w / 2 / N, N - 2)
    blk <- rep(2:(N - 1), each = 4)
    br <- c(0, (1 / N) * 2^(-(39:0)))                                 # graded [0, 1/N]
    sg <- as.vector(mapply(function(a, b) a + (b - a) * (.gl4$x + 1) / 2, utils::head(br, -1), br[-1]))
    wg <- as.vector(mapply(function(a, b) (b - a) / 2 * .gl4$w, utils::head(br, -1), br[-1]))
    s <- c(sg, s, 1 - rev(sg)); ws <- c(wg, ws, rev(wg))
    blk <- c(rep(1, length(sg)), blk, rep(N, length(sg)))
    xs <- stats::qt(s, nu); y <- stats::qt(ti, nu)
    sc <- sqrt((nu + xs^2) * (1 - rho^2) / (nu + 1))
    H <- stats::pt(outer(-rho * xs, y, "+") / sc, df = nu + 1)            # nodes x (N-1)
    Hw <- H * ws
    cum <- apply(rowsum(Hw, blk), 2, cumsum)                        # N x (N-1): int_0^{t_k}
    C[2:N, 2:N] <- cum[1:(N - 1), ]
  } else {
    g <- expand.grid(a = ti, b = ti)
    C[2:N, 2:N] <- matrix(VineCopula::BiCopCDF(g$a, g$b, family = fam, par = par, par2 = par2), N - 1, N - 1)
  }
  C
}

## "Table" of a fitted copula: values on the grid and I2.
make_ctx <- function(N = 512) { Q <- make_Q(N); list(N = N, Q = Q, q0 = Q[1, ]) }
cop_table <- function(fit, ctx) {
  C <- cop_grid_values(fit, ctx$N)
  list(fit = fit, C = C, I2 = drop(crossprod(ctx$q0, (C * C) %*% ctx$q0)))
}

## G_theta at points X (m x 2).
G_at <- function(tab, X, ctx) {
  L1 <- make_L(X[, 1], ctx$N, ctx$Q); L2 <- make_L(X[, 2], ctx$N, ctx$Q)
  rowSums((L1 %*% tab$C) * L2)
}
## Same, with precomputed L (reused across copulas).
G_at_L <- function(tab, L1, L2) rowSums((L1 %*% tab$C) * L2)

gram_param <- function(tabs, ctx) {
  K <- length(tabs); M <- matrix(0, K, K)
  for (l in 1:K) for (r in l:K)
    M[l, r] <- M[r, l] <- drop(crossprod(ctx$q0, (tabs[[l]]$C * tabs[[r]]$C) %*% ctx$q0))
  M
}

## L2 distance between a step copula (P: m x 3 = u, v, weight) and a parametric copula.
## ||C_hat - C_theta||^2 = int C_hat^2 - 2 sum_j a_j G(x_j) + I2
l2_step_param <- function(P, tab, ctx, step_sq = NULL) {
  if (is.null(step_sq)) step_sq <- step_square(P)
  cross <- sum(P[, 3] * G_at(tab, P[, 1:2, drop = FALSE], ctx))
  sqrt(max(step_sq - 2 * cross + tab$I2, 0))
}
step_square <- function(P) {                     # exact int C_hat^2
  A1 <- 1 - outer(P[, 1], P[, 1], pmax); A2 <- 1 - outer(P[, 2], P[, 2], pmax)
  drop(crossprod(P[, 3], (A1 * A2) %*% P[, 3]))
}
