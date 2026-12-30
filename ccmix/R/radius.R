## Ball-based mixture weights (Section 4.5) and the neighborhood radius by leave-one-out conditional
## pseudo-likelihood (Section 4.6).

#' Grids of the procedure
#'
#' \code{ccm_h_grid(p)} is the bandwidth grid \eqn{\{0.010, 0.012, \ldots, \sqrt p/2\}}, common to both
#' bandwidth rules and capped at the distance from the center of \eqn{[0,1]^p} to its vertices.
#' \code{ccm_tau_grid()} is the radius grid: steps of 0.0002 up to 0.02, of 0.002 up to 0.06, of 0.005 up to
#' 0.15, and \eqn{\tau=\infty} (the global mixture).
#' @param p Dimension of the conditioning vector.
#' @return Numeric vector.
#' @export
ccm_h_grid <- function(p) round(seq(0.010, floor(sqrt(p) / 2 / 0.002 + 1e-9) * 0.002, by = 0.002), 3)
#' @rdname ccm_h_grid
#' @export
ccm_tau_grid <- function() c(sort(unique(round(c(seq(0.0002, 0.02, by = 0.0002), seq(0.022, 0.06, by = 0.002), seq(0.065, 0.15, by = 0.005)), 4))), Inf)

#' Ball-based mixture weights
#'
#' \eqn{\lambda^\tau_\ell(v) = |B_\tau(v)\cap G_\ell| / |B_\tau(v)|}, with the global frequencies
#' \eqn{\hat\pi_\ell=n_\ell/n} when the ball is empty (equation weight-method).
#'
#' @param Dx m x n matrix of dissimilarities between evaluation points (rows) and the observations (columns).
#' @param lab Cluster label of each observation (1..k).
#' @param k Number of clusters.
#' @param tau Radius.
#' @return m x k matrix of weights (rows sum to one).
#' @export
ccm_ball_weights <- function(Dx, lab, k, tau) {
  Dx <- as.matrix(Dx); glob <- tabulate(lab, k) / length(lab)
  L <- matrix(glob, nrow(Dx), k, byrow = TRUE)
  for (t in seq_len(nrow(Dx))) { bb <- Dx[t, ] <= tau; if (any(bb)) L[t, ] <- tabulate(lab[bb], k) / sum(bb) }
  L
}

#' Leave-one-out conditional pseudo-loglikelihood
#'
#' \eqn{\mathrm{LCPL}_k(\tau)} of equation (tau-cv-method), for a fitted mature clustering, over a radius grid.
#' Leave-one-out balls exclude the held-out observation; only the component of its own cluster is refitted
#' without it, within its selected family; the empty-ball fallback uses \eqn{(n_\ell - 1\{\ell=g_i\})/(n-1)}.
#'
#' @param data A \code{ccm_data} object.
#' @param D n x n dissimilarity matrix of \code{data}.
#' @param groups List of index vectors (the mature clustering).
#' @param fits List of component fits (\code{family, par, par2}), one per group.
#' @param tau_grid Radius grid (must contain \code{Inf}).
#' @return Numeric vector: the average LOO log density for each radius.
#' @export
ccm_lcpl <- function(data, D, groups, fits, tau_grid = ccm_tau_grid()) {
  data <- .as_internal(data)
  n <- nrow(data); K <- length(groups); u1 <- pmin(pmax(data$w1, 1e-8), 1 - 1e-8); u2 <- pmin(pmax(data$w2, 1e-8), 1 - 1e-8)
  lab <- integer(n); for (l in 1:K) lab[groups[[l]]] <- l
  dens <- matrix(sapply(fits, function(fi) VineCopula::BiCopPDF(u1, u2, fi$family, fi$par, fi$par2)), n)
  dl <- dens; dl[cbind(1:n, lab)] <- vapply(1:n, function(i) { l <- lab[i]; idx <- setdiff(groups[[l]], i)
    ft <- NULL; utils::capture.output(ft <- tryCatch(suppressWarnings(VineCopula::BiCopEst(u1[idx], u2[idx], family = fits[[l]]$family, method = "mle", se = FALSE)), error = function(e) NULL))   # VineCopula prints some notes
    if (is.null(ft)) dens[i, l] else VineCopula::BiCopPDF(u1[i], u2[i], obj = ft) }, 0)
  Lab <- outer(lab, 1:K, "==") * 1; gl <- matrix(tabulate(lab, K), n, K, byrow = TRUE); gl[cbind(1:n, lab)] <- gl[cbind(1:n, lab)] - 1; gl <- gl / (n - 1)
  s <- sapply(tau_grid, function(tau) { A <- (D <= tau) * 1; diag(A) <- 0; bn <- rowSums(A)
    lam <- (A %*% Lab) / ifelse(bn == 0, 1, bn); lam[bn == 0, ] <- gl[bn == 0, ]; sum(log(pmax(rowSums(lam * dl), 1e-300))) })
  structure(s / n, sum = s)
}
