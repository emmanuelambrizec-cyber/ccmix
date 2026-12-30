## Parent-function hierarchy (Section 4.2, Algorithm 1) and raw partitions.

#' Parent-function hierarchy
#'
#' Algorithm 1 of the article: repeatedly takes the closest pair of active observations in \eqn{\hat D},
#' removes its less central member (larger total dissimilarity to the active set), and records the other
#' member as its parent. Ties in dissimilarity are broken by the combined total dissimilarity, and remaining
#' ties by the original index order.
#'
#' @param D Symmetric n x n dissimilarity matrix (only its upper triangle is used).
#' @return A data frame with one row per removal, in removal order: \code{label} (n, n-1, ..., 1),
#'   \code{obs} (original index of the removed observation), \code{parent} (original index of its parent)
#'   and \code{dist}. The last row is the root (label 1, no parent).
#' @export
ccm_hierarchy <- function(D) {
  n <- nrow(D); if (n != ncol(D)) stop("D must be a square matrix.")
  Dc <- matrix(0, n, n); Dc[upper.tri(Dc)] <- D[upper.tri(D)]; Dc <- Dc + t(Dc); diag(Dc) <- 0
  out <- data.frame(label = n:1, obs = NA_integer_, parent = NA_integer_, dist = NA_real_)
  active <- seq_len(n)
  for (m in 1:(n - 1)) {
    Da <- Dc[active, active, drop = FALSE]
    Dt <- Da; Dt[lower.tri(Dt, diag = TRUE)] <- Inf
    dmin <- min(Dt); cand <- which(Dt == dmin, arr.ind = TRUE)
    phi <- rowSums(Da)                                      # total dissimilarity to the active set (eq. centralityFn)
    j <- if (nrow(cand) > 1) { sc <- phi[cand[, 1]] + phi[cand[, 2]]; which(sc == min(sc))[1] } else 1
    a <- active[cand[j, 1]]; b <- active[cand[j, 2]]; sa <- phi[cand[j, 1]]; sb <- phi[cand[j, 2]]
    if (sa < sb) { par <- a; ch <- b } else if (sb < sa) { par <- b; ch <- a } else { par <- min(a, b); ch <- max(a, b) }
    out$obs[m] <- ch; out$parent[m] <- par; out$dist[m] <- Dc[ch, par]
    active <- active[active != ch]
  }
  out$obs[n] <- active[1]
  out
}

#' Raw partition at a raw resolution
#'
#' The partition into \eqn{k_0} groups induced by the parent function: the representatives are the
#' observations labeled \eqn{1,\ldots,k_0}, and every other observation joins the group of the first
#' representative reached along its parent path.
#'
#' @param hier Output of \code{\link{ccm_hierarchy}}.
#' @param k0 Raw resolution (\eqn{\geq 2}).
#' @return A named list of integer vectors (original indices); names are the original indices of the representatives.
#' @export
ccm_raw_groups <- function(hier, k0) {
  n <- nrow(hier); if (k0 < 2 || k0 > n) stop("k0 must be in 2..n.")
  top <- (n - k0 + 1):(n - 1)
  reps <- unique(c(hier$obs[top], hier$parent[top]))
  row_of <- integer(n); row_of[hier$obs] <- seq_len(n)
  grp <- integer(n)
  for (j in seq_len(n - k0)) {
    cur <- hier$parent[j]
    while (!(cur %in% reps)) cur <- hier$parent[row_of[cur]]
    grp[j] <- cur
  }
  grp[(n - k0 + 1):n] <- hier$obs[(n - k0 + 1):n]
  split(as.integer(hier$obs), as.character(grp))
}

#' Mature path
#'
#' For each number \eqn{k} of mature groups (size \eqn{\geq m_{\min}}), the smallest raw resolution \eqn{k_0}
#' that produces it (Section 4.3). This defines the available resolutions \eqn{\mathcal K}.
#'
#' @param hier Output of \code{\link{ccm_hierarchy}}.
#' @param m_min Minimum component size.
#' @param k0_max Largest raw resolution explored.
#' @return Data frame with columns \code{k0} and \code{k}.
#' @export
ccm_mature_path <- function(hier, m_min = 20L, k0_max = 60L) {
  k0s <- 2:min(k0_max, nrow(hier))
  kk <- vapply(k0s, function(k0) sum(lengths(ccm_raw_groups(hier, k0)) >= m_min), 1L)
  path <- data.frame(k0 = k0s, k = kk)
  path <- path[path$k >= 1 & !duplicated(path$k), ]; rownames(path) <- NULL
  path
}
