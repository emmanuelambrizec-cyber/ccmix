## Component copulas (Section 4.4) and copula-guided absorption of immature groups (Section 4.3).

## Families selected by AIC: Gaussian, t, Clayton, Gumbel, Frank, BB1, BB6, BB7, BB8 and their rotations
## (VineCopula codes 1:10 without Joe = 6); independence is not tested separately.
.FAMILYSET <- c(1:10)[-6]

.key <- function(idx) digest::digest(sort(as.integer(idx)), algo = "xxhash64")
.new_cache <- function() { e <- new.env(); e$fit <- new.env(); e$dist <- new.env(); e }

## Component fit on the CPIT pseudo-observations of a group (no cluster-specific marginal transformation), cached by group.
.fit_bicop <- function(idx, d, cache = NULL, familyset = .FAMILYSET) {
  k <- .key(idx)
  if (!is.null(cache) && !is.null(cache$fit[[k]])) return(cache$fit[[k]])
  u1 <- pmin(pmax(d$w1[idx], 1e-8), 1 - 1e-8); u2 <- pmin(pmax(d$w2[idx], 1e-8), 1 - 1e-8)
  f <- VineCopula::BiCopSelect(u1, u2, familyset = familyset, selectioncrit = "AIC", indeptest = FALSE)
  f <- list(family = f$family, par = f$par, par2 = f$par2, familyname = f$familyname)
  if (!is.null(cache)) cache$fit[[k]] <- f
  f
}

## Points (margin 1, margin 2, weight) of the anchor-set local copula C_h(. | S) on the sample d:
## weights averaged over anchors, each anchor normalized separately (Section 4.1).
.local_multi_points <- function(S_idx, d, h) {
  K <- .kernel_V(.Vmat(d), .Vmat(d)[S_idx, , drop = FALSE], h)
  m <- colSums(K); if (any(m == 0)) stop("Anchor with an empty kernel window.")
  w <- rowMeans(sweep(K, 2, m, "/")); w <- w / sum(w)
  wecdf <- function(z) { o <- order(z); zs <- z[o]; ends <- c(which(diff(zs) != 0), length(z))
    cu <- pmin(1, cumsum(w[o])); F <- numeric(length(z)); F[o] <- rep(cu[ends], diff(c(0L, ends))); F }
  P <- cbind(wecdf(d$w1), wecdf(d$w2), w)
  P[w > 0, , drop = FALSE]
}

#' Copula-guided absorption of immature groups
#'
#' Sequential absorption of Section 4.3: at each step the immature group \eqn{a} and mature group \eqn{b}
#' with the smallest cost \eqn{d_2(C_h(\cdot\mid S_a), \hat C^{pool}_{ab})} are merged, where
#' \eqn{\hat C^{pool}_{ab}} is the component fitted to the pooled CPITs of both groups. Ties favor the larger
#' immature group, then the larger receiving group, then the group names.
#'
#' @param groups Named list of index vectors (a raw partition, see \code{\link{ccm_raw_groups}}).
#' @param data A \code{ccm_data} object (the sample on which the groups are defined).
#' @param h Bandwidth.
#' @param m_min Minimum component size.
#' @param ctx Quadrature context (internal; created if \code{NULL}).
#' @param cache Internal cache of fits and costs (created if \code{NULL}).
#' @return The list of mature groups, with attribute \code{n_absorptions}.
#' @export
ccm_absorb <- function(groups, data, h, m_min = 20L, ctx = NULL, cache = NULL) {
  data <- .as_internal(data); if (is.null(ctx)) ctx <- make_ctx(512); if (is.null(cache)) cache <- .new_cache()
  n_abs <- 0L
  repeat {
    sz <- vapply(groups, length, 1L)
    mat <- names(groups)[sz >= m_min]; imm <- names(groups)[sz < m_min]
    if (!length(imm)) break
    if (!length(mat)) stop("No mature group.")
    rows <- list()
    for (s in imm) {
      Sidx <- groups[[s]]; sk <- .key(Sidx); prep <- NULL
      for (mg in mat) {
        Cidx <- c(groups[[mg]], Sidx); dk <- paste(sk, .key(Cidx))
        dd <- cache$dist[[dk]]
        if (is.null(dd)) {
          if (is.null(prep)) {
            P <- .local_multi_points(Sidx, data, h)
            prep <- list(P = P, sq = step_square(P), L1 = make_L(P[, 1], ctx$N, ctx$Q), L2 = make_L(P[, 2], ctx$N, ctx$Q))
          }
          tab <- cop_table(.fit_bicop(Cidx, data, cache), ctx)
          cr <- sum(prep$P[, 3] * G_at_L(tab, prep$L1, prep$L2))
          dd <- sqrt(max(prep$sq - 2 * cr + tab$I2, 0))
          cache$dist[[dk]] <- dd
        }
        rows[[length(rows) + 1L]] <- data.frame(imm = s, mat = mg, n_imm = length(Sidx), n_mat = length(groups[[mg]]), d = dd, stringsAsFactors = FALSE)
      }
    }
    pr <- do.call(rbind, rows)
    b <- pr[order(pr$d, -pr$n_imm, -pr$n_mat, pr$imm, pr$mat)[1], ]
    groups[[b$mat]] <- c(groups[[b$mat]], groups[[b$imm]]); groups[[b$imm]] <- NULL
    n_abs <- n_abs + 1L
  }
  attr(groups, "n_absorptions") <- n_abs
  groups
}
