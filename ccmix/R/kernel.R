## Kernel localization (Section 3 of the article): radial Epanechnikov kernel, weighted margins,
## kernel conditional Spearman's rho, and the candidate-copula dissimilarity (Section 4.1).

## Internal data layout: a data frame with columns w1, w2 (CPIT pseudo-observations) and v1, ..., vp
## (conditioning values in [0,1]^p). See ccm_data().
.Vmat <- function(d) as.matrix(d[, grep("^v[0-9]+$", names(d)), drop = FALSE])

## Raw radial Epanechnikov kernel (1 - ||u||^2 / h^2)_+ ; its constant cancels in the normalized weights.
## Rows = observations, columns = anchors. For p = 1 the expression (u / h)^2 is kept as in the validated code.
.kernel_raw1 <- function(u, anchors, h) pmax(1 - (outer(u, anchors, "-") / h)^2, 0)
.kernel_V <- function(V, A, h) {
  V <- as.matrix(V); A <- as.matrix(A); stopifnot(ncol(V) == ncol(A))
  if (ncol(V) == 1L) return(.kernel_raw1(V[, 1], A[, 1], h))
  d2 <- 0; for (q in seq_len(ncol(V))) d2 <- d2 + outer(V[, q], A[, q], "-")^2
  pmax(1 - d2 / h^2, 0)
}

## Cached sort order of a margin and the ends of its blocks of ties (0-based for C++).
.margin_order <- function(x) {
  o <- order(x)
  list(order = as.integer(o - 1L), ends = as.integer(c(which(diff(x[o]) != 0), length(x))))
}

## Input shared by the C++ routines: kernel matrix with rows = training observations and columns = anchors
## (the training observations first, then the evaluation points), plus the margin orders of the training CPITs.
.dissim_setup <- function(dtr, h, Vnew = NULL) {
  anchors <- rbind(.Vmat(dtr), if (!is.null(Vnew)) as.matrix(Vnew))
  list(K = .kernel_V(.Vmat(dtr), anchors, h), mx = .margin_order(dtr$w1), my = .margin_order(dtr$w2),
       n_tr = nrow(dtr), n_te = if (is.null(Vnew)) 0L else nrow(as.matrix(Vnew)), h = h)
}

## Parallel lapply: forked workers on Unix-alikes, sequential elsewhere. Errors in workers are raised.
.plapply <- function(X, FUN, cores = 1L, ...) {
  if (cores > 1L && .Platform$OS.type == "unix" && length(X) > 1L) {
    r <- parallel::mclapply(X, FUN, ..., mc.cores = min(cores, length(X)), mc.preschedule = FALSE)
    bad <- vapply(r, function(z) inherits(z, "try-error") || is.null(z), TRUE)
    if (any(bad)) stop(sum(bad), " parallel task(s) failed: ",
                       paste(unique(vapply(r[bad], function(z) if (is.null(z)) "NULL result (worker killed, possibly out of memory)" else as.character(z), "")), collapse = " | "))
    r
  } else lapply(X, FUN, ...)
}

## D-hat for the anchor pairs in the columns of P (indices into the anchor columns of S$K), in blocks of 'blk' pairs.
.dissim_pairs <- function(S, P, cores = 1L, blk = 20000L) {
  storage.mode(P) <- "integer"
  idx <- split(seq_len(ncol(P)), ceiling(seq_len(ncol(P)) / blk))
  r <- .plapply(idx, function(ii) cpp_dissim_pairs(S$K, P[, ii, drop = FALSE], matrix(0L, 2, length(ii)),
                                                   S$mx$order, S$mx$ends, S$my$order, S$my$ends)[, "Dstar"], cores = cores)
  unlist(r, use.names = FALSE)
}

#' Candidate-copula dissimilarity
#'
#' Computes the empirical candidate-copula dissimilarity
#' \eqn{\hat D(v,u)=\max_{y\in\{v,u\}} d_2(C_h(\cdot\mid y), C_h(\cdot\mid\{v,u\}))}
#' (Section 4.1 of the article) between all pairs of observations of \code{data}, and optionally between
#' new conditioning values and the observations. The local and biconditional copulas are the full-sample
#' kernel estimators at bandwidth \code{h}; the \eqn{L^2} distances between these step functions are computed
#' exactly in C++.
#'
#' Cost: \eqn{n(n-1)/2 + mn} pairs, each \eqn{O(n\log n)}. For \eqn{n = 1500} this is of the order of
#' 20--30 core-minutes; use \code{cores}.
#'
#' @param data A \code{ccm_data} object (see \code{\link{ccm_data}}).
#' @param h Bandwidth.
#' @param Vnew Optional matrix (m x p) of new conditioning values.
#' @param cores Number of cores (forked processes; Unix-alikes only).
#' @return A list with \code{D} (n x n, symmetric) and, if \code{Vnew} is given, \code{Dx} (m x n).
#' @export
ccm_dissimilarity <- function(data, h, Vnew = NULL, cores = 1L) {
  data <- .as_internal(data)
  if (!is.null(Vnew)) { Vnew <- as.matrix(Vnew); if (ncol(Vnew) != ncol(.Vmat(data))) stop("Vnew must have p = ", ncol(.Vmat(data)), " columns.") }
  S <- .dissim_setup(data, h, Vnew); n <- S$n_tr; m <- S$n_te
  ij <- which(upper.tri(matrix(0, n, n)), arr.ind = TRUE)
  P <- rbind(ij[, 1], ij[, 2])
  if (m > 0) { g <- expand.grid(i = seq_len(n), t = seq_len(m)); P <- cbind(P, rbind(n + g$t, g$i)) }
  d <- .dissim_pairs(S, P, cores); np <- nrow(ij)
  D <- matrix(0, n, n); D[ij] <- d[seq_len(np)]; D <- D + t(D)
  out <- list(D = D, h = h)
  if (m > 0) out$Dx <- matrix(d[-seq_len(np)], nrow = m, ncol = n, byrow = TRUE)
  out
}

## ---------------- kernel conditional Spearman's rho (Section 3.4) ----------------
## Weighted Spearman correlation (weighted mid-ranks, then weighted Pearson), as in wCorr::weightedCorr(method = "Spearman"),
## vectorized over the columns of Wm (normalized kernel weights, n x M).
.wspearman_mat <- function(x, y, Wm) {
  ox <- order(x); oy <- order(y)
  Rx <- apply(Wm[ox, , drop = FALSE], 2, function(w) cumsum(w) - w / 2)[order(ox), , drop = FALSE]
  Ry <- apply(Wm[oy, , drop = FALSE], 2, function(w) cumsum(w) - w / 2)[order(oy), , drop = FALSE]
  mx <- colSums(Wm * Rx); my <- colSums(Wm * Ry)
  Rx <- sweep(Rx, 2, mx); Ry <- sweep(Ry, 2, my)
  colSums(Wm * Rx * Ry) / sqrt(colSums(Wm * Rx^2) * colSums(Wm * Ry^2))
}
## Normalized kernel weights (columns = anchors); empty windows get uniform weights and are flagged.
.kw <- function(u, anchors, h) {
  K <- if (is.null(dim(u))) pmax(1 - (outer(u, anchors, "-") / h)^2, 0) else {
    d2 <- 0; for (q in seq_len(ncol(u))) d2 <- d2 + outer(u[, q], anchors[, q], "-")^2; pmax(1 - d2 / h^2, 0) }
  m <- colSums(K)
  W <- sweep(K, 2, ifelse(m == 0, 1, m), "/"); W[, m == 0] <- 1 / NROW(u)
  attr(W, "empty") <- m == 0; W
}
## rho_{S,h} at the anchors and the anchors with effective size >= min_neff.
.curve_h <- function(x, y, u, anchors, h, min_neff = 25) {
  W <- .kw(u, anchors, h); neff <- 1 / colSums(W^2); ok <- !attr(W, "empty") & neff >= min_neff
  rho <- rep(NA_real_, NCOL(W)); if (any(ok)) rho[ok] <- .wspearman_mat(x, y, W[, ok, drop = FALSE])
  list(rho = rho, ok = ok, neff = neff)
}

#' Kernel conditional Spearman's rho (nonparametric reference)
#'
#' The reference \eqn{\tilde\rho_S(v)=\rho_{S,h}(v)} of Section 3.5: weighted Spearman correlation of the
#' CPIT pairs with radial Epanechnikov weights at bandwidth \code{h}, computed from the full working pseudo-sample.
#' Values at anchors whose effective local sample size is below \code{min_neff} are returned as \code{NA}.
#'
#' @param data A \code{ccm_data} object.
#' @param h Bandwidth (typically the selected one).
#' @param at Matrix (or vector, for p = 1) of conditioning values at which to evaluate.
#' @param min_neff Minimum effective local sample size.
#' @return A data frame with the evaluation points, \code{rho} and \code{neff}.
#' @export
ccm_rho_reference <- function(data, h, at, min_neff = 25) {
  data <- .as_internal(data); V <- .Vmat(data); p <- ncol(V)
  A <- as.matrix(at); if (ncol(A) != p) stop("'at' must have p = ", p, " columns.")
  cr <- if (p == 1) .curve_h(data$w1, data$w2, V[, 1], A[, 1], h, min_neff) else .curve_h(data$w1, data$w2, V, A, h, min_neff)
  out <- as.data.frame(A); names(out) <- paste0("v", seq_len(p)); out$rho <- cr$rho; out$neff <- cr$neff; out
}

## Cross dissimilarities only (m new conditioning values x n observations), without the n x n block.
.dissim_cross <- function(data, h, Vnew, cores = 1L) {
  Vnew <- as.matrix(Vnew); S <- .dissim_setup(data, h, Vnew); n <- S$n_tr; m <- S$n_te
  g <- expand.grid(i = seq_len(n), t = seq_len(m))
  d <- .dissim_pairs(S, rbind(n + g$t, g$i), cores)
  matrix(d, nrow = m, ncol = n, byrow = TRUE)
}
