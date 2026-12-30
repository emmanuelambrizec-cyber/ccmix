## Evaluating a fitted conditional-copula mixture C-hat(. | v) = sum_l lambda_l(v) C_l at new conditioning values.
## These functions are the building blocks for using the estimator inside a vine (h-functions and their inverses).

.as_V <- function(V, p) { V <- as.matrix(V); if (p == 1 && ncol(V) != 1) V <- matrix(V, ncol = 1); if (ncol(V) != p) stop("V must have p = ", p, " columns."); V }
.clamp <- function(u) pmin(pmax(u, 1e-10), 1 - 1e-10)

#' Mixture weights at new conditioning values
#'
#' \eqn{\lambda^{\hat\tau}_\ell(v)}, \eqn{\ell=1,\ldots,k}, of a fitted model at the rows of \code{V}.
#' Requires the dissimilarities between \code{V} and the training observations, computed here unless
#' \code{Dx} is supplied.
#'
#' @param model A \code{ccm_model}.
#' @param V Matrix (m x p) of conditioning values, or a vector when p = 1.
#' @param Dx Optional m x n matrix of dissimilarities to the training observations.
#' @param cores Cores for the dissimilarities.
#' @return m x k matrix of weights.
#' @export
ccm_weights <- function(model, V, Dx = NULL, cores = 1L) {
  V <- .as_V(V, .p_of(model$data))
  if (is.null(Dx)) Dx <- .dissim_cross(model$data, model$h, V, cores)
  ccm_ball_weights(Dx, model$lab, model$k, model$tau)
}
.lam <- function(model, V, lambda, cores) {
  if (!is.null(lambda)) return(as.matrix(lambda))
  ccm_weights(model, V, cores = cores)
}
## Evaluate a component function f(u1, u2, family, par, par2) for every component; returns m x k.
.comp_eval <- function(model, W, f) {
  W <- matrix(.clamp(as.matrix(W)), ncol = 2)
  sapply(seq_len(model$k), function(l) f(W[, 1], W[, 2], model$fits$family[l], model$fits$par[l], model$fits$par2[l]))
}
.recycle <- function(W, V) { W <- matrix(as.matrix(W), ncol = 2); m <- max(nrow(W), nrow(V))
  list(W = W[rep_len(seq_len(nrow(W)), m), , drop = FALSE], i = rep_len(seq_len(nrow(V)), m)) }

#' Conditional copula: distribution function, density, h-functions and simulation
#'
#' \code{ccm_cdf} and \code{ccm_pdf} evaluate \eqn{\hat C(w\mid v)} and its density at the rows of
#' \code{W}, each with the conditioning value in the matching row of \code{V} (rows are recycled).
#' \code{ccm_hfunc} returns the h-function: with \code{cond = 1}, \eqn{\partial \hat C(w_1,w_2\mid v)/\partial w_1
#' = P(W_2\le w_2\mid W_1=w_1, v)}; with \code{cond = 2}, the derivative in \eqn{w_2}. Because the weights do not
#' depend on \eqn{w}, the h-function of the mixture is the weighted sum of the component h-functions.
#' \code{ccm_hinv} inverts it in the free argument by bisection. \code{ccm_simulate} draws one pair per row of
#' \code{V}. These are the operations needed to use \eqn{\hat C(\cdot\mid v)} as a pair-copula in a vine.
#'
#' @param model A \code{ccm_model}.
#' @param W Matrix (m x 2) of copula arguments.
#' @param V Matrix of conditioning values (rows matched with \code{W}).
#' @param lambda Optional precomputed weights at \code{V} (from \code{\link{ccm_weights}}).
#' @param cond Conditioning argument of the h-function (1 or 2).
#' @param cores Cores for the dissimilarities.
#' @return A numeric vector (\code{ccm_simulate}: an m x 2 matrix).
#' @name ccm_evaluate
NULL

#' @rdname ccm_evaluate
#' @export
ccm_cdf <- function(model, W, V, lambda = NULL, cores = 1L) {
  V <- .as_V(V, .p_of(model$data)); L <- .lam(model, V, lambda, cores); r <- .recycle(W, V)
  Cm <- .comp_eval(model, r$W, function(a, b, f, p1, p2) VineCopula::BiCopCDF(a, b, f, p1, p2))
  rowSums(matrix(Cm, ncol = model$k) * L[r$i, , drop = FALSE])
}
#' @rdname ccm_evaluate
#' @export
ccm_pdf <- function(model, W, V, lambda = NULL, cores = 1L) {
  V <- .as_V(V, .p_of(model$data)); L <- .lam(model, V, lambda, cores); r <- .recycle(W, V)
  Cm <- .comp_eval(model, r$W, function(a, b, f, p1, p2) VineCopula::BiCopPDF(a, b, f, p1, p2))
  rowSums(matrix(Cm, ncol = model$k) * L[r$i, , drop = FALSE])
}
#' @rdname ccm_evaluate
#' @export
ccm_hfunc <- function(model, W, V, cond = 1L, lambda = NULL, cores = 1L) {
  V <- .as_V(V, .p_of(model$data)); L <- .lam(model, V, lambda, cores); r <- .recycle(W, V)
  hf <- if (cond == 1L) VineCopula::BiCopHfunc1 else VineCopula::BiCopHfunc2
  Cm <- .comp_eval(model, r$W, function(a, b, f, p1, p2) hf(a, b, f, p1, p2))
  rowSums(matrix(Cm, ncol = model$k) * L[r$i, , drop = FALSE])
}
#' @rdname ccm_evaluate
#' @param u Probabilities to invert (the value of the h-function).
#' @param wc Value of the conditioning argument \eqn{w_{cond}}.
#' @param tol Bisection tolerance.
#' @export
ccm_hinv <- function(model, u, wc, V, cond = 1L, lambda = NULL, tol = 1e-10, cores = 1L) {
  V <- .as_V(V, .p_of(model$data)); L <- .lam(model, V, lambda, cores)
  m <- max(length(u), length(wc), nrow(V)); u <- rep_len(u, m); wc <- rep_len(wc, m); i <- rep_len(seq_len(nrow(V)), m)
  lo <- rep(0, m); hi <- rep(1, m)
  for (it in seq_len(ceiling(log2(1 / tol)))) {
    mid <- (lo + hi) / 2
    W <- if (cond == 1L) cbind(wc, mid) else cbind(mid, wc)
    up <- ccm_hfunc(model, W, V[i, , drop = FALSE], cond, lambda = L[i, , drop = FALSE]) < u
    lo[up] <- mid[up]; hi[!up] <- mid[!up]
  }
  (lo + hi) / 2
}
#' @rdname ccm_evaluate
#' @param seed Optional seed.
#' @export
ccm_simulate <- function(model, V, lambda = NULL, seed = NULL, cores = 1L) {
  if (!is.null(seed)) set.seed(seed)
  V <- .as_V(V, .p_of(model$data)); L <- .lam(model, V, lambda, cores); m <- nrow(V)
  comp <- vapply(seq_len(m), function(t) sample.int(model$k, 1L, prob = L[t, ]), 1L)
  out <- matrix(NA_real_, m, 2)
  for (l in unique(comp)) { ii <- which(comp == l)
    out[ii, ] <- VineCopula::BiCopSim(length(ii), model$fits$family[l], model$fits$par[l], model$fits$par2[l]) }
  colnames(out) <- c("w1", "w2"); out
}

## Spearman's rho of the components by quadrature (12 int C - 3), cached in the model object when computed by ccm_final().
.rho_of_tab <- function(tb, ctx) 12 * drop(crossprod(ctx$q0, tb$C %*% ctx$q0)) - 3
.component_rho <- function(model, N = 512L) {
  if (!is.null(model$rhoS)) return(model$rhoS)
  ctx <- make_ctx(N)
  vapply(seq_len(model$k), function(l) .rho_of_tab(cop_table(as.list(model$fits[l, c("family", "par", "par2")]), ctx), ctx), 1)
}

#' Fitted conditional Spearman's rho
#'
#' \eqn{\hat\rho_S(v)=\sum_\ell\lambda_\ell(v)\rho_S(\hat C_\ell)}: Spearman's rho is linear in the copula,
#' so the rho of the mixture is the weighted sum of the components' rhos.
#' @inheritParams ccm_weights
#' @param lambda Optional precomputed weights at \code{V}.
#' @return Numeric vector.
#' @export
ccm_rho <- function(model, V, lambda = NULL, cores = 1L) {
  V <- .as_V(V, .p_of(model$data)); L <- .lam(model, V, lambda, cores)
  drop(L %*% .component_rho(model))
}
