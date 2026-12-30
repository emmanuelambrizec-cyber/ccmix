#' Working pseudo-sample
#'
#' Builds the working pseudo-sample \eqn{\{(w_i, v_i)\}_{i=1}^n} of Section 2.1: CPIT pseudo-observations
#' \eqn{w_i = (\hat F_1(x_{1i}\mid z_i), \hat F_2(x_{2i}\mid z_i))} and conditioning values
#' \eqn{v_i = (\hat G_1(z_{1i}), \ldots, \hat G_p(z_{pi}))}. Marginal estimation is an input to the procedure:
#' both \code{W} and \code{V} must already be on \eqn{[0,1]}.
#'
#' @param W n x 2 matrix or data frame of CPIT pseudo-observations.
#' @param V n x p matrix or data frame (or a vector when p = 1) of conditioning values in \eqn{[0,1]^p}.
#' @return An object of class \code{ccm_data}: a data frame with columns \code{w1, w2, v1, ..., vp}.
#' @examples
#' d <- ccm_data(cbind(runif(50), runif(50)), runif(50))
#' @export
ccm_data <- function(W, V) {
  W <- as.matrix(W); V <- as.matrix(V)
  if (ncol(W) != 2) stop("W must have two columns (the CPIT pair).")
  if (nrow(V) != nrow(W)) stop("W and V must have the same number of rows.")
  if (anyNA(W) || anyNA(V)) stop("Missing values are not allowed.")
  if (any(W < 0 | W > 1) || any(V < 0 | V > 1)) stop("W and V must lie in [0, 1]; transform the margins first (Section 2.1).")
  d <- data.frame(w1 = as.numeric(W[, 1]), w2 = as.numeric(W[, 2]))
  for (r in seq_len(ncol(V))) d[[paste0("v", r)]] <- as.numeric(V[, r])
  class(d) <- c("ccm_data", "data.frame"); attr(d, "p") <- ncol(V)
  d
}

.as_internal <- function(data) {
  if (inherits(data, "ccm_data")) return(data)
  if (is.data.frame(data) && all(c("w1", "w2", "v1") %in% names(data))) {
    class(data) <- c("ccm_data", "data.frame"); attr(data, "p") <- length(grep("^v[0-9]+$", names(data))); return(data) }
  stop("'data' must be a ccm_data object (see ccm_data()).")
}
.p_of <- function(data) ncol(.Vmat(data))
.sub <- function(data, idx) { d <- data[idx, , drop = FALSE]; rownames(d) <- NULL; class(d) <- c("ccm_data", "data.frame"); attr(d, "p") <- attr(data, "p"); d }

#' @export
print.ccm_data <- function(x, ...) {
  cat(sprintf("Working pseudo-sample: n = %d, p = %d\n", nrow(x), .p_of(x)))
  print(utils::head(as.data.frame(x)), ...)
  invisible(x)
}

## Hilbert-curve index on [0,1]^2 (standard xy2d algorithm on a 2^ord grid), vectorized.
.hilbert_d <- function(u, v, ord = 10L) {
  N <- 2L^ord; x <- as.integer(pmin(floor(u * N), N - 1)); y <- as.integer(pmin(floor(v * N), N - 1)); d <- numeric(length(x)); s <- N %/% 2L
  while (s >= 1L) { rx <- as.integer(bitwAnd(x, s) > 0); ry <- as.integer(bitwAnd(y, s) > 0); d <- d + as.numeric(s)^2 * bitwXor(3L * rx, ry)
    fl <- ry == 0L & rx == 1L; x[fl] <- N - 1L - x[fl]; y[fl] <- N - 1L - y[fl]
    sw <- ry == 0L; t <- x[sw]; x[sw] <- y[sw]; y[sw] <- t; s <- s %/% 2L }
  d
}

#' Folds stratified in the conditioning variables
#'
#' Splits the observations into \code{Q} folds of nearly equal size (Section 3.1 and Section S1 of the
#' Supplementary Material). The observations are ordered so that consecutive ones have close conditioning
#' values (by \eqn{v} when p = 1, along a Hilbert curve when p = 2); each consecutive block of \code{Q}
#' observations is assigned to the folds by an independent random permutation, and a final incomplete block
#' at random without replacement. For p > 2 the folds are unrestricted random folds (a Hilbert ordering in
#' p dimensions is not implemented yet).
#'
#' @param data A \code{ccm_data} object.
#' @param Q Number of folds.
#' @param seed Random seed.
#' @return Integer vector of fold labels in \code{1:Q}.
#' @export
ccm_folds <- function(data, Q = 5L, seed = 1L) {
  data <- .as_internal(data); n <- nrow(data); p <- .p_of(data); set.seed(seed)
  if (p > 2) { warning("p > 2: unrestricted random folds."); return(sample(rep(seq_len(Q), length.out = n))) }
  o <- if (p == 2) order(.hilbert_d(data$v1, data$v2)) else order(data$v1)
  fd <- integer(n); for (b in split(o, ceiling(seq_along(o) / Q))) fd[b] <- sample(seq_len(Q))[seq_along(b)]
  fd
}
