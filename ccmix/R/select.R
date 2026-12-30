## Confidence set of resolutions (Section 5.3) and selection by between-fold dispersion (Section 5.4).

#' Cross-validation with confidence
#'
#' Confidence set of Lei (2020, JASA 115, 1978-1997) for the candidate with the smallest expected held-out loss. For each
#' candidate \eqn{k}, \eqn{T_k=\max_{k'\ne k}\sqrt n\,\bar\xi(k,k')/\mathrm{sd}(k,k')}, with null distribution by
#' the Gaussian multiplier bootstrap, differences centered within each fold and common multipliers.
#'
#' @param L n x M matrix of held-out losses (columns = candidates).
#' @param fold Fold label of each row.
#' @param B Bootstrap draws.
#' @param seed Seed.
#' @return Vector of p-values.
#' @export
ccm_cvc <- function(L, fold, B = 5000L, seed = 1L) {
  set.seed(seed); n <- nrow(L); M <- ncol(L); Z <- matrix(stats::rnorm(n * B), n, B); p <- numeric(M)
  for (m in 1:M) { o <- setdiff(1:M, m); X <- L[, m] - L[, o, drop = FALSE]
    mu <- colMeans(X); s <- apply(X, 2, stats::sd); s[s == 0] <- Inf
    Tm <- max(sqrt(n) * mu / s)
    Xc <- X; for (v in unique(fold)) { i <- fold == v; Xc[i, ] <- sweep(X[i, , drop = FALSE], 2, colMeans(X[i, , drop = FALSE])) }
    Tb <- apply(crossprod(Z, sweep(Xc, 2, s, "/")) / sqrt(n), 1, max)
    p[m] <- mean(Tb >= Tm) }
  p
}

#' Selection of the structural resolution
#'
#' From an out-of-fold evaluation: the compared resolutions \eqn{K_{cv}} (available in every training set,
#' \eqn{k\ge2}), the level-\eqn{\alpha} confidence set \eqn{\hat A} on the held-out log score, the between-fold
#' dispersion \eqn{\mathrm{Disp}(k)} (eq. dispersion-method, cross Gram matrices on an \code{N_disp} quadrature),
#' \eqn{k_{sel}=\arg\min_{k\in\hat A}\mathrm{Disp}(k)} and the parsimonious \eqn{k_{ps}} (one-standard-error
#' rule over the pairs of folds). With a truth, also \eqn{\bar R(k)} and the oracle resolution \eqn{k^\circ}.
#'
#' @param cv A \code{ccm_cv} object.
#' @param seed Seed of the multiplier bootstrap.
#' @param control See \code{\link{ccm_control}} (uses \code{alpha}, \code{B_star}, \code{N_disp}).
#' @return An object of class \code{ccm_selection}.
#' @export
ccm_select <- function(cv, seed = 1L, control = cv$control) {
  Fo <- cv$fold; n <- cv$n; Q <- length(Fo)
  Ks <- sort(Reduce(intersect, lapply(Fo, function(o) sapply(o$res, `[[`, "k")))); Ks <- Ks[Ks >= 2]
  if (!length(Ks)) stop("No resolution k >= 2 is available in every training set (sample too small for m_min?).")
  if (length(Ks) == 1) warning(sprintf("Only k = %d is available in every training set; it is selected without comparison.", Ks))
  fold <- integer(n); for (o in Fo) fold[o$te] <- o$q
  col <- function(nm) sapply(Ks, function(K) { v <- numeric(n); for (o in Fo) v[o$te] <- o$res[[paste0("k", K)]][[nm]]; v })
  LS <- col("LS_te"); BS <- col("BS_te"); RR <- if (cv$truth) col("R_te") else NULL
  pv <- if (length(Ks) > 1) ccm_cvc(LS, fold, B = control$B_star, seed = seed) else 1; inA <- pv > control$alpha
  ctxd <- make_ctx(control$N_disp)
  tabs_of <- function(fits) lapply(seq_len(nrow(fits)), function(l) cop_table(as.list(fits[l, c("family", "par", "par2")]), ctxd))
  cg <- function(A, B) outer(seq_along(A), seq_along(B), Vectorize(function(i, j) drop(crossprod(ctxd$q0, (A[[i]]$C * B[[j]]$C) %*% ctxd$q0))))
  PR <- utils::combn(Q, 2)
  M <- sapply(Ks, function(K) { R <- lapply(Fo, function(o) o$res[[paste0("k", K)]]); Tb <- lapply(R, function(z) tabs_of(z$fits))
    sapply(seq_len(ncol(PR)), function(j) { a1 <- PR[1, j]; a2 <- PR[2, j]; Lf <- R[[a1]]$lambda; Lg <- R[[a2]]$lambda
      mean(pmax(rowSums((Lf %*% cg(Tb[[a1]], Tb[[a1]])) * Lf) + rowSums((Lg %*% cg(Tb[[a2]], Tb[[a2]])) * Lg) - 2 * rowSums((Lf %*% cg(Tb[[a1]], Tb[[a2]])) * Lg), 0)) }) })
  if (is.null(dim(M))) M <- matrix(M, ncol = length(Ks))
  colnames(M) <- paste0("k", Ks)
  disp <- colMeans(M); w <- which(inA); j0 <- w[which.min(disp[w])]
  ok <- vapply(w, function(j) { d <- M[, j] - M[, j0]; j == j0 || mean(d) <= stats::sd(d) / sqrt(nrow(M)) }, TRUE); j1 <- min(w[ok])
  out <- list(h = cv$h, Ks = Ks, fold = fold, LS = LS, BS = BS, p = pv, inA = inA, M = M, disp = disp,
              k_sel = Ks[j0], k_ps = Ks[j1], alpha = control$alpha)
  if (!is.null(RR)) { Rbar <- colMeans(RR); out$R <- RR; out$Rbar <- Rbar; out$k_oracle <- Ks[which.min(Rbar)] }
  structure(out, class = "ccm_selection")
}

#' @export
print.ccm_selection <- function(x, ...) {
  cat(sprintf("Resolution selection at h = %.3f: K_cv = {%s}, confidence set A = {%s}\n  k_sel = %d (minimum dispersion), k_ps = %d (parsimonious)%s\n",
              x$h, paste(x$Ks, collapse = ","), paste(x$Ks[x$inA], collapse = ","), x$k_sel, x$k_ps,
              if (!is.null(x$k_oracle)) sprintf(", oracle k = %d", x$k_oracle) else ""))
  print(ccm_table_selection(x), row.names = FALSE, digits = 3)
  invisible(x)
}
