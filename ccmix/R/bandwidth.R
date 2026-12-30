## Bandwidth calibration (Section 3): proper rule (cross-validated Brier score) and heuristic rule
## (stability and locality of conditional Spearman's rho), each applied within every training set; the selected
## bandwidth is the median over training sets.

#' Control settings of the procedure
#'
#' Defaults are those of the article, common to all simulation settings and to the exoplanet illustration.
#' @param B_rho,kappa,m0,gamma0 Heuristic rule: number of subsamples, subsampling fraction, minimum effective
#'   local size and support fraction.
#' @param inner_Q,inner_R Proper rule: inner folds and independent inner splits.
#' @param m_min,k0_max Minimum component size and largest raw resolution.
#' @param alpha,B_star Level and bootstrap draws of the confidence set.
#' @param N_disp Quadrature size for the dispersion Gram matrices.
#' @return A list.
#' @export
ccm_control <- function(B_rho = 100L, kappa = 0.8, m0 = 25L, gamma0 = 0.95, inner_Q = 5L, inner_R = 10L,
                        m_min = 20L, k0_max = 60L, alpha = 0.10, B_star = 5000L, N_disp = 128L)
  list(B_rho = B_rho, kappa = kappa, m0 = m0, gamma0 = gamma0, inner_Q = inner_Q, inner_R = inner_R,
       m_min = m_min, k0_max = k0_max, alpha = alpha, B_star = B_star, N_disp = N_disp)

## Integrated Brier score (eq. local-brier-method) of the local copulas at the observations 'cols' of d,
## each estimated from the rows flagged in the matching column of 'keep'.
.brier_eval <- function(d, h, cols, keep) {
  S <- .dissim_setup(d, h); storage.mode(keep) <- "integer"
  cpp_brier_local(S$K, as.integer(cols), keep, d$w1[cols], d$w2[cols], S$mx$order, S$mx$ends, S$my$order, S$my$ends)
}
## Proper rule on one training set d at bandwidth h: mean Brier over the observations, averaged over the inner splits.
.brier_cv_h <- function(d, h, splits, inner_Q) {
  nq <- nrow(d); s <- numeric(nq)
  for (fdd in splits) for (t in seq_len(inner_Q)) { te <- which(fdd == t)
    s[te] <- s[te] + .brier_eval(d, h, te, matrix(as.integer(fdd != t), nq, length(te))) / length(splits) }
  mean(s)
}
## Heuristic rule on one training set d at bandwidth h: c(h, R(h), Delta(h), |A_h| / n_tr).
.rho_metrics <- function(d, h, subs, m0) {
  x <- d$w1; y <- d$w2; V <- .Vmat(d); p <- ncol(V)
  if (p >= 2) { u <- V; anchors <- u[do.call(order, as.data.frame(u)), , drop = FALSE] } else { u <- V[, 1]; anchors <- u[order(u)] }
  fh <- .curve_h(x, y, u, anchors, h, m0); B <- length(subs); sr <- matrix(NA, B, nrow(d)); sw <- matrix(FALSE, B, nrow(d))
  for (b in seq_len(B)) { ii <- subs[[b]]; s <- .curve_h(x[ii], y[ii], if (p >= 2) u[ii, , drop = FALSE] else u[ii], anchors, h, m0); sr[b, ] <- s$rho; sw[b, ] <- s$ok }
  com <- fh$ok & colSums(sw) == B
  if (!any(com)) c(h, NA, NA, 0) else c(h, mean(apply(sr[, com, drop = FALSE], 2, stats::var)), sqrt(mean((fh$rho[com] - stats::cor(rank(x), rank(y)))^2)), mean(com))
}
## Trade-off selection: argmax over admissible h of (1 - R* - L*)_+, ties to the smaller h.
.pick_rho <- function(tab, gamma0) {
  m <- tab[!is.na(tab$R) & tab$frac >= gamma0, ]
  if (nrow(m) < 3) return(list(h = NA_real_, table = m))
  m$Rs <- (m$R - min(m$R)) / diff(range(m$R)); m$Ls <- 1 - (m$Delta - min(m$Delta)) / diff(range(m$Delta))
  m$score <- pmax(0, 1 - m$Rs - m$Ls) / sqrt(2)
  list(h = m$h[which.max(m$score)], table = m)
}

#' Bandwidth selection
#'
#' Applies a bandwidth rule within each training set \eqn{I_q^{tr}} of the folds and returns the median of the
#' \eqn{Q} selections (Section 3.5). The held-out folds are not used.
#' \describe{
#'  \item{\code{rule = "brier"}}{Proper rule (Section 3.3): minimizes the integrated Brier score of the local
#'   copulas over \code{inner_Q} inner folds, averaged over \code{inner_R} independent inner splits.}
#'  \item{\code{rule = "rho"}}{Heuristic rule (Section 3.4): over admissible bandwidths, maximizes
#'   \eqn{\{1-R^*(h)-L^*(h)\}_+}, where \eqn{R} is the subsampling variance of the kernel conditional Spearman's
#'   rho and \eqn{L^*=1-\Delta^*}, with \eqn{\Delta} its RMS departure from the partial-copula concordance.}
#' }
#' Seeds: subsamples of training set \eqn{q} use \code{seed + 10 + q}; inner splits use \code{seed + 20 + q}.
#'
#' Cost (one core): the heuristic rule is of the order of 25 s per bandwidth and training set at
#' \eqn{n_{tr}=1200}, the proper rule about 15 s; there are 246 (p = 1) or 349 (p = 2) bandwidths.
#' Use \code{cores}.
#'
#' @param data A \code{ccm_data} object.
#' @param folds Fold labels (see \code{\link{ccm_folds}}).
#' @param rule \code{"rho"} or \code{"brier"}.
#' @param grid Bandwidth grid (default \code{\link{ccm_h_grid}}).
#' @param seed Base seed.
#' @param control See \code{\link{ccm_control}}.
#' @param cores Cores (parallel over bandwidths).
#' @param verbose Print progress.
#' @return An object of class \code{ccm_bandwidth}: \code{h} (the median), \code{h_folds}, and the curves of
#'   each training set.
#' @export
ccm_bandwidth <- function(data, folds, rule = c("rho", "brier"), grid = NULL, seed = 1L, control = ccm_control(),
                          cores = 1L, verbose = TRUE) {
  rule <- match.arg(rule); data <- .as_internal(data); p <- .p_of(data); if (is.null(grid)) grid <- ccm_h_grid(p)
  Q <- max(folds); curves <- vector("list", Q); hq <- rep(NA_real_, Q)
  for (q in seq_len(Q)) {
    d <- .sub(data, which(folds != q)); nq <- nrow(d); t0 <- proc.time()[3]
    if (rule == "rho") {
      set.seed(seed + 10L + q); subs <- replicate(control$B_rho, sample.int(nq, floor(control$kappa * nq)), simplify = FALSE)
      v <- .plapply(grid, function(h) .rho_metrics(d, h, subs, control$m0), cores = cores)
      tab <- as.data.frame(do.call(rbind, v)); names(tab) <- c("h", "R", "Delta", "frac")
      pk <- .pick_rho(tab, control$gamma0); hq[q] <- pk$h; curves[[q]] <- list(metrics = tab, admissible = pk$table)
    } else {
      set.seed(seed + 20L + q); splits <- replicate(control$inner_R, sample(rep(seq_len(control$inner_Q), length.out = nq)), simplify = FALSE)
      v <- unlist(.plapply(grid, function(h) .brier_cv_h(d, h, splits, control$inner_Q), cores = cores))
      hq[q] <- grid[which.min(v)]; curves[[q]] <- data.frame(h = grid, brier = v)
    }
    if (verbose) message(sprintf("  bandwidth (%s), training set %d: h = %.3f  [%.0f s]", rule, q, hq[q], proc.time()[3] - t0))
  }
  h <- if (anyNA(hq)) NA_real_ else stats::median(hq)
  if (!is.na(h) && (h <= min(grid) + 1e-9 || h >= max(grid) - 1e-9)) warning("The selected bandwidth lies on the boundary of the grid.")
  structure(list(rule = rule, h = h, h_folds = hq, curves = curves, grid = grid, seed = seed, control = control), class = "ccm_bandwidth")
}

#' @export
print.ccm_bandwidth <- function(x, ...) {
  cat(sprintf("Bandwidth, %s rule: h = %.3f (median over %d training sets: %s)\n",
              if (x$rule == "rho") "heuristic (rho)" else "proper (Brier)", x$h, length(x$h_folds), paste(sprintf("%.3f", x$h_folds), collapse = ", ")))
  invisible(x)
}
