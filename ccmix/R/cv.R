## Out-of-fold evaluation (Section 5.1-5.2): resolution-indexed estimators on every training set at a common
## bandwidth, evaluated at the held-out pairs.

.save <- function(x, f) { tmp <- paste0(f, ".tmp"); saveRDS(x, tmp); file.rename(tmp, f) }

## Brier score of mixtures at test pairs: int C^2 - 2 sum_l lambda_l G_l(w) + (1 - w1)(1 - w2).
.brier_mixture <- function(tabs, lam, Wte, ctx) {
  M <- gram_param(tabs, ctx); L1 <- make_L(Wte[, 1], ctx$N, ctx$Q); L2 <- make_L(Wte[, 2], ctx$N, ctx$Q)
  g <- matrix(vapply(tabs, function(tb) G_at_L(tb, L1, L2), numeric(nrow(Wte))), ncol = length(tabs))
  rowSums((lam %*% M) * lam) - 2 * rowSums(lam * g) + (1 - Wte[, 1]) * (1 - Wte[, 2])
}

## One fold: all resolutions on the training set; held-out log score, Brier score and (with a truth) true risk;
## weights of every resolution at all n conditioning values (used by the between-fold dispersion).
.cv_fold <- function(data, tr, te, Dtr, Dx, h, control, tau_grid, truth) {
  n <- nrow(data); dtr <- .sub(data, tr); dte <- .sub(data, te)
  R <- ccm_resolutions(dtr, h, D = Dtr, m_min = control$m_min, k0_max = control$k0_max, tau_grid = tau_grid)
  Dall <- matrix(0, n, length(tr)); Dall[tr, ] <- Dtr; Dall[te, ] <- Dx
  ctx <- make_ctx(512); Wte <- cbind(dte$w1, dte$w2); u1 <- .clamp8(dte$w1); u2 <- .clamp8(dte$w2)
  res <- lapply(R, function(m) {
    lam <- ccm_ball_weights(Dall, m$lab, m$k, m$tau); lte <- lam[te, , drop = FALSE]
    tabs <- lapply(seq_len(m$k), function(l) cop_table(as.list(m$fits[l, c("family", "par", "par2")]), ctx))
    dens <- sapply(seq_len(m$k), function(l) VineCopula::BiCopPDF(u1, u2, m$fits$family[l], m$fits$par[l], m$fits$par2[l]))
    list(k = m$k, k0 = m$k0, tau = m$tau, lcpl = m$lcpl, lab = m$lab, sizes = m$sizes, fits = m$fits,
         LS_te = -log(pmax(rowSums(matrix(dens, ncol = m$k) * lte), 1e-300)),
         BS_te = .brier_mixture(tabs, lte, Wte, ctx),
         R_te = if (is.null(truth)) NULL else .risk_tabs(tabs, lte, .Vmat(dte), truth, ctx),
         lambda = round(lam, 6)) })
  names(res) <- paste0("k", sapply(res, function(z) z$k))
  list(tr = tr, te = te, path = attr(R, "path"), res = res)
}
.clamp8 <- function(u) pmin(pmax(u, 1e-8), 1 - 1e-8)

#' Out-of-fold evaluation of the resolution-indexed estimators
#'
#' For each fold \eqn{q}, builds \eqn{\hat C^{(q)}_{[k]}} for every available \eqn{k} on the training set at
#' the common bandwidth \code{h}, and evaluates at the held-out pairs the log score (eq. log-score-method), the
#' integrated Brier score and, when a \code{truth} is supplied (simulations), the true risk \eqn{R_i(k)}
#' (eq. cv-risk-method). The weights of each fold-wise estimator are stored at all \eqn{n} conditioning values
#' for the between-fold dispersion.
#'
#' @param data A \code{ccm_data} object.
#' @param folds Fold labels.
#' @param h Bandwidth.
#' @param control See \code{\link{ccm_control}}.
#' @param tau_grid Radius grid.
#' @param truth Optional \code{ccm_truth}.
#' @param cores Cores: dissimilarities use all of them; the fold-wise fits run in parallel over folds.
#' @param dir Optional directory for checkpoints (a relaunch resumes).
#' @param verbose Print progress.
#' @return An object of class \code{ccm_cv}.
#' @export
ccm_cv <- function(data, folds, h, control = ccm_control(), tau_grid = ccm_tau_grid(), truth = NULL, cores = 1L, dir = NULL, verbose = TRUE) {
  data <- .as_internal(data); Q <- max(folds)
  ff <- function(kind, q) if (is.null(dir)) NULL else file.path(dir, sprintf("%s_h%04d_q%d.rds", kind, round(1e4 * h), q))
  if (!is.null(dir)) dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  Ds <- vector("list", Q)
  for (q in seq_len(Q)) {
    if (!is.null(dir) && file.exists(ff("fold", q))) next
    if (!is.null(dir) && file.exists(ff("Dfold", q))) { Ds[[q]] <- readRDS(ff("Dfold", q)); next }
    t0 <- proc.time()[3]; tr <- which(folds != q); te <- which(folds == q)
    S <- .dissim_setup(.sub(data, tr), h, .Vmat(data)[te, , drop = FALSE]); ntr <- length(tr); nte <- length(te)
    ij <- which(upper.tri(matrix(0, ntr, ntr)), arr.ind = TRUE); g <- expand.grid(i = seq_len(ntr), t = seq_len(nte))
    d <- .dissim_pairs(S, cbind(rbind(ij[, 1], ij[, 2]), rbind(ntr + g$t, g$i)), cores); np <- nrow(ij)
    Dtr <- matrix(0, ntr, ntr); Dtr[ij] <- d[1:np]; Dtr <- Dtr + t(Dtr)
    Ds[[q]] <- list(tr = tr, te = te, Dtr = Dtr, Dx = matrix(d[-(1:np)], nrow = nte, ncol = ntr, byrow = TRUE))
    if (!is.null(dir)) .save(Ds[[q]], ff("Dfold", q))
    if (verbose) message(sprintf("  dissimilarities, fold %d: %.0f s", q, proc.time()[3] - t0))
  }
  todo <- if (is.null(dir)) seq_len(Q) else which(!file.exists(vapply(seq_len(Q), function(q) ff("fold", q), "")))
  run <- function(q) { t0 <- proc.time()[3]; Z <- Ds[[q]]
    r <- .cv_fold(data, Z$tr, Z$te, Z$Dtr, Z$Dx, h, control, tau_grid, truth); r$q <- q
    if (!is.null(dir)) { .save(r, ff("fold", q)); unlink(ff("Dfold", q)) }
    if (verbose) message(sprintf("  fold %d: k = %s  [%.0f s]", q, paste(sapply(r$res, `[[`, "k"), collapse = " "), proc.time()[3] - t0))
    r }
  out <- vector("list", Q)
  if (length(todo)) { o <- .plapply(todo, run, cores = cores); out[todo] <- o }
  for (q in setdiff(seq_len(Q), todo)) out[[q]] <- readRDS(ff("fold", q))
  structure(list(h = h, folds = folds, fold = out, n = nrow(data), truth = !is.null(truth), control = control, tau_grid = tau_grid), class = "ccm_cv")
}
