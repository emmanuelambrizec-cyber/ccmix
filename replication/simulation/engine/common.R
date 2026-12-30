## Monte Carlo study: settings, simulators, folds, grids, truth and helpers shared by all stages.
## Every constant of the procedure is defined here, once.
suppressMessages({ library(VineCopula); library(parallel) })
.here <- local({ f <- lapply(sys.frames(), function(e) get0("ofile", envir = e, inherits = FALSE))
  f <- Filter(function(x) is.character(x) && length(x) == 1L && nzchar(x), f)
  if (length(f)) dirname(normalizePath(f[[length(f)]], mustWork = TRUE)) else getwd() })
for (s in c("dstar_engine.R", "param_engine.R", "hierarchy.R", "fold_pipeline.R", "truth_fr.R", "cvc_fun.R", "rho_local.R"))
  source(file.path(.here, s))

## ---------------- constants (Sections 3-5 of the article) ----------------
CFG <- list(
  Q = 5L,                      # folds
  B_rho = 100L, kappa = 0.8,   # heuristic rule: subsamples and subsampling fraction
  m0 = 25L, gamma0 = 0.95,     # heuristic rule: minimum effective size and support fraction
  inner_Q = 5L, inner_R = 10L, # proper rule: inner folds and independent inner splits
  m_min = 20L, k0_max = 60L,   # mature clusters and raw resolutions k0 = 2..60 (Section 4)
  alpha = 0.10, B_star = 5000L,# confidence set (Section 5.3)
  N_quad = 512L, N_disp = 128L # quadrature: risks/Brier/LCPL, and the dispersion Gram matrices
)
## Bandwidth grid, common to both rules: {0.010, 0.012, ..., sqrt(p)/2}
h_grid <- function(p) round(seq(0.010, floor(sqrt(p) / 2 / 0.002 + 1e-9) * 0.002, by = 0.002), 3)
## Radius grid, common to folds and final fit: step 0.0002 up to 0.02, 0.002 up to 0.06, 0.005 up to 0.15, and infinity
TAU <- c(sort(unique(round(c(seq(0.0002, 0.02, by = 0.0002), seq(0.022, 0.06, by = 0.002), seq(0.065, 0.15, by = 0.005)), 4))), Inf)

SETS <- c(MIX = 1L, FR1 = 2L, FR2 = 3L)
p_of <- function(set) if (set == "FR2") 2L else 1L
## Seeds: one base seed per (setting, n, replicate); every random step of the replicate derives from it.
seed_of <- function(set, n, r) 20261105L + 1000000L * SETS[[set]] + 10000L * (n %/% 500L) + as.integer(r)

## ---------------- simulators (D-vines of Section 6.1; exact CPITs) ----------------
## MIX (p = 1): C_{U1V} Clayton(1.2), C_{VU2} Gumbel(3); conditional copula
##   beta(v) Frank(30) + (1 - beta(v)) Frank(-30), beta(v) = plogis(20 v - 10).
sim_mix1 <- function(n, seed) {
  RNGkind(kind = "Mersenne-Twister", normal.kind = "Inversion"); set.seed(seed)
  copC <- BiCop(family = 3, par = 1.2); sim <- BiCopSim(n, copC); U1 <- sim[, 1]; U2 <- sim[, 2]
  h12 <- BiCopHfunc2(U1, U2, copC); b <- plogis(20 * U2 - 10)
  W3 <- runif(n); UCOMP <- runif(n); U31d2 <- numeric(n)
  for (i in 1:n) { copF <- BiCop(family = 5, par = if (UCOMP[i] < b[i]) 30 else -30); U31d2[i] <- BiCopHinv1(h12[i], W3[i], copF) }
  copG <- BiCop(family = 4, par = 3); U3 <- BiCopHinv1(U2, U31d2, copG); h32 <- BiCopHfunc2(U3, U2, copG)
  data.frame(h12 = h12, h32 = h32, U2 = U2)
}
## FR1 (p = 1): same lower trees; conditional copula Frank(theta(v)), theta(v) = (4v - 2)^3.
sim_fr1 <- function(n, seed) {
  RNGkind(kind = "Mersenne-Twister", normal.kind = "Inversion"); set.seed(seed)
  copC <- BiCop(family = 3, par = 1.2); sim <- BiCopSim(n, copC); U1 <- sim[, 1]; U2 <- sim[, 2]
  h12 <- BiCopHfunc2(U1, U2, copC); W3 <- runif(n); tf <- (4 * U2 - 2)^3; U31d2 <- numeric(n)
  for (i in 1:n) { copF <- BiCop(family = 5, par = tf[i]); U31d2[i] <- BiCopHinv1(h12[i], W3[i], copF) }
  copG <- BiCop(family = 4, par = 3); U3 <- BiCopHinv1(U2, U31d2, copG); h32 <- BiCopHfunc2(U3, U2, copG)
  data.frame(h12 = h12, h32 = h32, U2 = U2)
}
## FR2 (p = 2): four-dimensional D-vine (sim_fr2.R), returned with the column names used by all stages.
source(file.path(.here, "sim_fr2.R"))
simulate <- function(set, n, seed) switch(set, MIX = sim_mix1(n, seed), FR1 = sim_fr1(n, seed),
  FR2 = { z <- sim_fr2(n, seed)$Ucond; data.frame(h12 = z$h13.2, h32 = z$h42.3, U2 = z$U2, U3 = z$U3) })

## ---------------- folds (stratified in the conditioning variables; Section S2 of the Supplement) ----------------
make_folds <- function(U, seed, Q = CFG$Q) {
  set.seed(seed); n <- nrow(U)
  o <- if ("U3" %in% names(U)) order(hilbert_d(U$U2, U$U3)) else order(U$U2)
  fd <- integer(n); for (b in split(o, ceiling(seq_along(o) / Q))) fd[b] <- sample(seq_len(Q))[seq_along(b)]; fd
}

## ---------------- truth ----------------
vfresh <- function(set) readRDS(file.path(.here, if (set == "FR2") "vfresh_fr2.rds" else "vfresh_p1.rds"))
mix_oracle_parts <- function(ctx) { ot <- list(cop_table(list(family = 5, par = 30, par2 = 0), ctx), cop_table(list(family = 5, par = -30, par2 = 0), ctx))
  list(ot = ot, Gb = gram_param(ot, ctx)) }
## Oracle for held-out true risk inside brier_mixture_tau
make_oracle <- function(set, ctx) {
  if (set == "MIX") { mp <- mix_oracle_parts(ctx); function(Ute) { b <- plogis(20 * Ute$U2 - 10); list(tabs = mp$ot, beta = cbind(b, 1 - b), Gb = mp$Gb) } }
  else oracle_fr
}
## True risk at new conditioning values V for weights lam (m x K) and component tables
risk_at <- function(set, tabs, lam, V, ctx) {
  M <- gram_param(tabs, ctx)
  if (set == "MIX") { mp <- mix_oracle_parts(ctx)
    Mlb <- matrix(sapply(tabs, function(tb) sapply(mp$ot, function(ob) drop(crossprod(ctx$q0, (tb$C * ob$C) %*% ctx$q0)))), nrow = 2)
    B <- cbind(plogis(20 * V$U2 - 10), 1 - plogis(20 * V$U2 - 10))
    return(rowSums((lam %*% M) * lam) - 2 * rowSums(lam * (B %*% Mlb)) + rowSums((B %*% mp$Gb) * B)) }
  TI <- truth_inner(tabs, theta_of(V), ctx); rowSums((lam %*% M) * lam) - 2 * rowSums(lam * TI$PM) + TI$PT
}

## ---------------- helpers ----------------
sv <- function(x, p) { tmp <- paste0(p, ".tmp"); saveRDS(x, tmp); file.rename(tmp, p) }
log_msg <- function(...) { cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), ..., "\n"); flush.console() }
cond_cols <- function(U) intersect(c("U2", "U3"), names(U))
## D (full-sample local estimators, no exclusion) for pairs: columns of P index rows of the anchor set (training, then evaluation points)
dstar_pairs_parallel <- function(S, P, nc, blk = 20000L) {
  idx <- split(seq_len(ncol(P)), ceiling(seq_len(ncol(P)) / blk))
  r <- mclapply(idx, mc.cores = nc, mc.preschedule = FALSE, FUN = function(ii) { dstar_init()
    .dstar_native$p1_loo_pairs_cpp(S$K, P[, ii, drop = FALSE], matrix(0L, 2, length(ii)), S$mx$order, S$mx$ends, S$my$order, S$my$ends)[, "Dstar"] })
  bad <- vapply(r, function(z) inherits(z, "try-error") || is.null(z), TRUE); if (any(bad)) stop("D: ", sum(bad), " blocks failed")
  unlist(r, use.names = FALSE)
}
## Training x training (symmetric) and evaluation x training D for a training set Utr and evaluation points Ute (data frame with the conditioning columns)
dstar_blocks <- function(Utr, h, Ute, nc) {
  S <- dstar_setup(Utr, h, Ute); ntr <- nrow(Utr); nte <- nrow(Ute)
  ij <- which(upper.tri(matrix(0, ntr, ntr)), arr.ind = TRUE); g <- expand.grid(i = seq_len(ntr), t = seq_len(nte))
  P <- cbind(rbind(ij[, 1], ij[, 2]), rbind(ntr + g$t, g$i)); storage.mode(P) <- "integer"
  d <- dstar_pairs_parallel(S, P, nc); np <- nrow(ij)
  Dtr <- matrix(0, ntr, ntr); Dtr[ij] <- d[1:np]; Dtr <- Dtr + t(Dtr)
  list(Dtr = Dtr, Dx = matrix(d[-(1:np)], nrow = nte, ncol = ntr, byrow = TRUE))
}
## Mature path: for each number of mature groups K, the first raw resolution k0 that yields it
mature_path <- function(P0, D, m_min = CFG$m_min, k0_max = CFG$k0_max) {
  kp <- sapply(2:k0_max, function(k) sum(table(AgrupamientoPadres(P0, k, D, 1, 2)[[1]]$Grupo) >= m_min))
  path <- data.frame(k_before = 2:k0_max, K = kp); path[path$K >= 1 & !duplicated(path$K), ]
}
## Leave-one-out conditional pseudo-loglikelihood over the radius grid (Section 4.6), for a fitted clustering
lcpl_curve <- function(U, D, g, fits) {
  n <- nrow(U); K <- length(g); u1 <- pmin(pmax(U$h12, 1e-8), 1 - 1e-8); u2 <- pmin(pmax(U$h32, 1e-8), 1 - 1e-8)
  lab <- integer(n); for (l in 1:K) lab[g[[l]]] <- l
  dens <- matrix(sapply(fits, function(fi) BiCopPDF(u1, u2, fi$family, fi$par, fi$par2)), n)
  dl <- dens; dl[cbind(1:n, lab)] <- vapply(1:n, function(i) { l <- lab[i]; idx <- setdiff(g[[l]], i)
    ft <- tryCatch(suppressWarnings(BiCopEst(u1[idx], u2[idx], family = fits[[l]]$family, method = "mle", se = FALSE)), error = function(e) NULL)
    if (is.null(ft)) dens[i, l] else BiCopPDF(u1[i], u2[i], obj = ft) }, 0)
  Lab <- outer(lab, 1:K, "==") * 1; gl <- matrix(tabulate(lab, K), n, K, byrow = TRUE); gl[cbind(1:n, lab)] <- gl[cbind(1:n, lab)] - 1; gl <- gl / (n - 1)
  sapply(TAU, function(tau) { A <- (D <= tau) * 1; diag(A) <- 0; bn <- rowSums(A)
    lam <- (A %*% Lab) / ifelse(bn == 0, 1, bn); lam[bn == 0, ] <- gl[bn == 0, ]; sum(log(pmax(rowSums(lam * dl), 1e-300))) })
}
## Ball weights at evaluation points (rows of Dx: evaluation x training), fallback to global frequencies
ball_weights <- function(Dx, lab, K, tau) { glob <- tabulate(lab, K) / length(lab)
  L <- matrix(glob, nrow(Dx), K, byrow = TRUE)
  for (t in seq_len(nrow(Dx))) { bb <- Dx[t, ] <= tau; if (any(bb)) L[t, ] <- tabulate(lab[bb], K) / sum(bb) }
  L }
rho_of_tab <- function(tb, ctx) 12 * drop(crossprod(ctx$q0, tb$C %*% ctx$q0)) - 3

## ---------------- bandwidth rules on one training set (Section 3) ----------------
.brier_eval <- function(Us, h, cols, keep) { dstar_init(); S <- dstar_setup(Us, h); storage.mode(keep) <- "integer"
  .dstar_native$p1_brier_local_cpp(S$K, as.integer(cols), keep, Us$h12[cols], Us$h32[cols], S$mx$order, S$mx$ends, S$my$order, S$my$ends) }
rho_metrics <- function(d, h, subs, p) {
  x <- d$h12; y <- d$h32; nn <- nrow(d)
  if (p == 2) { u <- cbind(d$U2, d$U3); anchors <- u[order(u[, 1], u[, 2]), , drop = FALSE] } else { u <- d$U2; anchors <- u[order(u)] }
  fh <- curve_h(x, y, u, anchors, h, CFG$m0); B <- length(subs); sr <- matrix(NA, B, nn); sw <- matrix(FALSE, B, nn)
  for (b in seq_len(B)) { ii <- subs[[b]]; s <- curve_h(x[ii], y[ii], if (p == 2) u[ii, , drop = FALSE] else u[ii], anchors, h, CFG$m0); sr[b, ] <- s$rho; sw[b, ] <- s$ok }
  com <- fh$ok & colSums(sw) == B
  if (!any(com)) c(h, NA, NA, 0) else c(h, mean(apply(sr[, com, drop = FALSE], 2, var)), sqrt(mean((fh$rho[com] - cor(rank(x), rank(y)))^2)), mean(com))
}
pick_rho <- function(m) { m <- as.data.frame(m); names(m) <- c("h", "V", "S", "frac"); m <- m[!is.na(m$V) & m$frac >= CFG$gamma0, ]
  if (nrow(m) < 3) return(NA_real_)
  Vs <- (m$V - min(m$V)) / diff(range(m$V)); L <- 1 - (m$S - min(m$S)) / diff(range(m$S)); m$h[which.max(pmax(0, 1 - Vs - L) / sqrt(2))] }
