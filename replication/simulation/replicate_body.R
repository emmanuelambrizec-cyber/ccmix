## Body of one Monte Carlo replicate, sourced by run_replicate.R: the complete procedure (Algorithm 2),
## from the simulated sample to the risk of the final estimator at the new conditioning values.
## Usage:  Rscript run_replicate.R <SET> <n> <r> [<cores>]      SET in MIX, FR1, FR2; n in 500, 1000, 1500; r = 1, ..., 100
## Fixed data, folds and bandwidth (no simulation and no bandwidth stage):
##   MC_DATA=<rds with data frame h12, h32, U2[, U3]>  MC_FOLDS=<rds with folds>  MC_H=<h>  Rscript run_replicate.R <SET> <n> 0 [<cores>]
## Output: out/<SET>_<n>/r<rrr>/, one file per stage (checkpoints: a relaunch resumes) and summary.rds.
a <- commandArgs(TRUE); SET <- a[1]; n <- as.integer(a[2]); r <- as.integer(a[3])
NC <- if (length(a) >= 4) as.integer(a[4]) else as.integer(Sys.getenv("N_WORKERS", "4"))
.self <- local({ x <- grep("^--file=", commandArgs(FALSE), value = TRUE); if (length(x)) dirname(normalizePath(sub("^--file=", "", x))) else getwd() })
source(file.path(.self, "engine", "common.R"))
stopifnot(SET %in% names(SETS), n > 0, r >= 0, NC >= 1)
dstar_init()   # compile the C++ engine once in the parent; forked workers inherit it
VALID <- nzchar(Sys.getenv("MC_DATA"))
OUTROOT <- Sys.getenv("MC_OUT", file.path(.self, "out"))
DR <- file.path(OUTROOT, sprintf("%s_%d", SET, n), sprintf("r%03d", r)); dir.create(DR, recursive = TRUE, showWarnings = FALSE)
f_ <- function(...) file.path(DR, sprintf(...))
p <- p_of(SET); HG <- h_grid(p); seed0 <- seed_of(SET, n, r); TT <- list()
if (nzchar(Sys.getenv("MC_SMOKE"))) { HG <- HG[round(seq(20, length(HG), length.out = 8))]; CFG$B_rho <- 10L; CFG$inner_R <- 2L }   # quick code check only
tic <- function(stage, t0) TT[[stage]] <<- round(proc.time()[3] - t0)
log_msg(sprintf("Replicate %s n=%d r=%d | cores %d | seed %d | out %s", SET, n, r, NC, seed0, DR))
if (file.exists(f_("summary.rds"))) { log_msg("already complete"); quit(save = "no") }

## ---------------- A. data and folds ----------------
t0 <- proc.time()[3]
if (!file.exists(f_("data.rds"))) {
  if (VALID) { U <- readRDS(Sys.getenv("MC_DATA")); fd <- readRDS(Sys.getenv("MC_FOLDS")) } else {
    U <- simulate(SET, n, seed0); fd <- make_folds(U, seed0 + 1L) }
  stopifnot(nrow(U) == n, length(fd) == n, all(sort(unique(fd)) == seq_len(CFG$Q)))
  sv(list(U = U, fd = fd, seed = seed0), f_("data.rds"))
}
D0 <- readRDS(f_("data.rds")); U <- D0$U; fd <- D0$fd; tic("A_data", t0)

## ---------------- B. bandwidth: the two rules of Section 3 (heuristic rho, proper Brier) on each training set, median over training sets ----------------
if (VALID) {
  hv <- as.numeric(Sys.getenv("MC_H")); HS <- list(h = c(rho = hv, brier = hv), folds = NULL, curves = NULL)
  sv(HS, f_("h.rds"))
} else if (!file.exists(f_("h.rds"))) {
  t0 <- proc.time()[3]
  sets <- lapply(seq_len(CFG$Q), function(q) U[fd != q, , drop = FALSE])
  subs <- lapply(seq_len(CFG$Q), function(q) { set.seed(seed0 + 10L + q); nq <- nrow(sets[[q]]); replicate(CFG$B_rho, sample.int(nq, floor(CFG$kappa * nq)), simplify = FALSE) })
  icv <- lapply(seq_len(CFG$Q), function(q) { set.seed(seed0 + 20L + q); nq <- nrow(sets[[q]]); replicate(CFG$inner_R, sample(rep(seq_len(CFG$inner_Q), length.out = nq)), simplify = FALSE) })
  tasks <- rbind(expand.grid(q = seq_len(CFG$Q), rule = "rho", h = HG, stringsAsFactors = FALSE),
                 expand.grid(q = seq_len(CFG$Q), rule = "brier", h = HG, stringsAsFactors = FALSE))
  ## per-fold partial checkpoints so that a relaunch does not redo finished training sets
  for (q in seq_len(CFG$Q)) {
    fq <- f_("h_q%d.rds", q); if (file.exists(fq)) next
    ii <- which(tasks$q == q); d <- sets[[q]]; nq <- nrow(d)
    val <- mclapply(ii, mc.cores = NC, mc.preschedule = FALSE, FUN = function(i) { dstar_init(); h <- tasks$h[i]
      switch(tasks$rule[i],
        rho = rho_metrics(d, h, subs[[q]], p),
        brier = { s <- numeric(nq); for (fdd in icv[[q]]) for (t in seq_len(CFG$inner_Q)) { te <- which(fdd == t)
            s[te] <- s[te] + .brier_eval(d, h, te, matrix(as.integer(fdd != t), nq, length(te))) / CFG$inner_R }; mean(s) }) })
    bad <- vapply(val, function(z) inherits(z, "try-error") || is.null(z), TRUE); if (any(bad)) stop("bandwidth stage: ", sum(bad), " tasks failed in training set ", q)
    sv(list(tasks = tasks[ii, ], val = val), fq); log_msg("bandwidth: training set", q, "done")
  }
  HQ <- lapply(seq_len(CFG$Q), function(q) readRDS(f_("h_q%d.rds", q)))
  folds <- t(sapply(HQ, function(z) { tk <- z$tasks; v <- z$val
    c(rho = pick_rho(do.call(rbind, v[tk$rule == "rho"])),
      brier = tk$h[tk$rule == "brier"][which.min(unlist(v[tk$rule == "brier"]))]) }))
  curves <- lapply(HQ, function(z) { tk <- z$tasks; v <- z$val
    list(rho = { m <- as.data.frame(do.call(rbind, v[tk$rule == "rho"])); names(m) <- c("h", "V", "S", "frac"); m },
         brier = unlist(v[tk$rule == "brier"]), h = HG) })
  hh <- apply(folds, 2, function(z) if (any(is.na(z))) NA_real_ else median(z))
  sv(list(h = hh, folds = folds, curves = curves, grid = HG), f_("h.rds")); unlink(f_("h_q%d.rds", seq_len(CFG$Q)))
  tic("B_bandwidth", t0); log_msg("bandwidth:", paste(names(hh), hh, collapse = ", "))
}
HS <- readRDS(f_("h.rds")); hvals <- sort(unique(HS$h[!is.na(HS$h)]))
if (!length(hvals)) stop("no rule produced a bandwidth")
hcode <- function(h) sprintf("%04d", round(10000 * h))

## ---------------- C. fold-wise fits for each distinct bandwidth (Algorithm 2, loop over q) ----------------
ctx <- make_ctx(CFG$N_quad); oracle <- make_oracle(SET, ctx)
units <- expand.grid(q = seq_len(CFG$Q), h = hvals); units$file <- f_("fold_h%s_q%d.rds", hcode(units$h), units$q)
t0 <- proc.time()[3]
## C1: dissimilarities (training x training and all n points x training), all units' pair blocks pooled across cores
for (i in which(!file.exists(sub("fold_", "Dfold_", units$file)) & !file.exists(units$file))) {
  q <- units$q[i]; h <- units$h[i]; tr <- which(fd != q); te <- which(fd == q)
  DD <- dstar_blocks(U[tr, , drop = FALSE], h, U[te, , drop = FALSE], NC)
  sv(list(tr = tr, te = te, Dtr = DD$Dtr, Dx = DD$Dx), sub("fold_", "Dfold_", units$file[i])); log_msg("D: fold", q, "h", h)
}
tic("C1_D_folds", t0); t0 <- proc.time()[3]
## C2: hierarchy, mature path, absorption, families, radius by LCPL; held-out log score, Brier and true risk, weights at all n points
fold_unit <- function(i) {
  q <- units$q[i]; h <- units$h[i]; Z <- readRDS(sub("fold_", "Dfold_", units$file[i])); tr <- Z$tr; te <- Z$te
  Utr <- U[tr, , drop = FALSE]; Ute <- U[te, , drop = FALSE]; ntr <- length(tr)
  Dall <- matrix(0, n, ntr); Dall[tr, ] <- Z$Dtr; Dall[te, ] <- Z$Dx
  P0 <- fnPadresCentral(Z$Dtr); path <- mature_path(P0, Z$Dtr)
  cache <- new.env(); cache$fit <- new.env(); cache$dist <- new.env(); cache$saver <- NULL; cache$last_save <- proc.time()[3]
  u1 <- pmin(pmax(Ute$h12, 1e-8), 1 - 1e-8); u2 <- pmin(pmax(Ute$h32, 1e-8), 1 - 1e-8)
  res <- list()
  for (k in path$k_before) {
    Ag <- AgrupamientoPadres(P0, k, Z$Dtr, 1, 2)[[1]]
    g <- absorb_exact(split(as.integer(Ag$indOrigen), as.character(Ag$Grupo)), Utr, h, CFG$m_min, ctx, cache); g <- g[order(-lengths(g), names(g))]
    K <- length(g); fits <- lapply(g, fit_bicop, Utr = Utr, cache = cache); tabs <- lapply(fits, cop_table, ctx = ctx)
    lab <- integer(ntr); for (l in 1:K) lab[g[[l]]] <- l
    lc <- lcpl_curve(Utr, Z$Dtr, g, fits); jt <- which.max(lc); tau <- TAU[jt]
    b <- brier_mixture_tau(g, tabs, Z$Dx, cbind(Ute$h12, Ute$h32), TAU, ctx, oracle(Ute))
    lam <- ball_weights(Dall, lab, K, tau)
    dens <- matrix(sapply(fits, function(fi) BiCopPDF(u1, u2, fi$family, fi$par, fi$par2)), length(te))
    res[[paste0("K", K)]] <- list(K = K, k_before = k, tau = tau, lcpl = lc, lab = lab,
      fits = do.call(rbind, lapply(fits, function(x) data.frame(family = x$family, par = x$par, par2 = x$par2))),
      LS_te = -log(pmax(rowSums(dens * lam[te, , drop = FALSE]), 1e-300)), S_te = b$S[, jt], R_te = b$R[, jt], lam = round(lam, 6)) }
  sv(list(q = q, h = h, tr = tr, te = te, path = path, res = res), units$file[i]); unlink(sub("fold_", "Dfold_", units$file[i]))
  log_msg("fold unit: q", q, "h", h, "K =", paste(sapply(res, `[[`, "K"), collapse = " ")); NULL
}
todo <- which(!file.exists(units$file))
if (length(todo)) { o <- mclapply(todo, fold_unit, mc.cores = min(NC, length(todo)), mc.preschedule = FALSE)
  bad <- vapply(o, function(z) inherits(z, "try-error"), TRUE); if (any(bad)) stop("fold units failed: ", paste(sapply(o[bad], as.character), collapse = " | ")) }
tic("C2_fold_fits", t0)

## ---------------- D. confidence set, dispersion, selected and parsimonious resolutions; oracle resolution (Section 5) ----------------
t0 <- proc.time()[3]; ctxd <- make_ctx(CFG$N_disp)
tabs_of <- function(fits) lapply(seq_len(nrow(fits)), function(l) cop_table(list(family = fits$family[l], par = fits$par[l], par2 = fits$par2[l]), ctxd))
cg <- function(A, B) outer(seq_along(A), seq_along(B), Vectorize(function(i, j) drop(crossprod(ctxd$q0, (A[[i]]$C * B[[j]]$C) %*% ctxd$q0))))
for (h in hvals) { fs <- f_("sel_h%s.rds", hcode(h)); if (file.exists(fs)) next
  F <- lapply(units$file[units$h == h], readRDS)
  Ks <- sort(Reduce(intersect, lapply(F, function(o) sapply(o$res, `[[`, "K")))); Ks <- Ks[Ks >= 2]
  if (length(Ks) < 2) { sv(list(h = h, Ks = Ks, fail = "fewer than two common resolutions"), fs); next }
  fold <- integer(n); for (o in F) fold[o$te] <- o$q
  col <- function(nm) sapply(Ks, function(K) { v <- numeric(n); for (o in F) v[o$te] <- o$res[[paste0("K", K)]][[nm]]; v })
  Llog <- col("LS_te"); S_te <- col("S_te"); R_te <- col("R_te")
  set.seed(seed0 + 30L); pv <- cvc(Llog, fold, alpha = CFG$alpha, B = CFG$B_star, seed = seed0 + 30L); inA <- pv > CFG$alpha
  PR <- combn(CFG$Q, 2)
  M <- 1e4 * sapply(Ks, function(K) { R <- lapply(F, function(o) o$res[[paste0("K", K)]]); T <- lapply(R, function(z) tabs_of(z$fits))
    sapply(seq_len(ncol(PR)), function(j) { a1 <- PR[1, j]; a2 <- PR[2, j]; Lf <- R[[a1]]$lam; Lg <- R[[a2]]$lam
      mean(pmax(rowSums((Lf %*% cg(T[[a1]], T[[a1]])) * Lf) + rowSums((Lg %*% cg(T[[a2]], T[[a2]])) * Lg) - 2 * rowSums((Lf %*% cg(T[[a1]], T[[a2]])) * Lg), 0)) }) })
  if (is.null(dim(M))) M <- matrix(M, ncol = length(Ks))
  disp <- colMeans(M); w <- which(inA); j0 <- w[which.min(disp[w])]
  ok <- sapply(w, function(j) { d <- M[, j] - M[, j0]; mean(d) <= sd(d) / sqrt(nrow(M)) }); ok[w == j0] <- TRUE; j1 <- min(w[ok])
  Rbar <- colMeans(R_te); jo <- which.min(Rbar)
  sv(list(h = h, Ks = Ks, fold = fold, Llog = Llog, p = pv, inA = inA, M = M, disp = disp, K_sel = Ks[j0], K_ps = Ks[j1],
          Rbar = Rbar, K_oracle = Ks[jo], Sbar = colMeans(S_te), S_te = S_te, R_te = R_te), fs)
  log_msg(sprintf("selection h=%.3f: A = {%s}, K_sel = %d, K_ps = %d, K_oracle = %d", h, paste(Ks[inA], collapse = ","), Ks[j0], Ks[j1], Ks[jo])) }
tic("D_selection", t0)

## ---------------- E. final estimator on the full sample at K_sel and K_ps; risk at the new conditioning values ----------------
t0 <- proc.time()[3]; Vf <- vfresh(SET); Vfd <- Vf; Vfd$h12 <- 0.5; Vfd$h32 <- 0.5   # CPIT columns are not used for the cross dissimilarities
fin_jobs <- do.call(rbind, lapply(hvals, function(h) { s <- readRDS(f_("sel_h%s.rds", hcode(h))); if (!is.null(s$fail)) return(NULL)
  data.frame(h = h, K = unique(c(s$K_sel, s$K_ps))) }))
for (h in unique(fin_jobs$h)) { fD <- f_("Dfull_h%s.rds", hcode(h))
  if (file.exists(fD) || all(file.exists(f_("final_h%s_K%d.rds", hcode(h), fin_jobs$K[fin_jobs$h == h])))) next
  DD <- dstar_blocks(U, h, Vfd[, c("h12", "h32", cond_cols(U))], NC); sv(list(D = DD$Dtr, Dv = DD$Dx), fD); log_msg("D: full sample h", h) }
tic("E1_D_full", t0); t0 <- proc.time()[3]
final_fit <- function(j) {
  h <- fin_jobs$h[j]; KK <- fin_jobs$K[j]; ff <- f_("final_h%s_K%d.rds", hcode(h), KK); if (file.exists(ff)) return(NULL)
  DD <- readRDS(f_("Dfull_h%s.rds", hcode(h))); D <- DD$D
  P0 <- fnPadresCentral(D); path <- mature_path(P0, D)
  Kfit <- if (KK %in% path$K) KK else path$K[order(abs(path$K - KK), path$K)][1]; k <- path$k_before[path$K == Kfit][1]
  cache <- new.env(); cache$fit <- new.env(); cache$dist <- new.env(); cache$saver <- NULL; cache$last_save <- proc.time()[3]
  Ag <- AgrupamientoPadres(P0, k, D, 1, 2)[[1]]
  g <- absorb_exact(split(as.integer(Ag$indOrigen), as.character(Ag$Grupo)), U, h, CFG$m_min, ctx, cache); g <- g[order(-lengths(g), names(g))]; K <- length(g)
  fits <- lapply(g, fit_bicop, Utr = U, cache = cache); tabs <- lapply(fits, cop_table, ctx = ctx)
  lab <- integer(n); for (l in 1:K) lab[g[[l]]] <- l
  lc <- lcpl_curve(U, D, g, fits); tau <- TAU[which.max(lc)]
  lam <- ball_weights(DD$Dv, lab, K, tau); Rv <- risk_at(SET, tabs, lam, Vf, ctx)
  sv(list(h = h, K_requested = KK, K = K, k_before = k, tau = tau, lcpl = lc, sizes = lengths(g), lab = lab,
    fits = do.call(rbind, lapply(fits, function(f) data.frame(family = f$family, name = BiCopName(f$family, TRUE), par = f$par, par2 = f$par2))),
    rhoS = sapply(tabs, rho_of_tab, ctx = ctx), lambda = round(lam, 6), Rv = Rv, R = mean(Rv)), ff)
  log_msg(sprintf("final h=%.3f K=%d (requested %d): tau = %.4f, risk = %.3f x1e-4", h, K, KK, tau, 1e4 * mean(Rv))); NULL }
if (!is.null(fin_jobs) && nrow(fin_jobs)) { o <- mclapply(seq_len(nrow(fin_jobs)), final_fit, mc.cores = min(NC, nrow(fin_jobs)), mc.preschedule = FALSE)
  bad <- vapply(o, function(z) inherits(z, "try-error"), TRUE); if (any(bad)) stop("final fits failed: ", paste(sapply(o[bad], as.character), collapse = " | ")) }
tic("E2_final", t0)

## ---------------- F. summary (one row per bandwidth rule) ----------------
rows <- lapply(names(HS$h), function(rule) { h <- HS$h[[rule]]
  base <- data.frame(set = SET, n = n, r = r, seed = seed0, rule = rule, h = h,
    h_folds = if (is.null(HS$folds)) NA_character_ else paste(HS$folds[, rule], collapse = " "),
    h_at_grid_edge = !is.na(h) && (h <= min(HG) + 1e-9 || h >= max(HG) - 1e-9), stringsAsFactors = FALSE)
  if (is.na(h)) return(base)
  s <- readRDS(f_("sel_h%s.rds", hcode(h))); if (!is.null(s$fail)) { base$fail <- s$fail; return(base) }
  F1 <- readRDS(f_("final_h%s_K%d.rds", hcode(h), s$K_sel)); F2 <- readRDS(f_("final_h%s_K%d.rds", hcode(h), s$K_ps))
  edge <- function(t) is.finite(t) && (t <= min(TAU) + 1e-12 || t >= max(TAU[is.finite(TAU)]) - 1e-12)
  cbind(base, data.frame(K_cv = paste(s$Ks, collapse = " "), A = paste(s$Ks[s$inA], collapse = " "),
    K_sel = s$K_sel, K_ps = s$K_ps, K_oracle = s$K_oracle,
    Rbar_ratio_sel = s$Rbar[s$Ks == s$K_sel] / min(s$Rbar), Rbar_ratio_ps = s$Rbar[s$Ks == s$K_ps] / min(s$Rbar),
    K_sel_fit = F1$K, tau_sel = F1$tau, R_sel = F1$R, K_ps_fit = F2$K, tau_ps = F2$tau, R_ps = F2$R,
    tau_at_grid_edge = edge(F1$tau) || edge(F2$tau), stringsAsFactors = FALSE)) })
allc <- unique(unlist(lapply(rows, names)))
SUM <- do.call(rbind, lapply(rows, function(x) { for (nm in setdiff(allc, names(x))) x[[nm]] <- NA; x[, allc] }))
sv(list(summary = SUM, seconds = unlist(TT), cores = NC, cfg = CFG), f_("summary.rds"))
unlink(f_("Dfull_h%s.rds", hcode(hvals)))
print(SUM); log_msg("replicate complete; seconds by stage:", paste(names(TT), unlist(TT), collapse = ", "))
