## True conditional copulas of the simulation settings, the L2 risk against them, the partial-copula benchmark,
## and the simulators of Section 6. Only needed in simulations, where C(. | v) is known.

#' True conditional copula specifications
#'
#' A truth object describes \eqn{C(\cdot\mid v)} for the risk computations. Two forms are supported:
#' \itemize{
#'  \item \code{ccm_truth_pointwise(fit, rho = NULL)}: \code{fit(V)} returns a data frame with columns
#'    \code{family, par, par2} (VineCopula codes), one row per row of \code{V};
#'  \item \code{ccm_truth_mixture(components, weights, rho = NULL)}: a finite mixture with fixed components
#'    (list of \code{list(family, par, par2)}) and weights \code{weights(V)} (m x J matrix).
#' }
#' \code{rho(V)}, optional, returns the true conditional Spearman's rho (used in plots).
#' \code{ccm_truth(setting)} returns the truths of the article's settings: \code{"MIX"}
#' (\eqn{\pi(v)\,\mathrm{Frank}(30)+(1-\pi(v))\,\mathrm{Frank}(-30)}, \eqn{\pi(v)=\mathrm{plogis}(20v-10)}),
#' \code{"FR1"} (Frank with \eqn{\theta(v)=(4v-2)^3}) and \code{"FR2"} (Frank with \eqn{\theta(v)=(4v_1v_2-2)^3}).
#'
#' @param fit,components,weights,rho See Details.
#' @param setting One of \code{"MIX"}, \code{"FR1"}, \code{"FR2"} (\code{"MIX1"} is accepted as an alias of \code{"MIX"}).
#' @return An object of class \code{ccm_truth}.
#' @export
ccm_truth_pointwise <- function(fit, rho = NULL) structure(list(type = "pointwise", fit = fit, rho = rho), class = "ccm_truth")
#' @rdname ccm_truth_pointwise
#' @export
ccm_truth_mixture <- function(components, weights, rho = NULL) structure(list(type = "mixture", components = components, weights = weights, rho = rho), class = "ccm_truth")

## Spearman's rho of Frank(theta) by quadrature, interpolated over a theta grid (as in the figures of the article).
.frank_rho_fun <- local({ f <- NULL; function() { if (is.null(f)) { ctx <- make_ctx(256); th <- sort(unique(c(seq(-35, -8.5, by = 0.5), seq(-8, 8, by = 0.1), seq(8.5, 35, by = 0.5))))
  rt <- sapply(th, function(t) if (abs(t) < 1e-6) 0 else .rho_of_tab(cop_table(list(family = 5, par = t, par2 = 0), ctx), ctx))
  f <<- function(theta) stats::approx(th, rt, theta, rule = 2)$y }; f } })
#' @rdname ccm_truth_pointwise
#' @export
ccm_truth <- function(setting = c("MIX", "FR1", "FR2")) {
  if (identical(setting, "MIX1")) setting <- "MIX"
  setting <- match.arg(setting)
  if (setting == "MIX") {
    pr <- function(V) { b <- stats::plogis(20 * as.matrix(V)[, 1] - 10); cbind(b, 1 - b) }
    return(ccm_truth_mixture(list(list(family = 5, par = 30, par2 = 0), list(family = 5, par = -30, par2 = 0)), pr,
      rho = function(V) { f <- .frank_rho_fun(); B <- pr(V); B[, 1] * f(30) + B[, 2] * f(-30) }))
  }
  th <- if (setting == "FR1") function(V) (4 * as.matrix(V)[, 1] - 2)^3 else function(V) { V <- as.matrix(V); (4 * V[, 1] * V[, 2] - 2)^3 }
  ccm_truth_pointwise(function(V) { t <- th(V); data.frame(family = ifelse(abs(t) < 1e-8, 0L, 5L), par = ifelse(abs(t) < 1e-8, 0, t), par2 = 0) },
                      rho = function(V) .frank_rho_fun()(th(V)))
}

## Grid table of the true copula at one parameter row: closed form for Frank and independence, quadrature engine otherwise.
.frank_cdf <- function(u, v, th) if (abs(th) < 1e-8) u * v else -log1p(expm1(-th * u) * expm1(-th * v) / expm1(-th)) / th
.truth_table <- function(fam, par, par2, N) {
  if (fam == 0 || (fam == 5 && abs(par) < 1e-8)) { t <- (0:N) / N; return(outer(t, t)) }
  if (fam == 5) { t <- (0:N) / N; C <- outer(t, t, function(a, b) .frank_cdf(a, b, par)); C[1, ] <- 0; C[, 1] <- 0; C[N + 1, ] <- t; C[, N + 1] <- t; return(C) }
  cop_grid_values(list(family = fam, par = par, par2 = par2), N)
}

#' True L2 risk at new conditioning values
#'
#' \eqn{R(v)=\int\{\hat C(w\mid v)-C(w\mid v)\}^2dw} at each row of \code{V}, by the quadrature engine (N = 512).
#' Its mean over new conditioning values is the risk reported in the simulation study.
#'
#' @param model A \code{ccm_model}, or a list of component fits (\code{family, par, par2}) together with \code{lambda}.
#' @param V Conditioning values.
#' @param truth A \code{ccm_truth}.
#' @param lambda Optional weights at \code{V} (computed if \code{NULL}).
#' @param cores Cores for the dissimilarities.
#' @return Numeric vector of pointwise risks.
#' @export
ccm_risk <- function(model, V, truth, lambda = NULL, cores = 1L) {
  fits <- if (inherits(model, "ccm_model")) lapply(seq_len(model$k), function(l) as.list(model$fits[l, c("family", "par", "par2")])) else model
  if (inherits(model, "ccm_model")) { V <- .as_V(V, .p_of(model$data)); lambda <- .lam(model, V, lambda, cores) }
  .risk_tabs(lapply(fits, cop_table, ctx = make_ctx(512)), as.matrix(lambda), as.matrix(V), truth, make_ctx(512))
}
.risk_tabs <- function(tabs, lam, V, truth, ctx) {
  M <- gram_param(tabs, ctx)
  if (truth$type == "mixture") {
    ot <- lapply(truth$components, cop_table, ctx = ctx); Gb <- gram_param(ot, ctx)
    Mlb <- matrix(sapply(tabs, function(tb) sapply(ot, function(ob) drop(crossprod(ctx$q0, (tb$C * ob$C) %*% ctx$q0)))), nrow = length(ot))
    B <- truth$weights(V)
    return(rowSums((lam %*% M) * lam) - 2 * rowSums(lam * (B %*% Mlb)) + rowSums((B %*% Gb) * B))
  }
  P <- truth$fit(V); QQ <- outer(ctx$q0, ctx$q0); PM <- matrix(NA_real_, nrow(V), length(tabs)); PT <- numeric(nrow(V))
  for (t in seq_len(nrow(V))) { Ct <- .truth_table(P$family[t], P$par[t], P$par2[t], ctx$N); Wt <- Ct * QQ
    PT[t] <- sum(Wt * Ct); for (l in seq_along(tabs)) PM[t, l] <- sum(Wt * tabs[[l]]$C) }
  rowSums((lam %*% M) * lam) - 2 * rowSums(lam * PM) + PT
}

#' Partial-copula benchmark risk
#'
#' Risk of the oracle partial copula \eqn{C^P=E_V C(\cdot\mid V)}, the best copula constant in \eqn{v} in
#' \eqn{L^2}, approximated by the average over the rows of \code{V}: \eqn{\mathrm{mean}_v\|C_v\|^2-\|C^P\|^2}.
#' @param V New conditioning values.
#' @param truth A \code{ccm_truth}.
#' @return The risk (a number).
#' @export
ccm_partial_risk <- function(V, truth) {
  ctx <- make_ctx(512); V <- as.matrix(V)
  if (truth$type == "mixture") { ot <- lapply(truth$components, cop_table, ctx = ctx); Gb <- gram_param(ot, ctx); B <- truth$weights(V); bb <- colMeans(B)
    return(mean(rowSums((B %*% Gb) * B)) - drop(bb %*% Gb %*% bb)) }
  P <- truth$fit(V); QQ <- outer(ctx$q0, ctx$q0); S <- matrix(0, ctx$N + 1, ctx$N + 1); sq <- 0
  key <- paste(P$family, P$par, P$par2)
  for (u in unique(key)) { j <- which(key == u)[1]; Ct <- .truth_table(P$family[j], P$par[j], P$par2[j], ctx$N); m <- sum(key == u)
    S <- S + m * Ct; sq <- sq + m * sum(QQ * Ct * Ct) }
  Cb <- S / nrow(V); sq / nrow(V) - sum(QQ * Cb * Cb)
}

#' New conditioning values used for the risks of the article
#'
#' 2000 conditioning values, common to all replicates and sample sizes: U(0,1) for p = 1 (seed 20261020) and the
#' t copula with correlation 0.5 and 3 degrees of freedom for p = 2 (seed 20261019).
#' @param p 1 or 2.
#' @return A matrix with p columns.
#' @export
ccm_fresh_V <- function(p) {
  x <- readRDS(system.file("extdata", if (p == 2) "vfresh_fr2.rds" else "vfresh_p1.rds", package = "ccmix"))
  as.matrix(x[, intersect(c("U2", "U3"), names(x)), drop = FALSE])
}

#' Simulators of the simulation settings
#'
#' Working pseudo-samples with exact CPITs, from the D-vines of Section 6.1 of the article (Section S6 of its
#' Supplementary Material). \code{"MIX"}: first tree Clayton(1.2) and Gumbel(3); conditional copula
#' \eqn{\mathrm{Frank}(30)} with probability \eqn{\mathrm{plogis}(20v-10)} and \eqn{\mathrm{Frank}(-30)}
#' otherwise. \code{"FR1"}: the same first tree and \eqn{\mathrm{Frank}((4v-2)^3)}.
#' \code{"FR2"}: the four-dimensional D-vine of Section 6 (conditioning pair from a t copula, conditional
#' copula \eqn{\mathrm{Frank}((4v_1v_2-2)^3)}). These reproduce the samples of the article for the same seeds
#' (e.g. \code{ccm_simulate_setting("FR2", 1500, 20261019)} is the bundled FR2 sample). \code{"MIX1"} is accepted
#' as an alias of \code{"MIX"}.
#' @param setting \code{"MIX"}, \code{"FR1"} or \code{"FR2"}.
#' @param n Sample size.
#' @param seed Seed.
#' @return A \code{ccm_data} object.
#' @export
ccm_simulate_setting <- function(setting = c("MIX", "FR1", "FR2"), n, seed) {
  if (identical(setting, "MIX1")) setting <- "MIX"
  setting <- match.arg(setting)
  RNGkind(kind = "Mersenne-Twister", normal.kind = "Inversion")
  if (setting == "MIX") {
    set.seed(seed)
    copC <- VineCopula::BiCop(3, 1.2); sim <- VineCopula::BiCopSim(n, copC); U1 <- sim[, 1]; U2 <- sim[, 2]
    h12 <- VineCopula::BiCopHfunc2(U1, U2, copC); b <- stats::plogis(20 * U2 - 10)
    W3 <- stats::runif(n); UCOMP <- stats::runif(n); U31d2 <- numeric(n)
    for (i in 1:n) U31d2[i] <- VineCopula::BiCopHinv1(h12[i], W3[i], VineCopula::BiCop(5, if (UCOMP[i] < b[i]) 30 else -30))
    copG <- VineCopula::BiCop(4, 3); U3 <- VineCopula::BiCopHinv1(U2, U31d2, copG); h32 <- VineCopula::BiCopHfunc2(U3, U2, copG)
    return(ccm_data(cbind(h12, h32), U2))
  }
  if (setting == "FR1") {
    set.seed(seed)
    copC <- VineCopula::BiCop(3, 1.2); sim <- VineCopula::BiCopSim(n, copC); U1 <- sim[, 1]; U2 <- sim[, 2]
    h12 <- VineCopula::BiCopHfunc2(U1, U2, copC); W3 <- stats::runif(n); tf <- (4 * U2 - 2)^3; U31d2 <- numeric(n)
    for (i in 1:n) U31d2[i] <- VineCopula::BiCopHinv1(h12[i], W3[i], VineCopula::BiCop(5, tf[i]))
    copG <- VineCopula::BiCop(4, 3); U3 <- VineCopula::BiCopHinv1(U2, U31d2, copG); h32 <- VineCopula::BiCopHfunc2(U3, U2, copG)
    return(ccm_data(cbind(h12, h32), U2))
  }
  z <- .sim_fr2(n, seed)$Ucond
  ccm_data(cbind(z$h13.2, z$h42.3), cbind(z$U2, z$U3))
}

## FR2 (p = 2): four-dimensional D-vine of Section 6.1.
.sim_fr2 <- function(n, seed_sim) {
  BiCop <- VineCopula::BiCop; BiCopSim <- VineCopula::BiCopSim; BiCopHfunc1 <- VineCopula::BiCopHfunc1
  BiCopHfunc2 <- VineCopula::BiCopHfunc2; BiCopHinv1 <- VineCopula::BiCopHinv1
  RNGkind(kind = "Mersenne-Twister", normal.kind = "Inversion"); set.seed(seed_sim)
  thetaC <- 1.2; thetaT1 <- 0.5; thetaT2 <- 3; thetaG <- 3
  copC <- BiCop(family = 3, par = thetaC); sim <- BiCopSim(n, copC); U1 <- sim[, 1]; U2 <- sim[, 2]
  h12 <- BiCopHfunc2(U1, U2, copC)
  b <- 1 / (1 + exp(-(20 * U2 - 10)))
  U31d2 <- c(); W3 <- stats::runif(n); ind <- c(); UCOMP <- stats::runif(n)
  for (i in 1:n) { ucomp <- UCOMP[i]
    if (ucomp < b[i]) { copF <- BiCop(family = 5, par = 30); ind[i] <- 1 } else { copF <- BiCop(family = 5, par = -30); ind[i] <- -1 }
    U31d2 <- c(U31d2, BiCopHinv1(h12[i], W3[i], copF)) }
  copG <- BiCop(family = 2, par = thetaT1, par2 = thetaT2); U3 <- BiCopHinv1(U2, U31d2, copG); h32 <- BiCopHfunc2(U3, U2, copG)
  copF.P <- BiCop(family = 5, par = 30); copF.N <- BiCop(family = 5, par = -30)
  h13.2 <- b * BiCopHfunc2(h12, h32, copF.P) + (1 - b) * BiCopHfunc2(h12, h32, copF.N)
  W4 <- stats::runif(n); tf <- (4 * U2 * U3 - 2)^3; U41d23 <- c()
  for (i in 1:n) { copF <- BiCop(family = 5, par = tf[i]); U41d23 <- c(U41d23, BiCopHinv1(h13.2[i], W4[i], copF)) }
  h23 <- BiCopHfunc1(U3, U2, copG); U42d3 <- c()
  for (i in 1:n) { if (U3[i] < 0.5) copF <- BiCop(family = 1, par = 0.5) else copF <- BiCop(family = 2, par = 0.5, par2 = 3)
    U42d3 <- c(U42d3, BiCopHinv1(h23[i], U41d23[i], copF)) }
  copGg <- BiCop(family = 4, par = thetaG); U4 <- BiCopHinv1(U3, U42d3, copGg); h43 <- BiCopHfunc2(U4, U3, copGg)
  copGauss <- BiCop(family = 1, par = 0.5); copT <- BiCop(family = 2, par = 0.5, par2 = 3); BG <- (U3 < 0.5) * 1
  h42.3 <- BG * BiCopHfunc1(h23, h43, copGauss) + (1 - BG) * BiCopHfunc1(h23, h43, copT)
  list(Ucond = data.frame(h13.2, h42.3, U2, U3, N = 1:n), U = data.frame(U1, U2, U3, U4))
}
