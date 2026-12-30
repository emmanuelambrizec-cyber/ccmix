## Simulator of FR2 (p = 2): a four-dimensional non-simplified D-vine (Section 6.1).
## Truth: (h13.2, h42.3) | (U2, U3) ~ Frank(theta), theta = (4 U2 U3 - 2)^3; (U2, U3) ~ t copula (rho = 0.5, nu = 3).
sim_fr2 <- function(n, seed_sim) {
  suppressMessages(library(VineCopula))
  RNGkind(kind = "Mersenne-Twister", normal.kind = "Inversion"); set.seed(seed_sim)
  thetaC <- 1.2; thetaT1 <- 0.5; thetaT2 <- 3; thetaG <- 3
  copC <- BiCop(family = 3, par = thetaC); sim <- BiCopSim(n, copC); U1 <- sim[, 1]; U2 <- sim[, 2]
  h12 <- BiCopHfunc2(U1, U2, copC)
  b <- 1 / (1 + exp(-(20 * U2 - 10)))
  U31d2 <- c(); W3 <- runif(n); ind <- c(); UCOMP <- runif(n)
  for (i in 1:n) { ucomp <- UCOMP[i]
    if (ucomp < b[i]) { copF <- BiCop(family = 5, par = 30); ind[i] <- 1 } else { copF <- BiCop(family = 5, par = -30); ind[i] <- -1 }
    U31d2 <- c(U31d2, BiCopHinv1(h12[i], W3[i], copF)) }
  copG <- BiCop(family = 2, par = thetaT1, par2 = thetaT2); U3 <- BiCopHinv1(U2, U31d2, copG); h32 <- BiCopHfunc2(U3, U2, copG)
  copF.P <- BiCop(family = 5, par = 30); copF.N <- BiCop(family = 5, par = -30)
  h13.2 <- b * BiCopHfunc2(h12, h32, copF.P) + (1 - b) * BiCopHfunc2(h12, h32, copF.N)
  W4 <- runif(n); tf <- (4 * U2 * U3 - 2)^3; U41d23 <- c()
  for (i in 1:n) { copF <- BiCop(family = 5, par = tf[i]); U41d23 <- c(U41d23, BiCopHinv1(h13.2[i], W4[i], copF)) }
  h23 <- BiCopHfunc1(U3, U2, copG); U42d3 <- c()
  for (i in 1:n) { if (U3[i] < 0.5) copF <- BiCop(family = 1, par = 0.5) else copF <- BiCop(family = 2, par = 0.5, par2 = 3)
    U42d3 <- c(U42d3, BiCopHinv1(h23[i], U41d23[i], copF)) }
  copGg <- BiCop(family = 4, par = thetaG); U4 <- BiCopHinv1(U3, U42d3, copGg); h43 <- BiCopHfunc2(U4, U3, copGg)
  copGauss <- BiCop(family = 1, par = 0.5); copT <- BiCop(family = 2, par = 0.5, par2 = 3); BG <- (U3 < 0.5) * 1
  h42.3 <- BG * BiCopHfunc1(h23, h43, copGauss) + (1 - BG) * BiCopHfunc1(h23, h43, copT)
  list(Ucond = data.frame(h13.2, h42.3, U2, U3, N = 1:n), U = data.frame(U1, U2, U3, U4), check_h42.3 = max(abs(h42.3 - U41d23)))
}
## Hilbert-curve index on a 2^ord grid (standard xy2d algorithm, vectorized); used to stratify the folds for p = 2.
hilbert_d <- function(u, v, ord = 10L) {
  N <- 2L^ord; x <- as.integer(pmin(floor(u * N), N - 1)); y <- as.integer(pmin(floor(v * N), N - 1)); d <- numeric(length(x)); s <- N %/% 2L
  while (s >= 1L) { rx <- as.integer(bitwAnd(x, s) > 0); ry <- as.integer(bitwAnd(y, s) > 0); d <- d + as.numeric(s)^2 * bitwXor(3L * rx, ry)
    fl <- ry == 0L & rx == 1L; x[fl] <- N - 1L - x[fl]; y[fl] <- N - 1L - y[fl]
    sw <- ry == 0L; t <- x[sw]; x[sw] <- y[sw]; y[sw] <- t; s <- s %/% 2L }
  d }
