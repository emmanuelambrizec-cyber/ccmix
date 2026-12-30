## True conditional copula of FR1 and FR2: C(. | v) = Frank(theta(v)), independence if |theta| < 1e-8.
##   FR1 (p = 1): theta = (4 U2 - 2)^3;   FR2 (p = 2): theta = (4 U2 U3 - 2)^3.
## Exact pointwise risk R(v) = ||sum_l lambda_l(v) C_l - C_v||^2 on the quadrature grid (no interpolation in theta).
theta_of <- function(U) if ("U3" %in% names(U)) (4 * U$U2 * U$U3 - 2)^3 else (4 * U$U2 - 2)^3
frank_cdf <- function(u, v, th) if (abs(th) < 1e-8) u * v else -log1p(expm1(-th * u) * expm1(-th * v) / expm1(-th)) / th
frank_table <- function(th, N) { t <- (0:N) / N; C <- outer(t, t, function(a, b) frank_cdf(a, b, th)); C[1, ] <- 0; C[, 1] <- 0; C[N + 1, ] <- t; C[, N + 1] <- t; C }
## <C_l, C_theta> (n x K) and ||C_theta||^2 (n)
truth_inner <- function(fits_tab, theta, ctx) {
  K <- length(fits_tab); PM <- matrix(NA_real_, length(theta), K); PT <- numeric(length(theta)); QQ <- outer(ctx$q0, ctx$q0)
  for (t in seq_along(theta)) { Ct <- frank_table(theta[t], ctx$N); W <- Ct * QQ
    PT[t] <- sum(W * Ct); for (l in 1:K) PM[t, l] <- sum(W * fits_tab[[l]]$C) }
  list(PM = PM, PT = PT)
}
oracle_fr <- function(Ute) list(type = "point", theta = theta_of(Ute))
