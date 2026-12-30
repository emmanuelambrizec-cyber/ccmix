test_that("exact L2 integral of step copulas matches a brute-force grid", {
  set.seed(1); a <- cbind(runif(6), runif(6), rep(1 / 6, 6)); b <- cbind(runif(4), runif(4), rep(1 / 4, 4))
  cdf <- function(P, x, y) sum(P[, 3] * (P[, 1] <= x) * (P[, 2] <= y))
  g <- (seq_len(400) - 0.5) / 400
  brute <- mean(outer(g, g, Vectorize(function(x, y) (cdf(a, x, y) - cdf(b, x, y))^2)))
  expect_equal(ccmix:::cpp_l2_squared(a, b), brute, tolerance = 2e-2)
  expect_equal(ccmix:::cpp_l2_squared(a, a), 0)
})

test_that("quadrature reproduces Spearman's rho of the independence and Frank copulas", {
  ctx <- ccmix:::make_ctx(256)
  r0 <- ccmix:::.rho_of_tab(ccmix:::cop_table(list(family = 0, par = 0, par2 = 0), ctx), ctx)
  r5 <- ccmix:::.rho_of_tab(ccmix:::cop_table(list(family = 5, par = 5, par2 = 0), ctx), ctx)
  expect_equal(r0, 0, tolerance = 1e-8)
  g <- (seq_len(300) - 0.5) / 300; G <- expand.grid(g, g)
  ref <- 12 * mean(VineCopula::BiCopCDF(G[, 1], G[, 2], 5, 5)) - 3       # midpoint rule, independent of the engine
  expect_equal(r5, ref, tolerance = 1e-4)
})

test_that("folds are balanced and stratified", {
  d <- ccm_simulate_setting("MIX", 103, 7); f <- ccm_folds(d, 5, 3)
  expect_true(all(table(f) %in% c(20, 21)))
  o <- order(d$v1); expect_true(all(sapply(split(f[o], ceiling(seq_along(o) / 5))[1:20], function(z) length(unique(z)) == 5)))
})

test_that("ball weights sum to one and fall back to global frequencies", {
  Dx <- rbind(c(0.1, 0.2, 0.9), c(5, 5, 5)); w <- ccm_ball_weights(Dx, c(1, 1, 2), 2, 0.5)
  expect_equal(rowSums(w), c(1, 1)); expect_equal(w[2, ], c(2, 1) / 3); expect_equal(w[1, ], c(1, 0))
})

test_that("grids follow the article", {
  expect_equal(range(ccm_h_grid(1)), c(0.010, 0.500)); expect_equal(range(ccm_h_grid(2)), c(0.010, 0.706))
  tg <- ccm_tau_grid(); expect_true(is.infinite(tail(tg, 1))); expect_equal(length(tg), 139)
})
