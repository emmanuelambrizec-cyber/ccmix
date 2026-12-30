## Likelihood-calibrated resolution-k estimators (Section 4.6) on one sample.

## One estimator: raw partition at k0 -> absorption -> components -> radius by LCPL.
.fit_one <- function(data, D, hier, k0, h, m_min, tau_grid, ctx, cache) {
  g <- ccm_absorb(ccm_raw_groups(hier, k0), data, h, m_min, ctx, cache)
  n_abs <- attr(g, "n_absorptions")
  g <- g[order(-lengths(g), names(g))]; K <- length(g)
  fits <- lapply(g, .fit_bicop, d = data, cache = cache)
  lab <- integer(nrow(data)); for (l in 1:K) lab[g[[l]]] <- l
  lc <- ccm_lcpl(data, D, g, fits, tau_grid); jt <- which.max(attr(lc, "sum"))
  structure(list(k = K, k0 = k0, h = h, m_min = m_min, tau = tau_grid[jt], tau_grid = tau_grid, lcpl = as.numeric(lc),
                 groups = g, lab = lab, sizes = lengths(g), n_absorptions = n_abs,
                 fits = data.frame(family = sapply(fits, function(f) as.integer(f$family)), par = sapply(fits, function(f) as.numeric(f$par)),
                                   par2 = sapply(fits, function(f) as.numeric(f$par2)), row.names = NULL),
                 data = data), class = "ccm_model")
}

#' Resolution-indexed estimators on a sample
#'
#' Builds the likelihood-calibrated resolution-\eqn{k} estimators \eqn{\hat C_{[k]}} of Section 4 on
#' \code{data}: hierarchy, mature path, absorption, component families by AIC, and radius
#' \eqn{\hat\tau_k} by LCPL. By default every available resolution is fitted; \code{k} restricts the fit to
#' the requested resolutions (the nearest available one is used when a requested \eqn{k} is not on the path).
#'
#' @param data A \code{ccm_data} object.
#' @param h Bandwidth.
#' @param D Optional dissimilarity matrix of \code{data} at \code{h} (computed if \code{NULL}).
#' @param k Optional vector of requested resolutions.
#' @param m_min Minimum component size.
#' @param k0_max Largest raw resolution.
#' @param tau_grid Radius grid.
#' @param cores Cores for the dissimilarity.
#' @return A list of \code{ccm_model} objects named \code{k<k>}, with attributes \code{path} and \code{D}.
#' @export
ccm_resolutions <- function(data, h, D = NULL, k = NULL, m_min = 20L, k0_max = 60L, tau_grid = ccm_tau_grid(), cores = 1L) {
  data <- .as_internal(data)
  if (is.null(D)) D <- ccm_dissimilarity(data, h, cores = cores)$D
  hier <- ccm_hierarchy(D); path <- ccm_mature_path(hier, m_min, k0_max)
  if (!is.null(k)) {
    kk <- sapply(k, function(x) as.integer(if (x %in% path$k) x else path$k[order(abs(path$k - x), path$k)][1]))
    path <- path[path$k %in% unique(kk), , drop = FALSE]
  }
  ctx <- make_ctx(512); cache <- .new_cache()
  res <- lapply(path$k0, function(k0) .fit_one(data, D, hier, k0, h, m_min, tau_grid, ctx, cache))
  names(res) <- paste0("k", sapply(res, function(m) m$k))
  attr(res, "path") <- path; attr(res, "D") <- D; attr(res, "hierarchy") <- hier
  res
}

#' Final estimator
#'
#' The final estimator of Section 5.5: the procedure of Section 4 applied to the full working pseudo-sample
#' at the selected bandwidth and resolution, with its own clustering, components and radius.
#'
#' @inheritParams ccm_resolutions
#' @param k Selected resolution (e.g. \eqn{k_{sel}} or \eqn{k_{ps}}).
#' @return A \code{ccm_model}.
#' @export
ccm_final <- function(data, h, k, D = NULL, m_min = 20L, k0_max = 60L, tau_grid = ccm_tau_grid(), cores = 1L) {
  r <- ccm_resolutions(data, h, D = D, k = k, m_min = m_min, k0_max = k0_max, tau_grid = tau_grid, cores = cores)
  m <- r[[1]]; m$k_requested <- k
  if (m$k != k) warning(sprintf("k = %d is not available on the full-sample mature path; the nearest available k = %d is used.", k, m$k))
  m
}

#' @export
print.ccm_model <- function(x, ...) {
  cat(sprintf("Conditional-copula mixture: k = %d components, h = %.3f, tau = %s, n = %d, p = %d\n",
              x$k, x$h, format(x$tau), nrow(x$data), .p_of(x$data)))
  print(ccm_table_components(x), row.names = FALSE, digits = 3)
  invisible(x)
}
