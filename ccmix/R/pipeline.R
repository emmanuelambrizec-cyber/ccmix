## The complete procedure (Algorithm 2 of the article).

#' Resolution-selected conditional-copula estimator (complete procedure)
#'
#' Runs Algorithm 2 of the article on a working pseudo-sample:
#' \enumerate{
#'  \item folds stratified in the conditioning variables (\code{\link{ccm_folds}});
#'  \item bandwidth by each requested rule within every training set, median over training sets
#'    (\code{\link{ccm_bandwidth}}), unless \code{h} is given;
#'  \item for each distinct bandwidth: out-of-fold evaluation of the resolution-indexed estimators
#'    (\code{\link{ccm_cv}}), confidence set and selection of \eqn{k_{sel}} and \eqn{k_{ps}} (\code{\link{ccm_select}});
#'  \item final estimators on the full sample at \eqn{k_{sel}} and \eqn{k_{ps}} (\code{\link{ccm_final}}).
#' }
#' Seeds derive from \code{seed}: folds \code{seed + 1}; bandwidth subsamples \code{seed + 10 + q}; inner splits
#' \code{seed + 20 + q}; multiplier bootstrap \code{seed + 30}.
#'
#' With \code{dir}, every stage is saved and a relaunch resumes where it stopped; this is recommended for
#' \eqn{n} in the thousands, where the complete procedure takes hours of CPU time (see the README).
#'
#' @param data A \code{ccm_data} object.
#' @param rules Bandwidth rules: any of \code{"rho"} (heuristic) and \code{"brier"} (proper).
#' @param h Optional fixed bandwidth (skips the bandwidth stage; \code{rules} is then ignored).
#' @param folds Optional fold labels (default: \code{ccm_folds(data, Q, seed + 1)}).
#' @param Q Number of folds.
#' @param seed Base seed.
#' @param truth Optional \code{ccm_truth} (simulations only): adds held-out true risks and the oracle resolution.
#' @param Vnew Optional new conditioning values: the final estimators' weights are stored there and, with a
#'   truth, their risk is computed.
#' @param control See \code{\link{ccm_control}}.
#' @param h_grid Bandwidth grid (default \code{\link{ccm_h_grid}}).
#' @param cores Number of cores.
#' @param dir Optional directory for checkpoints.
#' @param verbose Print progress.
#' @return An object of class \code{ccm_fit}; see \code{\link{summary.ccm_fit}}.
#' @examples
#' \dontrun{
#' d <- ccm_simulate_setting("FR1", 500, seed = 1)
#' fit <- ccm_pipeline(d, rules = c("rho", "brier"), seed = 1, cores = 4)
#' summary(fit)
#' }
#' @export
ccm_pipeline <- function(data, rules = c("rho", "brier"), h = NULL, folds = NULL, Q = 5L, seed = 1L, truth = NULL,
                         Vnew = NULL, control = ccm_control(), h_grid = NULL, cores = 1L, dir = NULL, verbose = TRUE) {
  data <- .as_internal(data); p <- .p_of(data); T0 <- proc.time()[3]; secs <- list()
  ck <- function(name) if (is.null(dir)) NULL else file.path(dir, name)
  stage <- function(name, expr) { f <- ck(name); if (!is.null(f) && file.exists(f)) return(readRDS(f)); x <- expr; if (!is.null(f)) .save(x, f); x }
  if (!is.null(dir)) dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  if (is.null(folds)) folds <- ccm_folds(data, Q, seed + 1L)
  if (!is.null(Vnew)) Vnew <- .as_V(Vnew, p)
  msg <- function(...) if (verbose) message(...)
  msg(sprintf("ccmix: n = %d, p = %d, %d folds, %d cores", nrow(data), p, max(folds), cores))
  ## 1. bandwidth
  bw <- list()
  if (is.null(h)) {
    for (r in rules) { t0 <- proc.time()[3]; msg("Bandwidth, rule: ", r)
      bw[[r]] <- stage(sprintf("bandwidth_%s.rds", r), ccm_bandwidth(data, folds, r, grid = h_grid, seed = seed, control = control, cores = cores, verbose = verbose))
      secs[[paste0("bandwidth_", r)]] <- proc.time()[3] - t0 }
    hv <- vapply(bw, function(b) b$h, 1)
  } else hv <- c(fixed = h)
  hs <- sort(unique(hv[!is.na(hv)])); if (!length(hs)) stop("No rule produced a bandwidth.")
  ## 2-4. per distinct bandwidth
  per_h <- list()
  for (hh in hs) { tag <- sprintf("h%04d", round(1e4 * hh)); msg(sprintf("h = %.3f (%s)", hh, paste(names(hv)[hv == hh], collapse = ", ")))
    t0 <- proc.time()[3]
    cv <- ccm_cv(data, folds, hh, control = control, truth = truth, cores = cores, dir = if (is.null(dir)) NULL else file.path(dir, "folds"), verbose = verbose)
    secs[[paste0("cv_", tag)]] <- proc.time()[3] - t0; t0 <- proc.time()[3]
    sel <- stage(sprintf("selection_%s.rds", tag), ccm_select(cv, seed = seed + 30L, control = control))
    msg(sprintf("  A = {%s}, k_sel = %d, k_ps = %d", paste(sel$Ks[sel$inA], collapse = ","), sel$k_sel, sel$k_ps))
    Df <- stage(sprintf("Dfull_%s.rds", tag), ccm_dissimilarity(data, hh, Vnew = Vnew, cores = cores))
    ks <- unique(c(sel$k_sel, sel$k_ps))
    fins <- lapply(ks, function(k) stage(sprintf("final_%s_k%d.rds", tag, k), {
      m <- ccm_final(data, hh, k, D = Df$D, m_min = control$m_min, k0_max = control$k0_max); m$rhoS <- .component_rho(m)
      if (!is.null(Vnew)) { m$Vnew <- Vnew; m$lambda_new <- ccm_ball_weights(Df$Dx, m$lab, m$k, m$tau)
        if (!is.null(truth)) { m$risk_new <- ccm_risk(m, Vnew, truth, lambda = m$lambda_new); m$risk <- mean(m$risk_new) } }
      m }))
    names(fins) <- paste0("k", ks)
    secs[[paste0("final_", tag)]] <- proc.time()[3] - t0
    per_h[[tag]] <- list(h = hh, rules = names(hv)[hv == hh], cv = cv, selection = sel, final = fins)
    msg(sprintf("  final: %s", paste(sprintf("k = %d (tau = %s)", sapply(fins, `[[`, "k"), sapply(fins, function(m) format(m$tau))), collapse = "; ")))
  }
  secs$total <- proc.time()[3] - T0
  structure(list(data = data, folds = folds, seed = seed, bandwidth = bw, h = hv, per_h = per_h, truth = truth, Vnew = Vnew,
                 control = control, seconds = unlist(secs)), class = "ccm_fit")
}

#' Accessors for a complete fit
#'
#' \code{ccm_model(fit, rule, which)} returns the final estimator for a bandwidth rule at \eqn{k_{sel}}
#' (\code{which = "sel"}) or \eqn{k_{ps}} (\code{"ps"}); \code{ccm_selection(fit, rule)} its selection object.
#' @param fit A \code{ccm_fit}.
#' @param rule \code{"rho"}, \code{"brier"} or \code{"fixed"} (default: the first available).
#' @param which \code{"sel"} or \code{"ps"}.
#' @return A \code{ccm_model} or a \code{ccm_selection}.
#' @export
ccm_model <- function(fit, rule = names(fit$h)[1], which = c("sel", "ps")) {
  which <- match.arg(which); z <- .per_h(fit, rule); k <- if (which == "sel") z$selection$k_sel else z$selection$k_ps
  z$final[[paste0("k", k)]]
}
#' @rdname ccm_model
#' @export
ccm_selection <- function(fit, rule = names(fit$h)[1]) .per_h(fit, rule)$selection
.per_h <- function(fit, rule) { hh <- fit$h[[rule]]; if (is.null(hh) || is.na(hh)) stop("No bandwidth for rule '", rule, "'.")
  fit$per_h[[sprintf("h%04d", round(1e4 * hh))]] }

#' Summary of a complete fit
#'
#' One row per bandwidth rule: selected bandwidth (and its fold-wise values), compared resolutions, confidence
#' set, \eqn{k_{sel}} and \eqn{k_{ps}} with their radii, and, in simulations, the held-out risk ratios
#' \eqn{\bar R(k)/\bar R(k^\circ)} and the risks at the new conditioning values.
#' @param object A \code{ccm_fit}.
#' @param ... Unused.
#' @return A data frame (printed).
#' @export
summary.ccm_fit <- function(object, ...) {
  rows <- lapply(names(object$h), function(r) { z <- .per_h(object, r); s <- z$selection
    ms <- z$final[[paste0("k", s$k_sel)]]; mp <- z$final[[paste0("k", s$k_ps)]]
    out <- data.frame(rule = r, h = z$h, h_folds = if (length(object$bandwidth)) paste(sprintf("%.3f", object$bandwidth[[r]]$h_folds), collapse = " ") else NA,
      K_cv = paste(s$Ks, collapse = " "), A = paste(s$Ks[s$inA], collapse = " "), k_sel = s$k_sel, tau_sel = ms$tau,
      k_ps = s$k_ps, tau_ps = mp$tau, stringsAsFactors = FALSE)
    if (!is.null(s$Rbar)) { out$k_oracle <- s$k_oracle; out$Rbar_ratio_sel <- s$Rbar[s$Ks == s$k_sel] / min(s$Rbar); out$Rbar_ratio_ps <- s$Rbar[s$Ks == s$k_ps] / min(s$Rbar) }
    if (!is.null(ms$risk)) { out$risk_sel_1e4 <- 1e4 * ms$risk; out$risk_ps_1e4 <- 1e4 * mp$risk }
    out })
  S <- do.call(rbind, rows)
  if (!is.null(object$truth) && !is.null(object$Vnew)) attr(S, "partial_risk_1e4") <- 1e4 * ccm_partial_risk(object$Vnew, object$truth)
  class(S) <- c("summary.ccm_fit", class(S)); S
}
#' @export
print.summary.ccm_fit <- function(x, ...) {
  cat("Resolution-selected conditional-copula estimator\n")
  y <- x; class(y) <- "data.frame"; print(y, row.names = FALSE, digits = 4)
  if (!is.null(attr(x, "partial_risk_1e4"))) cat(sprintf("Partial-copula benchmark risk (x1e-4): %.3f\n", attr(x, "partial_risk_1e4")))
  invisible(x)
}
#' @export
print.ccm_fit <- function(x, ...) { print(summary(x)); invisible(x) }
