## Summary tables.

#' Summary tables
#'
#' \code{ccm_table_components(model)}: one row per component of a fitted model, ordered as stored (by size):
#' family, parameters, Kendall's tau, Spearman's rho, cluster size and share (the global weights
#' \eqn{\hat\pi_\ell}) and, when stored, the mean weight at the new conditioning values.
#' \code{ccm_table_selection(sel)}: one row per compared resolution: confidence-set p-value and membership,
#' dispersion relative to its minimum, mean held-out log score and Brier score, and, with a truth,
#' \eqn{\bar R(k)} relative to the oracle; columns mark \eqn{k_{sel}}, \eqn{k_{ps}} and \eqn{k^\circ}.
#' \code{ccm_table_bandwidth(fit)}: fold-wise and median bandwidths of each rule.
#' @param model A \code{ccm_model}.
#' @param sel A \code{ccm_selection}.
#' @param fit A \code{ccm_fit}.
#' @return A data frame.
#' @export
ccm_table_components <- function(model) {
  f <- model$fits; rho <- .component_rho(model)
  out <- data.frame(component = seq_len(model$k), family = VineCopula::BiCopName(f$family, short = FALSE), par = f$par, par2 = f$par2,
                    tau_K = mapply(function(a, b, c) VineCopula::BiCopPar2Tau(a, b, c), f$family, f$par, f$par2),
                    rho_S = rho, size = as.integer(model$sizes), share = as.numeric(model$sizes) / sum(model$sizes), stringsAsFactors = FALSE, row.names = NULL)
  if (!is.null(model$lambda_new)) out$mean_weight_new <- colMeans(model$lambda_new)
  out
}

#' @rdname ccm_table_components
#' @export
ccm_table_selection <- function(sel) {
  out <- data.frame(k = sel$Ks, p_value = sel$p, in_A = sel$inA, disp_rel = sel$disp / min(sel$disp[sel$inA]),
                    log_score = colMeans(sel$LS), brier = colMeans(sel$BS), row.names = NULL)
  if (!is.null(sel$Rbar)) out$Rbar_rel <- sel$Rbar / min(sel$Rbar)
  out$mark <- trimws(paste(ifelse(out$k == sel$k_sel, "sel", ""), ifelse(out$k == sel$k_ps, "ps", ""),
                           if (!is.null(sel$k_oracle)) ifelse(out$k == sel$k_oracle, "oracle", "") else ""))
  out
}
#' @rdname ccm_table_components
#' @export
ccm_table_bandwidth <- function(fit) {
  if (!length(fit$bandwidth)) return(data.frame(rule = "fixed", h = fit$h[[1]]))
  do.call(rbind, lapply(fit$bandwidth, function(b) { x <- as.data.frame(t(b$h_folds)); names(x) <- paste0("fold", seq_along(b$h_folds))
    cbind(rule = b$rule, x, median = b$h) }))
}
