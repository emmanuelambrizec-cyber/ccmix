#' Components of a fitted estimator
#'
#' One row per component, in increasing order of Spearman's rho: label (\code{C1}, ..., for the \code{top}
#' largest clusters, numbered by increasing rho), family and rotation, parameters (for rotated families, those
#' of the unrotated copula; a BB8 copula at the boundary \eqn{\delta=1} is reported as the Joe copula), Spearman's rho
#' and cluster size.
#' @inheritParams ccv_radius
#' @param top Number of labelled components.
#' @return A data frame.
#' @export
ccv_components <- function(fit, rule = NULL, which = c("sel", "ps"), top = 5L) {
  v <- .view(fit, rule, match.arg(which)); m <- v$model; rs <- .comp_rho(m); ft <- .fits_table(m)
  out <- data.frame(label = .labels(m, top), ft, rho_S = rs, size = m$sizes, family_code = m$fits$family, stringsAsFactors = FALSE)
  out <- out[order(out$rho_S), ]; rownames(out) <- NULL
  attr(out, "info") <- list(rule = v$rule, k = m$k, h = m$h, tau = m$tau, n = nrow(v$data))
  out
}

#' LaTeX table of the components
#'
#' A \code{booktabs} \code{tabular} with label, family (rotation as a superscript), parameters, Spearman's
#' rho and cluster size, preceded by a header row with \eqn{k_{sel}} and \eqn{\hat\tau}. Write it to a file and
#' \code{\\input} it inside a \code{table} environment.
#' @param comp Output of \code{\link{ccv_components}}.
#' @param digits Digits of the parameters and of rho.
#' @param header Optional header text (default: rule, \eqn{k} and \eqn{\hat\tau}).
#' @return A character string.
#' @export
ccv_components_latex <- function(comp, digits = 2, header = NULL) {
  f <- function(x) formatC(x, format = "f", digits = digits)
  fam <- ifelse(comp$rotation == "", comp$family, sprintf("%s$^{%s}$", comp$family, comp$rotation))
  par <- ifelse(comp$par2 == 0, sprintf("$%s$", f(comp$par)), sprintf("$(%s,\\ %s)$", f(comp$par), f(comp$par2)))
  lab <- ifelse(comp$label == "", "", sprintf("$C_{%s}$", sub("C", "", comp$label)))
  info <- attr(comp, "info")
  if (is.null(header) && !is.null(info)) header <- sprintf("\\(k=%d\\), \\(\\widehat\\tau=%s\\)", info$k, format(signif(info$tau, 2)))
  rows <- sprintf("%s & %s & %s & $%s$ & %d \\\\", lab, fam, par, f(comp$rho_S), comp$size)
  paste(c("\\begin{tabular}{@{}llcrr@{}}", "\\toprule", " & Family & Parameters & $\\rho_S$ & $n_\\ell$ \\\\", "\\midrule",
          if (!is.null(header)) sprintf("\\multicolumn{5}{@{}l}{%s} \\\\", header), rows, "\\bottomrule", "\\end{tabular}"), collapse = "\n")
}
