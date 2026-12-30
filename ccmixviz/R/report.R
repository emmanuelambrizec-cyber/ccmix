#' Write every figure and table of a fit to a folder
#'
#' The graphical pipeline in one call. For each bandwidth rule of the fit (and, when \eqn{k_{ps}\neq k_{sel}},
#' for both resolutions), it writes:
#' \itemize{
#'   \item \code{01_eda_<rule>}: exploratory analysis (\code{\link{ccv_eda}});
#'   \item \code{02_calibration_<rule>}: bandwidth, selection of the resolution and radius (\code{\link{ccv_calibration}});
#'   \item \code{03_model_<rule>_<k>}: the fitted model (\code{\link{ccv_model}});
#'   \item \code{04_weights_<rule>_<k>} (\eqn{p=2}): weight surfaces of every component (\code{\link{ccv_weight_surfaces}});
#'   \item \code{05_local_risk_<rule>_<k>} (simulations with new conditioning values): \code{\link{ccv_local_risk}};
#'   \item \code{components_<rule>_<k>.csv} and \code{.tex}: \code{\link{ccv_components}} and \code{\link{ccv_components_latex}};
#'   \item \code{summary.txt}: \code{summary(fit)}.
#' }
#' A figure that fails is skipped with a warning, so that one problem does not stop the report.
#' @inheritParams ccv_model
#' @inheritParams ccv_weight_surfaces
#' @param dir Output folder (created if needed).
#' @param rules Bandwidth rules to report (default: all in the fit).
#' @param device File type passed to \code{ggplot2::ggsave} (\code{"pdf"} or \code{"png"}).
#' @param width Width of the figures in inches; heights follow the layout.
#' @param verbose Print the files written.
#' @return Invisibly, the paths of the files written.
#' @examples
#' \dontrun{
#' fit <- readRDS("fit.rds")
#' ccv_report(fit, "figures")
#' ## FR2-type simulation: weights along v1 v2 and the independence curve v1 v2 = 0.5
#' ccv_report(fit, "figures", index = function(V) V[, 1] * V[, 2], level = 0.5, index_label = "v1 v2")
#' }
#' @export
ccv_report <- function(fit, dir, rules = names(fit$h), truth = NULL, top = 5L, index = NULL, level = NULL, index_label = "index",
                       device = "pdf", width = 7.6, cores = 1L, verbose = TRUE) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE); files <- character(0); p <- .p(fit$data)
  if (is.null(truth)) truth <- fit$truth
  save <- function(name, expr, w, h) {
    f <- file.path(dir, paste0(name, ".", device))
    g <- tryCatch(expr, error = function(e) { warning(name, ": ", conditionMessage(e), call. = FALSE); NULL })
    if (is.null(g)) return(invisible(NULL))
    ggsave(f, g, width = w, height = h, device = device); files <<- c(files, f); if (verbose) message("  ", f)
  }
  for (r in rules) {
    if (verbose) message("Rule: ", r)
    save(sprintf("01_eda_%s", r), ccv_eda(fit, r, truth = truth), width * if (p == 1) 0.85 else 1, if (p == 1) 2.9 else 2.6)
    save(sprintf("02_calibration_%s", r), ccv_calibration(fit, r), width, 2.9)
    s <- ccmix::ccm_selection(fit, r); which <- if (s$k_ps != s$k_sel) c("sel", "ps") else "sel"
    for (wh in which) {
      k <- if (wh == "sel") s$k_sel else s$k_ps; tag <- sprintf("%s_k%d", r, k)
      save(sprintf("03_model_%s", tag), ccv_model(fit, r, wh, truth = truth, top = top, index = index, index_label = index_label, cores = cores),
           width * if (p == 1) 0.9 else 1, if (p == 1) 4 else if (is.null(index)) 2.8 else 5.2)
      if (p == 2) save(sprintf("04_weights_%s", tag), ccv_weight_surfaces(fit, r, wh, top = top, index = index, level = level, cores = cores),
                       width, 0.7 + 1.3 * ceiling(ccmix::ccm_model(fit, r, wh)$k / 6))
      m <- ccmix::ccm_model(fit, r, wh)
      if (!is.null(m$Vnew) && (!is.null(m$risk_new) || !is.null(truth)))
        save(sprintf("05_local_risk_%s", tag), ccv_local_risk(fit, r, wh, truth = truth, index = index, level = level), width * 0.55, 3)
      cp <- ccv_components(fit, r, wh, top)
      f <- file.path(dir, sprintf("components_%s.csv", tag)); utils::write.csv(cp, f, row.names = FALSE); files <- c(files, f)
      f <- file.path(dir, sprintf("components_%s.tex", tag)); writeLines(ccv_components_latex(cp), f); files <- c(files, f)
    }
  }
  f <- file.path(dir, "summary.txt"); writeLines(utils::capture.output(print(summary(fit))), f); files <- c(files, f)
  if (verbose) message("Written: ", length(files), " files in ", dir)
  invisible(files)
}
