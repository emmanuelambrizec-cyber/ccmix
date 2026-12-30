#' ccmixviz: figures for conditional-copula mixtures fitted with ccmix
#'
#' A graphical pipeline for the output of \code{ccmix::ccm_pipeline()}, from the exploratory analysis of the
#' working pseudo-sample to the fitted model:
#' \describe{
#'   \item{Exploratory analysis}{\code{\link{ccv_eda}}: CPIT pairs and the reference conditional Spearman's rho.}
#'   \item{Calibration}{\code{\link{ccv_bandwidth}}, \code{\link{ccv_selection}}, \code{\link{ccv_radius}} and
#'     \code{\link{ccv_calibration}}, which puts the three together.}
#'   \item{Fitted model}{\code{\link{ccv_model}} (conditional rho and weights), \code{\link{ccv_weight_surfaces}}
#'     (weights of every component as contour surfaces when p = 2), \code{\link{ccv_components}} and
#'     \code{\link{ccv_components_latex}}, and \code{\link{ccv_local_risk}} in simulations.}
#'   \item{Report}{\code{\link{ccv_report}} writes all figures and tables of a fit to a folder.}
#' }
#' Every figure function returns a ggplot2 or patchwork object, so it can be modified and saved with
#' \code{ggplot2::ggsave()}.
#' @keywords internal
"_PACKAGE"
