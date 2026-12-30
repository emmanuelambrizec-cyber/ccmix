#' ccmix: conditional copulas as finite mixtures with copula-space ball weights
#'
#' The estimator is \eqn{\hat C(\cdot\mid v)=\sum_{\ell=1}^k\lambda_\ell^{\hat\tau}(v)\hat C_\ell}, with parametric
#' components fitted to clusters of a candidate-copula dissimilarity and weights given by cluster frequencies in
#' dissimilarity balls. The main entry point is \code{\link{ccm_pipeline}}; the individual stages are
#' \code{\link{ccm_folds}}, \code{\link{ccm_bandwidth}}, \code{\link{ccm_dissimilarity}}, \code{\link{ccm_hierarchy}},
#' \code{\link{ccm_mature_path}}, \code{\link{ccm_absorb}}, \code{\link{ccm_lcpl}}, \code{\link{ccm_resolutions}},
#' \code{\link{ccm_cv}}, \code{\link{ccm_select}} and \code{\link{ccm_final}}. Fitted models are evaluated with
#' \code{\link{ccm_weights}}, \code{\link{ccm_cdf}}, \code{\link{ccm_pdf}}, \code{\link{ccm_hfunc}},
#' \code{\link{ccm_hinv}}, \code{\link{ccm_simulate}} and \code{\link{ccm_rho}}.
#' @keywords internal
#' @useDynLib ccmix, .registration = TRUE
#' @importFrom Rcpp evalCpp
"_PACKAGE"

utils::globalVariables(".data")
