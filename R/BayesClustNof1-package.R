#' BayesClustNof1: Bayesian clustering and hierarchical models for series of N-of-1 trials
#'
#' All models of the accompanying paper (Al-Mamun and Chapple, 2026,
#' \href{https://arxiv.org/abs/2612.09767}{arXiv:2612.09767}):
#' \itemize{
#'   \item \code{\link{clustering_sampler}}: home-host clustering model, with a fixed
#'     clustering probability \eqn{p_c} or with \eqn{p_c} estimated
#'     (\code{estimate_pc = TRUE}); \eqn{p_c = 0} gives the hierarchical model and
#'     \eqn{p_c = 1} complete pooling;
#'   \item \code{\link{hierarchical_sampler}}: hierarchical model (global borrowing);
#'     with fixed variances, the no-pooling reference;
#'   \item \code{\link{dp_sampler}}: Dirichlet-process mixture, with the concentration
#'     estimated or fixed (\code{\link{calibrate_dp_kappa}} gives the calibrated value);
#'   \item \code{\link{exnex_sampler}}: exchangeability-nonexchangeability (EXNEX) model;
#'   \item \code{\link{mem_fit}}: two-stage multisource exchangeability model (MEM);
#'     with more than 10 other patients, the 10 most exchangeable sources are kept,
#'     as in the iterated MEM.
#' }
#' \code{\link{nof1_fit}} fits any of them from a data frame, and
#' \code{\link{patient_effects}} returns the patient-specific treatment effects of any
#' fit. \code{\link{estimate_partition}} gives the partition that minimizes the
#' posterior expected variation of information, and \code{\link{prior_n_clusters}}
#' the prior distribution of the number of clusters.
#' Data: \code{\link{nof1_example}} (simulated) and \code{\link{raynaud}}.
#' See \code{vignette("BayesClustNof1")} for a worked example.
#' @keywords internal
#' @useDynLib BayesClustNof1, .registration = TRUE
#' @importFrom Rcpp evalCpp
#' @importFrom stats quantile median
"_PACKAGE"
