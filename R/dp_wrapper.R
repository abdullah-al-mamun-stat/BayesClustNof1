#' Dirichlet-process mixture model for series of N-of-1 trials
#'
#' Fits a Dirichlet-process (DP) mixture to the patient means and to the
#' treatment effects, \eqn{\beta_i \mid G \sim G} with
#' \eqn{G \sim DP\{\kappa, N(m, \tau^2)\}} (likewise for \eqn{\mu_i}), with the base
#' distribution and priors of \code{\link{clustering_sampler}}: \eqn{m} flat and
#' \eqn{\tau} half-Cauchy. Like the clustering model, the DP mixture contains the
#' hierarchical model (\eqn{\kappa \to \infty}) and complete pooling
#' (\eqn{\kappa \to 0}); its partition prior is the product partition model with
#' cohesion \eqn{\kappa (n-1)!}, which favors one large cluster. The clusters are
#' updated with Algorithm 8 of Neal (2000) (three auxiliary values), every cluster
#' value is then drawn exactly, followed by \eqn{m} and \eqn{\tau}; with
#' \eqn{\kappa \sim Gamma(a, b)} the concentration is updated as in Escobar and
#' West (1995). Design effects, error variance and AR(1) errors as in
#' \code{\link{hierarchical_sampler}}.
#'
#' The paper uses two versions: \eqn{\kappa \sim Gamma(1, 1)} (\code{kappa_mu = NULL},
#' \code{kappa_beta = NULL}, the default) and \eqn{\kappa} fixed so that the prior
#' mean number of clusters equals that of the clustering model with
#' \eqn{p_c = 0.3} (\code{kappa_mu = k, kappa_beta = k} with
#' \code{k <- calibrate_dp_kappa(N)}; \code{\link{nof1_fit}} does this with
#' \code{model = "dp", kappa = "calibrated"}).
#'
#' @inheritParams hierarchical_sampler
#' @param kappa_mu,kappa_beta \code{NULL} (default): the concentration has a
#'   Gamma prior (\code{kappa_prior}) and is estimated; a positive number fixes it.
#' @param kappa_prior Shape and rate \code{c(a, b)} of the Gamma prior on a
#'   concentration that is estimated.
#' @param A_tau_mu,A_tau_beta Half-Cauchy scales for the base standard deviations.
#' @param n_aux Number of auxiliary values in Algorithm 8 of Neal (2000).
#' @return As \code{\link{hierarchical_sampler}}, plus \code{coclustering_mu} and
#'   \code{coclustering_beta} (posterior similarity matrices) and
#'   \code{n_clusters_summary}. The cluster labels are in
#'   \code{posterior_samples$c_mu} and \code{posterior_samples$c_beta}, the
#'   concentrations in \code{posterior_samples$kappa_mu} and
#'   \code{posterior_samples$kappa_beta}.
#' @references
#' Neal, R. M. (2000). Markov chain sampling methods for Dirichlet process mixture
#' models. \emph{Journal of Computational and Graphical Statistics} 9, 249--265.
#'
#' Escobar, M. D. and West, M. (1995). Bayesian density estimation and inference
#' using mixtures. \emph{Journal of the American Statistical Association} 90, 577--588.
#' @examples
#' d <- nof1_example
#' set.seed(1)
#' fit <- dp_sampler(iter = 2000, ID = d$ID, Y = d$Y, A = d$A, t = d$t,
#'                   B = d$B, P = d$P, ar1 = TRUE)
#' fit$n_clusters_summary
#' # concentration calibrated to the prior mean number of clusters of p_c = 0.3
#' k <- calibrate_dp_kappa(N = 10, clust_prob = 0.3)
#' set.seed(1)
#' fit_cal <- dp_sampler(iter = 2000, ID = d$ID, Y = d$Y, A = d$A, t = d$t,
#'                       B = d$B, P = d$P, kappa_mu = k, kappa_beta = k, ar1 = TRUE)
#' @seealso \code{\link{calibrate_dp_kappa}}, \code{\link{nof1_fit}}.
#' @export
dp_sampler <- function(iter, ID, Y, A, t, B, P,
                       kappa_mu = NULL, kappa_beta = NULL, kappa_prior = c(1, 1),
                       p_zeta_alpha = 0.1, p_zeta_gamma = 0.1, p_zeta_delta = 0.1,
                       sigma_sq_alpha = 1, sigma_sq_gamma = 1, sigma_sq_delta = 1,
                       A_tau_mu = 5, A_tau_beta = 1, n_aux = 3L, ar1 = FALSE, rho_jump = 0.05) {
  chk_kappa <- function(k, nm) if (!is.null(k) && (!is.numeric(k) || length(k) != 1L || !is.finite(k) || k <= 0))
    stop(nm, " must be NULL (estimated) or one positive number (fixed).")
  chk_kappa(kappa_mu, "kappa_mu"); chk_kappa(kappa_beta, "kappa_beta")
  if (length(kappa_prior) != 2L || any(!is.finite(kappa_prior)) || any(kappa_prior <= 0))
    stop("kappa_prior must be two positive numbers c(shape, rate).")
  if (length(n_aux) != 1L || n_aux < 1) stop("n_aux must be a positive integer.")
  results <- dp_sampler_cpp(iter, ID, Y, A, t, B, P,
                            p_zeta_alpha = p_zeta_alpha, p_zeta_gamma = p_zeta_gamma, p_zeta_delta = p_zeta_delta,
                            sigma_sq_alpha = sigma_sq_alpha, sigma_sq_gamma = sigma_sq_gamma,
                            sigma_sq_delta = sigma_sq_delta, A_tau_mu = A_tau_mu, A_tau_beta = A_tau_beta,
                            kappa_mu_fixed = if (is.null(kappa_mu)) -1 else kappa_mu,
                            kappa_beta_fixed = if (is.null(kappa_beta)) -1 else kappa_beta,
                            a_kappa = kappa_prior[1], b_kappa = kappa_prior[2],
                            n_aux = as.integer(n_aux), ar1 = ar1, rho_jump = rho_jump)
  out <- summarise_common(results, iter, ids = sort(unique(ID)),
                          extra_other = list(m_mu = results$m_mu, tau_mu = results$tau_mu,
                                             kappa_mu = results$kappa_mu,
                                             m_beta = results$m_beta, tau_beta = results$tau_beta,
                                             kappa_beta = results$kappa_beta, rho = results$rho))
  out <- add_cluster_summaries(out, results, "c_mu", "c_beta", home_labels = FALSE)
  out$hyperparameters <- list(kappa_mu = kappa_mu, kappa_beta = kappa_beta, kappa_prior = kappa_prior,
                              p_zeta_alpha = p_zeta_alpha, p_zeta_gamma = p_zeta_gamma,
                              p_zeta_delta = p_zeta_delta, sigma_sq_alpha = sigma_sq_alpha,
                              sigma_sq_gamma = sigma_sq_gamma, sigma_sq_delta = sigma_sq_delta,
                              A_tau_mu = A_tau_mu, A_tau_beta = A_tau_beta, n_aux = n_aux, ar1 = ar1)
  out$raw <- results
  out
}
