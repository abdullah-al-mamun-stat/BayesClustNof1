#' Bayesian home-host clustering model for series of N-of-1 trials
#'
#' Fits the home-host clustering model (indicators \code{zeta_mu},
#' \code{zeta_beta}; prior \eqn{p(\zeta) \propto r^{N-K}},
#' \eqn{r = p_c/(1-p_c)}). Home values have a
#' proper base distribution \eqn{N(m, \tau^2)} (m flat, \eqn{\tau} half-Cauchy),
#' so \eqn{p_c = 0} gives the hierarchical model and \eqn{p_c = 1} complete
#' pooling (one cluster). Each iteration makes \eqn{N} moves, each with an
#' acceptance probability derived from detailed balance: a patient is picked at
#' random; a home (with or without guests) proposes a cluster move (it and all its
#' guests join another home) or a split (two or more of its guests leave to form a
#' new cluster), with probability 1/2 each; a guest proposes to return home or to
#' switch host, with probability 1/2 each. Home values are then drawn exactly.
#' Design effects, error variance and AR(1) as in \code{\link{hierarchical_sampler}}.
#'
#' With \code{estimate_pc = TRUE}, the clustering probabilities of the baselines
#' and of the treatment effects are estimated, each with a
#' \eqn{Beta(a, b)} prior (\code{pc_prior = c(a, b)}). Because the prior on the
#' indicators has the closed-form normalizing constant
#' \eqn{Z(r) = \sum_{K=1}^{N} \binom{N}{K} K^{N-K} r^{N-K}} (see
#' \code{\link{prior_n_clusters}}), each \eqn{p_c} is updated after its
#' clustering moves by a random-walk Metropolis step on \eqn{logit(p_c)}. This is
#' the model recommended as the default in the paper (\code{pc_prior = c(1, 1)}).
#'
#' @inheritParams hierarchical_sampler
#' @param clust_prob Clustering probability \eqn{p_c}, with \eqn{0 \le p_c \le 1}.
#'   With \code{clust_prob = 0} every patient is its own cluster and the model is the
#'   hierarchical model (as fitted by \code{\link{hierarchical_sampler}}); with
#'   \code{clust_prob = 1} all patients form one cluster (complete pooling: one
#'   baseline and one treatment effect for all patients). With
#'   \code{estimate_pc = TRUE} it is the starting value of both clustering
#'   probabilities and must lie strictly between 0 and 1.
#' @param A_tau_mu,A_tau_beta Half-Cauchy scales for the base standard deviations.
#' @param tau_sq_mu_fixed,tau_sq_beta_fixed \code{NULL} = estimate the base
#'   variance (default, as in the paper); a number fixes it.
#' @param q_sd_mu,q_sd_beta Standard deviation of the proposal for a new home value
#'   (return-home and split moves).
#' @param sampler \code{"one-sweep"} (default) for the moves described above, or
#'   \code{"lone-home"} for the sampler of versions 0.1.x (identical draws), in which only
#'   a home without guests can merge; \code{"lone-home"} cannot be combined with
#'   \code{clust_prob = 1}.
#' @param estimate_pc Logical; if \code{TRUE}, the clustering probabilities of
#'   \eqn{\mu} and \eqn{\beta} are estimated (separately), each with the prior
#'   \code{pc_prior}. With \code{FALSE} (default) the draws are identical to
#'   version 0.3.0.
#' @param pc_prior Shape parameters \code{c(a, b)} of the Beta prior on each
#'   clustering probability when \code{estimate_pc = TRUE}.
#' @param pc_step Standard deviation of the random walk on \eqn{logit(p_c)}.
#' @return As \code{\link{hierarchical_sampler}}, plus \code{coclustering_mu},
#'   \code{coclustering_beta} (posterior similarity matrices: the posterior
#'   probability that two patients share a cluster), \code{n_clusters_summary} and
#'   \code{clustering_summary} (posterior probability that each subject is a home).
#'   \code{raw} also holds the numbers of accepted clustering moves in each iteration
#'   (\code{accept_mu}, \code{accept_beta}). With \code{estimate_pc = TRUE}, the
#'   draws of the clustering probabilities are in \code{posterior_samples$pc_mu}
#'   and \code{posterior_samples$pc_beta} and are summarised in \code{other_summary}.
#' @examples
#' d <- nof1_example
#' set.seed(1)
#' fit <- clustering_sampler(iter = 2000, ID = d$ID, Y = d$Y, A = d$A, t = d$t,
#'                           B = d$B, P = d$P, clust_prob = 0.3, ar1 = TRUE)
#' fit$subject_summary
#' \donttest{
#' # clustering probability estimated (the default recommended in the paper)
#' set.seed(1)
#' fit_pc <- clustering_sampler(iter = 4000, ID = d$ID, Y = d$Y, A = d$A, t = d$t,
#'                              B = d$B, P = d$P, ar1 = TRUE, estimate_pc = TRUE)
#' fit_pc$other_summary
#' }
#' @seealso \code{\link{nof1_fit}} for a single interface to all models.
#' @export
clustering_sampler <- function(iter, ID, Y, A, t, B, P, clust_prob = 0.3,
                               p_zeta_alpha = 0.1, p_zeta_gamma = 0.1, p_zeta_delta = 0.1,
                               sigma_sq_alpha = 1, sigma_sq_gamma = 1, sigma_sq_delta = 1,
                               A_tau_mu = 5, A_tau_beta = 1,
                               tau_sq_mu_fixed = NULL, tau_sq_beta_fixed = NULL,
                               q_sd_mu = 1, q_sd_beta = 1, ar1 = FALSE, rho_jump = 0.05,
                               sampler = c("one-sweep", "lone-home"),
                               estimate_pc = FALSE, pc_prior = c(1, 1), pc_step = 1.5) {
  sampler <- match.arg(sampler)
  if (!is.logical(estimate_pc) || length(estimate_pc) != 1L || is.na(estimate_pc))
    stop("estimate_pc must be TRUE or FALSE.")
  if (estimate_pc) {
    if (!is.numeric(clust_prob) || clust_prob <= 0 || clust_prob >= 1)
      stop("with estimate_pc = TRUE, clust_prob is the starting value and must be strictly between 0 and 1.")
    if (length(pc_prior) != 2L || any(!is.finite(pc_prior)) || any(pc_prior <= 0))
      stop("pc_prior must be two positive numbers c(a, b) (Beta prior on the clustering probability).")
    if (!is.numeric(pc_step) || pc_step <= 0) stop("pc_step must be positive.")
  }
  results <- clustering_sampler_cpp_corrected(
    iter, ID, Y, A, t, B, P, clust_prob, p_zeta_alpha, p_zeta_gamma, p_zeta_delta,
    sigma_sq_alpha, sigma_sq_gamma, sigma_sq_delta, A_tau_mu, A_tau_beta,
    if (is.null(tau_sq_mu_fixed)) -1 else tau_sq_mu_fixed,
    if (is.null(tau_sq_beta_fixed)) -1 else tau_sq_beta_fixed,
    q_sd_mu, q_sd_beta, ar1, rho_jump, if (sampler == "one-sweep") 1L else 0L,
    estimate_pc, pc_prior[1], pc_prior[2], pc_step)
  extra <- list(m_mu = results$m_mu, tau_mu = results$tau_mu,
                m_beta = results$m_beta, tau_beta = results$tau_beta,
                rho = results$rho)
  if (estimate_pc) extra <- c(extra, list(pc_mu = results$pc_mu, pc_beta = results$pc_beta))
  out <- summarise_common(results, iter, ids = sort(unique(ID)), extra_other = extra)
  out <- add_cluster_summaries(out, results, "zeta_mu", "zeta_beta", home_labels = TRUE)
  out$hyperparameters <- list(clust_prob = clust_prob, p_zeta_alpha = p_zeta_alpha,
                              p_zeta_gamma = p_zeta_gamma, p_zeta_delta = p_zeta_delta,
                              sigma_sq_alpha = sigma_sq_alpha, sigma_sq_gamma = sigma_sq_gamma,
                              sigma_sq_delta = sigma_sq_delta, A_tau_mu = A_tau_mu, A_tau_beta = A_tau_beta,
                              tau_sq_mu_fixed = tau_sq_mu_fixed, tau_sq_beta_fixed = tau_sq_beta_fixed, ar1 = ar1,
                              sampler = sampler)
  if (estimate_pc) out$hyperparameters <- c(out$hyperparameters,
                                            list(estimate_pc = TRUE, pc_prior = pc_prior, pc_step = pc_step))
  out$raw <- results
  out
}
