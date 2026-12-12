#' Exchangeability-nonexchangeability (EXNEX) model for series of N-of-1 trials
#'
#' Fits the EXNEX prior of Neuenschwander et al. (2016) to the patient means and
#' to the treatment effects. With prior probability \code{pi_ex} a patient's
#' effect is exchangeable (EX), \eqn{\beta_i \sim N(m, \tau^2)}, and otherwise
#' (NEX) it has its own weakly informative prior,
#' \eqn{\beta_i \sim N(}\code{nex_mean_beta}\eqn{, }\code{nex_sd_beta}\eqn{^2)}; for
#' \eqn{\mu_i} the NEX prior is \eqn{N(\bar y,} \code{nex_sd_mu}\eqn{^2)}, where
#' \eqn{\bar y} is the average of the patients' sample means. The exchangeable mean
#' has the vague prior \eqn{m \sim N(0,} \code{m_prior_sd}\eqn{^2)} for \eqn{\beta}
#' and \eqn{N(\bar y,} \code{m_prior_sd}\eqn{^2)} for \eqn{\mu} (with a flat prior
#' the EXNEX posterior is improper), and \eqn{\tau} has the half-Cauchy prior of
#' \code{\link{clustering_sampler}}. Each iteration draws every patient's component
#' with its value integrated out, then the value from its normal full
#' conditional, then \eqn{m} and \eqn{\tau} given the EX values (from their priors
#' if no patient is EX). Design effects, error variance and AR(1) errors as in
#' \code{\link{hierarchical_sampler}}.
#'
#' @inheritParams hierarchical_sampler
#' @param pi_ex Prior probability that a patient is exchangeable.
#' @param nex_sd_mu Standard deviation of the NEX prior of the patient means.
#' @param nex_mean_beta,nex_sd_beta Mean and standard deviation of the NEX prior
#'   of the treatment effects.
#' @param m_prior_sd Standard deviation of the prior of the exchangeable means.
#' @param A_tau_mu,A_tau_beta Half-Cauchy scales for the exchangeable standard deviations.
#' @return As \code{\link{hierarchical_sampler}}, plus
#'   \code{exchangeability_summary} (posterior probability that each patient's
#'   baseline and treatment effect are exchangeable), the EX indicators in
#'   \code{posterior_samples$ex_mu} and \code{posterior_samples$ex_beta}, and
#'   \code{n_empty_ex}, the number of iterations (burn-in included) in which no
#'   patient was exchangeable.
#' @references
#' Neuenschwander, B., Wandel, S., Roychoudhury, S. and Bailey, S. (2016). Robust
#' exchangeability designs for early phase clinical trials with multiple strata.
#' \emph{Pharmaceutical Statistics} 15, 123--134.
#' @examples
#' d <- nof1_example
#' set.seed(1)
#' fit <- exnex_sampler(iter = 2000, ID = d$ID, Y = d$Y, A = d$A, t = d$t,
#'                      B = d$B, P = d$P, ar1 = TRUE)
#' fit$exchangeability_summary
#' @seealso \code{\link{nof1_fit}}.
#' @export
exnex_sampler <- function(iter, ID, Y, A, t, B, P, pi_ex = 0.5,
                          nex_sd_mu = 10, nex_mean_beta = 0, nex_sd_beta = 5, m_prior_sd = 100,
                          p_zeta_alpha = 0.1, p_zeta_gamma = 0.1, p_zeta_delta = 0.1,
                          sigma_sq_alpha = 1, sigma_sq_gamma = 1, sigma_sq_delta = 1,
                          A_tau_mu = 5, A_tau_beta = 1, ar1 = FALSE, rho_jump = 0.05) {
  if (!is.numeric(pi_ex) || length(pi_ex) != 1L || pi_ex <= 0 || pi_ex >= 1)
    stop("pi_ex must be strictly between 0 and 1.")
  if (any(c(nex_sd_mu, nex_sd_beta, m_prior_sd) <= 0)) stop("nex_sd_mu, nex_sd_beta and m_prior_sd must be positive.")
  results <- exnex_sampler_cpp(iter, ID, Y, A, t, B, P,
                               p_zeta_alpha = p_zeta_alpha, p_zeta_gamma = p_zeta_gamma, p_zeta_delta = p_zeta_delta,
                               sigma_sq_alpha = sigma_sq_alpha, sigma_sq_gamma = sigma_sq_gamma,
                               sigma_sq_delta = sigma_sq_delta, A_tau_mu = A_tau_mu, A_tau_beta = A_tau_beta,
                               pi_ex = pi_ex, nex_sd_mu = nex_sd_mu, nex_mean_beta = nex_mean_beta,
                               nex_sd_beta = nex_sd_beta, m_prior_sd = m_prior_sd, ar1 = ar1, rho_jump = rho_jump)
  ids <- sort(unique(ID))
  out <- summarise_common(results, iter, ids = ids,
                          extra_other = list(m_mu = results$m_mu, tau_mu = results$tau_mu,
                                             m_beta = results$m_beta, tau_beta = results$tau_beta,
                                             rho = results$rho))
  keep <- out$keep
  out$posterior_samples$ex_mu <- results$ex_mu[keep, , drop = FALSE]
  out$posterior_samples$ex_beta <- results$ex_beta[keep, , drop = FALSE]
  out$exchangeability_summary <- data.frame(ID = ids,
                                            Pr_EX_mu = colMeans(out$posterior_samples$ex_mu),
                                            Pr_EX_beta = colMeans(out$posterior_samples$ex_beta))
  out$n_empty_ex <- c(mu = results$n_empty_ex_mu, beta = results$n_empty_ex_beta)
  out$hyperparameters <- list(pi_ex = pi_ex, nex_sd_mu = nex_sd_mu, nex_mean_beta = nex_mean_beta,
                              nex_sd_beta = nex_sd_beta, m_prior_sd = m_prior_sd,
                              p_zeta_alpha = p_zeta_alpha, p_zeta_gamma = p_zeta_gamma,
                              p_zeta_delta = p_zeta_delta, sigma_sq_alpha = sigma_sq_alpha,
                              sigma_sq_gamma = sigma_sq_gamma, sigma_sq_delta = sigma_sq_delta,
                              A_tau_mu = A_tau_mu, A_tau_beta = A_tau_beta, ar1 = ar1)
  out$raw <- results
  out
}
