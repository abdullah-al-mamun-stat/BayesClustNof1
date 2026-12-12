// =====================================================================
// dp_sampler.cpp  (Dirichlet-process mixture comparison model; part of BayesClustNof1 from version 0.4.0)
//
// R wrapper: dp_sampler(). Same code as the DP sampler of the paper (same seed -> same draws).
//
// kappa_mu_fixed / kappa_beta_fixed: negative (default) = Gamma(a_kappa, b_kappa)
// prior with the Escobar-West update; positive = fixed kappa.
// c_mu / c_beta: cluster labels 1..K.
// =====================================================================
#include "NOF1_COMMON_CORRECTED.h"

// One Algorithm-8 sweep (Neal 2000) over all subjects; cl is 0-based here
inline void update_dp_clusters(ivec& cl, dvec& phi, const dvec& Tv, const dvec& Zv,
                               const double sig2, const double m, const double tau,
                               const double kappa, const int n_aux) {
  const int N = cl.size();
  int K = phi.size();
  ivec nk(K, 0);
  for (int i = 0; i < N; ++i) nk[cl[i]]++;

  for (int i = 0; i < N; ++i) {
    const int k_old = cl[i];
    nk[k_old]--;
    dvec aux(n_aux, 0.0);
    int start = 0;
    if (nk[k_old] == 0) {
      aux[0] = phi[k_old];                       // reuse the old value of a singleton
      start = 1;
      phi.erase(phi.begin() + k_old); nk.erase(nk.begin() + k_old);
      for (int q = 0; q < N; ++q) if (cl[q] > k_old) cl[q]--;
      K--;
    }
    for (int j = start; j < n_aux; ++j) aux[j] = R::rnorm(m, tau);

    // log weights: n_k * L_i(phi_k) and (kappa / n_aux) * L_i(aux_j)
    dvec lw(K + n_aux);
    for (int k = 0; k < K; ++k)
      lw[k] = std::log((double) nk[k]) + (phi[k] * Zv[i] - 0.5 * phi[k] * phi[k] * Tv[i]) / sig2;
    for (int j = 0; j < n_aux; ++j)
      lw[K + j] = std::log(kappa / (double) n_aux) + (aux[j] * Zv[i] - 0.5 * aux[j] * aux[j] * Tv[i]) / sig2;
    double mx = lw[0];
    for (std::size_t q = 1; q < lw.size(); ++q) if (lw[q] > mx) mx = lw[q];
    dvec w(lw.size());
    for (std::size_t q = 0; q < lw.size(); ++q) w[q] = std::exp(lw[q] - mx);
    const double u = R::runif(0.0, 1.0) * sum_ld(w);
    int choice = w.size() - 1;
    long double cum = 0.0;
    for (std::size_t q = 0; q < w.size(); ++q) {        // same as which(cumsum(w) >= u)[1]
      cum += w[q];
      if ((double) cum >= u) { choice = q; break; }
    }

    if (choice < K) { cl[i] = choice; nk[choice]++; }
    else { phi.push_back(aux[choice - K]); nk.push_back(1); cl[i] = K; K++; }
  }

  // exact draw of each cluster value
  for (int k = 0; k < K; ++k) {
    long double sT = 0.0, sZ = 0.0;
    for (int q = 0; q < N; ++q) if (cl[q] == k) { sT += Tv[q]; sZ += Zv[q]; }
    const double prec = (double) sT / sig2 + 1.0 / (tau * tau);
    const double mn   = ((double) sZ / sig2 + m / (tau * tau)) / prec;
    phi[k] = R::rnorm(mn, std::sqrt(1.0 / prec));
  }
}

// Escobar & West (1995) update of kappa
inline double update_kappa(const double kappa, const int K, const int N, const double a_kappa, const double b_kappa) {
  const double eta  = R::rbeta(kappa + 1.0, (double) N);
  const double odds = (a_kappa + K - 1.0) / ((double) N * (b_kappa - std::log(eta)));
  const double pi_eta = odds / (1.0 + odds);
  const double shape = (R::runif(0.0, 1.0) < pi_eta) ? a_kappa + K : a_kappa + K - 1.0;
  return R::rgamma(shape, 1.0 / (b_kappa - std::log(eta)));
}

// [[Rcpp::export]]
List dp_sampler_cpp(const int iter,
                    SEXP ID, SEXP Y, SEXP A, SEXP t, SEXP B, SEXP P,
                    const double p_zeta_alpha   = 0.1,
                    const double p_zeta_gamma   = 0.1,
                    const double p_zeta_delta   = 0.1,
                    const double sigma_sq_alpha = 1.0,
                    const double sigma_sq_gamma = 1.0,
                    const double sigma_sq_delta = 1.0,
                    const double A_tau_mu   = 5.0,
                    const double A_tau_beta = 1.0,
                    const double kappa_mu_fixed   = -1.0,
                    const double kappa_beta_fixed = -1.0,
                    const double a_kappa = 1.0, const double b_kappa = 1.0,
                    const int n_aux = 3,
                    const bool ar1 = false,
                    const double rho_jump = 0.05) {

  const Design d = make_design_corrected(ID, Y, A, t, B, P);
  const int N_id = d.N_id, N_tot = d.N_tot, K1 = d.K_minus_1;
  const bool learn_kmu = (kappa_mu_fixed <= 0.0), learn_kbeta = (kappa_beta_fixed <= 0.0);

  NumericMatrix mu_store(iter, N_id), beta_store(iter, N_id);
  IntegerMatrix c_mu_store(iter, N_id), c_beta_store(iter, N_id);
  NumericVector alpha_store(iter), prob_alpha_store(iter), delta_store(iter), prob_delta_store(iter);
  IntegerVector zeta_alpha_store(iter), zeta_delta_store(iter);
  NumericMatrix gamma_store(iter, K1), prob_gamma_store(iter, K1);
  IntegerMatrix zeta_gamma_store(iter, K1);
  NumericVector sigma_sq_store(iter), rho_store(iter), m_mu_store(iter), tau_mu_store(iter), kappa_mu_store(iter),
                m_beta_store(iter), tau_beta_store(iter), kappa_beta_store(iter);

  dvec mu(N_id), beta(N_id, 0.0);
  for (int i = 0; i < N_id; ++i) {
    long double s = 0.0;
    for (std::size_t h = 0; h < d.obs_by_subj[i].size(); ++h) s += d.Y[d.obs_by_subj[i][h]];
    mu[i] = (double) s / (double) d.obs_by_subj[i].size();
  }
  ivec c_mu(N_id), c_beta(N_id);
  for (int i = 0; i < N_id; ++i) { c_mu[i] = i; c_beta[i] = i; }
  dvec phi_mu = mu, phi_beta = beta;
  Nuisance nu;
  nu.gamma.assign(K1, 0.0); nu.zeta_gamma.assign(K1, 0); nu.prob_gamma.assign(K1, NA_REAL);
  double rho = 0.0;
  dvec res0(N_tot);
  for (int j = 0; j < N_tot; ++j) res0[j] = d.Y[j] - mu[d.ID0[j]];
  double sig2 = sum_prod_ld(res0, res0) / (double) N_tot;
  double m_mu = sum_ld(mu) / (double) N_id, tau_mu = A_tau_mu, a_mu = 1.0;
  double m_beta = 0.0, tau_beta = A_tau_beta, a_beta = 1.0;
  double kappa_mu = learn_kmu ? 1.0 : kappa_mu_fixed, kappa_beta = learn_kbeta ? 1.0 : kappa_beta_fixed;

  dvec fit_mb(N_tot), r(N_tot), Tv, Zv;

  for (int jj = 0; jj < iter; ++jj) {
    if (jj % 500 == 0) Rcpp::checkUserInterrupt();
    const Transformed tr = transform_design(d, rho);
    for (int j = 0; j < N_tot; ++j) fit_mb[j] = mu[d.ID0[j]] * tr.X0[j] + beta[d.ID0[j]] * tr.As[j];

    update_nuisance(nu, tr, fit_mb, sig2, N_tot, K1, p_zeta_alpha, p_zeta_gamma, p_zeta_delta,
                    sigma_sq_alpha, sigma_sq_gamma, sigma_sq_delta);
    const dvec nuis = nuisance_term(nu, tr, N_tot);
    sig2 = update_sigma_sq(tr, fit_mb, nuis, N_tot);

    // DP clustering of mu
    for (int j = 0; j < N_tot; ++j) r[j] = tr.Ys[j] - beta[d.ID0[j]] * tr.As[j] - nuis[j];
    subject_TZ(tr.X0, r, d.obs_by_subj, Tv, Zv);
    update_dp_clusters(c_mu, phi_mu, Tv, Zv, sig2, m_mu, tau_mu, kappa_mu, n_aux);
    for (int i = 0; i < N_id; ++i) mu[i] = phi_mu[c_mu[i]];
    update_base_corrected(phi_mu, m_mu, tau_mu, a_mu, A_tau_mu, false);
    if (learn_kmu) kappa_mu = update_kappa(kappa_mu, phi_mu.size(), N_id, a_kappa, b_kappa);

    // DP clustering of beta
    for (int j = 0; j < N_tot; ++j) r[j] = tr.Ys[j] - mu[d.ID0[j]] * tr.X0[j] - nuis[j];
    subject_TZ(tr.As, r, d.obs_by_subj, Tv, Zv);
    update_dp_clusters(c_beta, phi_beta, Tv, Zv, sig2, m_beta, tau_beta, kappa_beta, n_aux);
    for (int i = 0; i < N_id; ++i) beta[i] = phi_beta[c_beta[i]];
    update_base_corrected(phi_beta, m_beta, tau_beta, a_beta, A_tau_beta, false);
    if (learn_kbeta) kappa_beta = update_kappa(kappa_beta, phi_beta.size(), N_id, a_kappa, b_kappa);

    if (ar1) rho = update_rho(rho, rho_jump, raw_residuals(d, mu, beta, nu), d, sig2);

    store_row(mu_store, jj, mu); store_row_int(c_mu_store, jj, c_mu, 1);
    store_row(beta_store, jj, beta); store_row_int(c_beta_store, jj, c_beta, 1);
    alpha_store[jj] = nu.alpha; zeta_alpha_store[jj] = nu.zeta_alpha; prob_alpha_store[jj] = nu.prob_alpha;
    if (K1 > 0) { store_row(gamma_store, jj, nu.gamma); store_row_int(zeta_gamma_store, jj, nu.zeta_gamma);
                  store_row(prob_gamma_store, jj, nu.prob_gamma); }
    delta_store[jj] = nu.delta; zeta_delta_store[jj] = nu.zeta_delta; prob_delta_store[jj] = nu.prob_delta;
    sigma_sq_store[jj] = sig2; rho_store[jj] = rho;
    m_mu_store[jj] = m_mu; tau_mu_store[jj] = tau_mu; kappa_mu_store[jj] = kappa_mu;
    m_beta_store[jj] = m_beta; tau_beta_store[jj] = tau_beta; kappa_beta_store[jj] = kappa_beta;
  }

  List lev = design_levels(d);
  List out;
  out["mu"] = mu_store;             out["c_mu"] = c_mu_store;
  out["beta"] = beta_store;         out["c_beta"] = c_beta_store;
  out["alpha"] = alpha_store;       out["zeta_alpha"] = zeta_alpha_store; out["prob_alpha"] = prob_alpha_store;
  out["gamma"] = gamma_store;       out["zeta_gamma"] = zeta_gamma_store; out["prob_gamma"] = prob_gamma_store;
  out["delta"] = delta_store;       out["zeta_delta"] = zeta_delta_store; out["prob_delta"] = prob_delta_store;
  out["sigma_sq"] = sigma_sq_store; out["rho"] = rho_store;
  out["m_mu"] = m_mu_store; out["tau_mu"] = tau_mu_store; out["kappa_mu"] = kappa_mu_store;
  out["m_beta"] = m_beta_store; out["tau_beta"] = tau_beta_store; out["kappa_beta"] = kappa_beta_store;
  out["trt_levels"] = lev["trt_levels"]; out["block_levels"] = lev["block_levels"];
  out["period_levels"] = lev["period_levels"];
  return out;
}
