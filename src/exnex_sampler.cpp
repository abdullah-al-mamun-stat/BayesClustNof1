// =====================================================================
// exnex_sampler.cpp  (EXNEX comparison model; part of BayesClustNof1 from version 0.4.0)
//
// Exchangeability-nonexchangeability (EXNEX) prior of Neuenschwander et al.
// (2016) for the patient means mu_i and treatment effects beta_i, with the
// outcome model, nuisance effects, error variance and AR(1) errors of the
// other samplers (NOF1_COMMON_CORRECTED.h):
//   beta_i = EX with probability pi:   beta_i ~ N(m, tau^2), m ~ N(m0, 100^2), tau ~ HC(0, A_tau)
//          = NEX with probability 1-pi: beta_i ~ N(nex_mean, nex_sd^2)
// (likewise mu_i). The EX component is the base distribution of the
// clustering model and of the DP mixtures, except that m has a vague proper
// prior: with a flat prior the EXNEX posterior is improper (if every patient
// is NEX the likelihood does not depend on m). m0 = 0 for beta and the mean of
// the patients' raw means for mu. Each iteration draws the component
// indicator of every patient with its value integrated out, then the value
// from its conditional normal, then m and tau given the EX members (from
// their priors if no patient is EX; counted in n_empty_ex_*).
//
//   R wrapper: exnex_sampler(). Same code as the EXNEX sampler of the paper (same seed -> same draws).
// =====================================================================
#include "NOF1_COMMON_CORRECTED.h"

// log of the integral of exp((b Z - b^2 T / 2) / sig2) N(b; c, v) db
inline double log_marg_normal(const double T, const double Z, const double sig2, const double c, const double v) {
  const double prec = T / sig2 + 1.0 / v;
  const double mn = (Z / sig2 + c / v) / prec;
  return -0.5 * std::log(v * prec) + 0.5 * prec * mn * mn - 0.5 * c * c / v;
}

// one EXNEX update of the values val (mu or beta); ex = 1 if EX
inline int update_exnex(dvec& val, ivec& ex, const dvec& Tv, const dvec& Zv, const double sig2,
                        double& m, double& tau, double& a, const double A_tau,
                        const double pi_ex, const double nex_mean, const double nex_sd,
                        const double m0, const double m0_sd) {
  const int N = val.size();
  const double v_ex = tau * tau, v_nex = nex_sd * nex_sd;
  for (int i = 0; i < N; ++i) {
    const double l1 = std::log(pi_ex) + log_marg_normal(Tv[i], Zv[i], sig2, m, v_ex);
    const double l0 = std::log(1.0 - pi_ex) + log_marg_normal(Tv[i], Zv[i], sig2, nex_mean, v_nex);
    const double p1 = 1.0 / (1.0 + std::exp(l0 - l1));
    ex[i] = (R::runif(0.0, 1.0) < p1) ? 1 : 0;
    const double c = ex[i] ? m : nex_mean, v = ex[i] ? v_ex : v_nex;
    const double prec = Tv[i] / sig2 + 1.0 / v;
    const double mn = (Zv[i] / sig2 + c / v) / prec;
    val[i] = R::rnorm(mn, std::sqrt(1.0 / prec));
  }
  dvec hv; for (int i = 0; i < N; ++i) if (ex[i]) hv.push_back(val[i]);
  const double n = (double) hv.size();
  const double prec_m = n / (tau * tau) + 1.0 / (m0_sd * m0_sd);          // m | EX values, tau
  m = R::rnorm((sum_ld(hv) / (tau * tau) + m0 / (m0_sd * m0_sd)) / prec_m, std::sqrt(1.0 / prec_m));
  double s2; hc_update(hv, m, a, A_tau, s2); tau = std::sqrt(s2);         // tau | EX values, m (prior if none)
  return hv.empty() ? 1 : 0;
}

// [[Rcpp::export]]
List exnex_sampler_cpp(const int iter,
                       SEXP ID, SEXP Y, SEXP A, SEXP t, SEXP B, SEXP P,
                       const double p_zeta_alpha   = 0.1,
                       const double p_zeta_gamma   = 0.1,
                       const double p_zeta_delta   = 0.1,
                       const double sigma_sq_alpha = 1.0,
                       const double sigma_sq_gamma = 1.0,
                       const double sigma_sq_delta = 1.0,
                       const double A_tau_mu   = 5.0,
                       const double A_tau_beta = 1.0,
                       const double pi_ex = 0.5,
                       const double nex_sd_mu = 10.0,     // NEX for mu: N(mean of the patients' raw means, 10^2)
                       const double nex_mean_beta = 0.0,  // NEX for beta: N(0, 5^2) (no effect, weakly informative)
                       const double nex_sd_beta = 5.0,
                       const double m_prior_sd = 100.0,  // EX mean m ~ N(m0, 100^2)
                       const bool ar1 = false,
                       const double rho_jump = 0.05) {

  const Design d = make_design_corrected(ID, Y, A, t, B, P);
  const int N_id = d.N_id, N_tot = d.N_tot, K1 = d.K_minus_1;

  NumericMatrix mu_store(iter, N_id), beta_store(iter, N_id);
  IntegerMatrix ex_mu_store(iter, N_id), ex_beta_store(iter, N_id);
  NumericVector alpha_store(iter), prob_alpha_store(iter), delta_store(iter), prob_delta_store(iter);
  IntegerVector zeta_alpha_store(iter), zeta_delta_store(iter);
  NumericMatrix gamma_store(iter, K1), prob_gamma_store(iter, K1);
  IntegerMatrix zeta_gamma_store(iter, K1);
  NumericVector sigma_sq_store(iter), rho_store(iter), m_mu_store(iter), tau_mu_store(iter),
                m_beta_store(iter), tau_beta_store(iter);
  int n_empty_mu = 0, n_empty_beta = 0;

  dvec mu(N_id), beta(N_id, 0.0);
  for (int i = 0; i < N_id; ++i) {
    long double s = 0.0;
    for (std::size_t h = 0; h < d.obs_by_subj[i].size(); ++h) s += d.Y[d.obs_by_subj[i][h]];
    mu[i] = (double) s / (double) d.obs_by_subj[i].size();
  }
  const double nex_mean_mu = sum_ld(mu) / (double) N_id;
  ivec ex_mu(N_id, 1), ex_beta(N_id, 1);
  Nuisance nu;
  nu.gamma.assign(K1, 0.0); nu.zeta_gamma.assign(K1, 0); nu.prob_gamma.assign(K1, NA_REAL);
  double rho = 0.0;
  dvec res0(N_tot);
  for (int j = 0; j < N_tot; ++j) res0[j] = d.Y[j] - mu[d.ID0[j]];
  double sig2 = sum_prod_ld(res0, res0) / (double) N_tot;
  double m_mu = nex_mean_mu, tau_mu = A_tau_mu, a_mu = 1.0;
  double m_beta = 0.0, tau_beta = A_tau_beta, a_beta = 1.0;

  dvec fit_mb(N_tot), r(N_tot), Tv, Zv;

  for (int jj = 0; jj < iter; ++jj) {
    if (jj % 500 == 0) Rcpp::checkUserInterrupt();
    const Transformed tr = transform_design(d, rho);
    for (int j = 0; j < N_tot; ++j) fit_mb[j] = mu[d.ID0[j]] * tr.X0[j] + beta[d.ID0[j]] * tr.As[j];

    update_nuisance(nu, tr, fit_mb, sig2, N_tot, K1, p_zeta_alpha, p_zeta_gamma, p_zeta_delta,
                    sigma_sq_alpha, sigma_sq_gamma, sigma_sq_delta);
    const dvec nuis = nuisance_term(nu, tr, N_tot);
    sig2 = update_sigma_sq(tr, fit_mb, nuis, N_tot);

    for (int j = 0; j < N_tot; ++j) r[j] = tr.Ys[j] - beta[d.ID0[j]] * tr.As[j] - nuis[j];
    subject_TZ(tr.X0, r, d.obs_by_subj, Tv, Zv);
    n_empty_mu += update_exnex(mu, ex_mu, Tv, Zv, sig2, m_mu, tau_mu, a_mu, A_tau_mu, pi_ex, nex_mean_mu, nex_sd_mu, nex_mean_mu, m_prior_sd);

    for (int j = 0; j < N_tot; ++j) r[j] = tr.Ys[j] - mu[d.ID0[j]] * tr.X0[j] - nuis[j];
    subject_TZ(tr.As, r, d.obs_by_subj, Tv, Zv);
    n_empty_beta += update_exnex(beta, ex_beta, Tv, Zv, sig2, m_beta, tau_beta, a_beta, A_tau_beta, pi_ex, nex_mean_beta, nex_sd_beta, 0.0, m_prior_sd);

    if (ar1) rho = update_rho(rho, rho_jump, raw_residuals(d, mu, beta, nu), d, sig2);

    store_row(mu_store, jj, mu); store_row_int(ex_mu_store, jj, ex_mu);
    store_row(beta_store, jj, beta); store_row_int(ex_beta_store, jj, ex_beta);
    alpha_store[jj] = nu.alpha; zeta_alpha_store[jj] = nu.zeta_alpha; prob_alpha_store[jj] = nu.prob_alpha;
    if (K1 > 0) { store_row(gamma_store, jj, nu.gamma); store_row_int(zeta_gamma_store, jj, nu.zeta_gamma);
                  store_row(prob_gamma_store, jj, nu.prob_gamma); }
    delta_store[jj] = nu.delta; zeta_delta_store[jj] = nu.zeta_delta; prob_delta_store[jj] = nu.prob_delta;
    sigma_sq_store[jj] = sig2; rho_store[jj] = rho;
    m_mu_store[jj] = m_mu; tau_mu_store[jj] = tau_mu; m_beta_store[jj] = m_beta; tau_beta_store[jj] = tau_beta;
  }

  List lev = design_levels(d);
  List out;
  out["mu"] = mu_store;             out["ex_mu"] = ex_mu_store;
  out["beta"] = beta_store;         out["ex_beta"] = ex_beta_store;
  out["alpha"] = alpha_store;       out["zeta_alpha"] = zeta_alpha_store; out["prob_alpha"] = prob_alpha_store;
  out["gamma"] = gamma_store;       out["zeta_gamma"] = zeta_gamma_store; out["prob_gamma"] = prob_gamma_store;
  out["delta"] = delta_store;       out["zeta_delta"] = zeta_delta_store; out["prob_delta"] = prob_delta_store;
  out["sigma_sq"] = sigma_sq_store; out["rho"] = rho_store;
  out["m_mu"] = m_mu_store; out["tau_mu"] = tau_mu_store; out["m_beta"] = m_beta_store; out["tau_beta"] = tau_beta_store;
  out["n_empty_ex_mu"] = n_empty_mu; out["n_empty_ex_beta"] = n_empty_beta;
  out["trt_levels"] = lev["trt_levels"]; out["block_levels"] = lev["block_levels"];
  out["period_levels"] = lev["period_levels"];
  return out;
}
