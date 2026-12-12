// =====================================================================
// CLUSTERING_SAMPLER_CORRECTED.cpp
//
// C++ version of clustering_sampler_corrected() in
// R CODE/CLUSTERING_SAMPLER_CORRECTED.R (your home-host clustering model
// with corrected acceptance ratios). Same seed -> same draws as R.
//
//   Rcpp::sourceCpp("CLUSTERING_SAMPLER_CORRECTED.cpp")   # NOF1_COMMON_CORRECTED.h in the same folder
//   fit <- clustering_sampler_cpp_corrected(iter, ID, Y, A, t, B, P, clust_prob = 0.3)
//
// tau_sq_mu_fixed / tau_sq_beta_fixed: negative (default) = estimate the
// base variance (half-Cauchy); positive = fix it (e.g. 25 for fixed base
// variances, as in the original comparator).
// zeta_mu / zeta_beta are returned 1-based, as in R.
//
// Version 0.3.0: the clustering moves are the one-sweep moves of
// NOF1_ONESWEEP.h (the algorithm of the dissertation, Figure 3.4, with the
// split as the reverse of the cluster move and acceptance ratios from detailed
// balance): N times, pick a patient i; a home proposes a cluster move (i and all
// its guests join another home) or a split (2 or more of its guests leave as a
// new cluster), 1/2 each; a guest proposes return home or switch host, 1/2 each.
// clust_prob = 1 (complete pooling: one cluster) is allowed.
// sampler = 0 gives the lone-home moves of version 0.1.x (identical draws).
//
// Version 0.4.0: estimate_pc = TRUE gives p_c for mu and for beta each a Beta(pc_a, pc_b) prior;
// each is updated after its clustering step by a random-walk Metropolis step on logit(p_c)
// (NOF1_PC_UPDATE.h). With estimate_pc = FALSE (default) the draws are identical to version 0.3.0.
// =====================================================================
#include "NOF1_ONESWEEP.h"   // one-sweep moves; includes NOF1_COMMON_CORRECTED.h (in this src folder)
#include "NOF1_PC_UPDATE.h"  // EXTENSION: estimated p_c (Beta prior), separately for mu and beta

// [[Rcpp::export]]
List clustering_sampler_cpp_corrected(const int iter,
                                      SEXP ID, SEXP Y, SEXP A, SEXP t, SEXP B, SEXP P,
                                      const double clust_prob     = 0.3,
                                      const double p_zeta_alpha   = 0.1,
                                      const double p_zeta_gamma   = 0.1,
                                      const double p_zeta_delta   = 0.1,
                                      const double sigma_sq_alpha = 1.0,
                                      const double sigma_sq_gamma = 1.0,
                                      const double sigma_sq_delta = 1.0,
                                      const double A_tau_mu   = 5.0,
                                      const double A_tau_beta = 1.0,
                                      const double tau_sq_mu_fixed   = -1.0,   // < 0: estimate
                                      const double tau_sq_beta_fixed = -1.0,   // < 0: estimate
                                      const double q_sd_mu   = 1.0,
                                      const double q_sd_beta = 1.0,
                                      const bool   ar1 = false,
                                      const double rho_jump = 0.05,
                                      const int    sampler = 1,           // clustering moves: 1 = one-sweep (default), 0 = lone-home moves of version 0.1.x
                                      const bool   estimate_pc = false,   // EXTENSION: p_c ~ Beta(pc_a, pc_b), starting at clust_prob
                                      const double pc_a = 1.0,
                                      const double pc_b = 1.0,
                                      const double pc_step = 1.5) {       // sd of the random walk on logit(p_c)

  if (clust_prob < 0.0 || clust_prob > 1.0) stop("clust_prob must be in [0, 1]; 0 gives the hierarchical model, 1 complete pooling.");
  if (sampler != 0 && sampler != 1) stop("sampler must be 1 (one-sweep) or 0 (lone-home moves).");
  if (clust_prob == 1.0 && sampler == 0) stop("clust_prob = 1 needs the one-sweep moves: use sampler = \"one-sweep\" (the default).");
  if (estimate_pc && (clust_prob <= 0.0 || clust_prob >= 1.0)) stop("with estimate_pc, clust_prob (the starting value) must be in (0, 1).");
  double pc_mu = clust_prob, pc_beta = clust_prob;
  double r_mu = clust_prob / (1.0 - clust_prob), r_beta = r_mu;
  int acc_pc = 0;

  const Design d = make_design_corrected(ID, Y, A, t, B, P);
  const int N_id = d.N_id, N_tot = d.N_tot, K1 = d.K_minus_1;
  const bool fix_mu = (tau_sq_mu_fixed > 0.0), fix_beta = (tau_sq_beta_fixed > 0.0);

  // ---------------- storage ----------------
  NumericMatrix mu_store(iter, N_id), beta_store(iter, N_id);
  IntegerMatrix zeta_mu_store(iter, N_id), zeta_beta_store(iter, N_id);
  NumericVector alpha_store(iter), prob_alpha_store(iter), delta_store(iter), prob_delta_store(iter);
  IntegerVector zeta_alpha_store(iter), zeta_delta_store(iter), accept_mu_store(iter), accept_beta_store(iter);
  NumericMatrix gamma_store(iter, K1), prob_gamma_store(iter, K1);
  IntegerMatrix zeta_gamma_store(iter, K1);
  NumericVector sigma_sq_store(iter), rho_store(iter), m_mu_store(iter), tau_mu_store(iter),
                m_beta_store(iter), tau_beta_store(iter);
  NumericVector pc_mu_store(iter), pc_beta_store(iter); IntegerVector acc_pc_mu_store(iter), acc_pc_beta_store(iter);

  // ---------------- initial values: everybody is a home ----------------
  dvec mu(N_id), beta(N_id, 0.0);
  for (int i = 0; i < N_id; ++i) {
    long double s = 0.0;
    for (std::size_t h = 0; h < d.obs_by_subj[i].size(); ++h) s += d.Y[d.obs_by_subj[i][h]];
    mu[i] = (double) s / (double) d.obs_by_subj[i].size();
  }
  ivec zeta_mu(N_id), zeta_beta(N_id);
  for (int i = 0; i < N_id; ++i) { zeta_mu[i] = i; zeta_beta[i] = i; }
  Nuisance nu;
  nu.gamma.assign(K1, 0.0); nu.zeta_gamma.assign(K1, 0); nu.prob_gamma.assign(K1, NA_REAL);
  double rho = 0.0;
  dvec res0(N_tot);
  for (int j = 0; j < N_tot; ++j) res0[j] = d.Y[j] - mu[d.ID0[j]];
  double sig2 = sum_prod_ld(res0, res0) / (double) N_tot;
  double m_mu = sum_ld(mu) / (double) N_id;
  double tau_mu = fix_mu ? std::sqrt(tau_sq_mu_fixed) : A_tau_mu, a_mu = 1.0;
  double m_beta = 0.0;
  double tau_beta = fix_beta ? std::sqrt(tau_sq_beta_fixed) : A_tau_beta, a_beta = 1.0;

  dvec fit_mb(N_tot), r(N_tot), Tv, Zv;

  // ---------------- MCMC ----------------
  for (int jj = 0; jj < iter; ++jj) {
    if (jj % 500 == 0) Rcpp::checkUserInterrupt();

    // (1) transformed data
    const Transformed tr = transform_design(d, rho);
    for (int j = 0; j < N_tot; ++j) fit_mb[j] = mu[d.ID0[j]] * tr.X0[j] + beta[d.ID0[j]] * tr.As[j];

    // (2) spike-and-slab design effects
    update_nuisance(nu, tr, fit_mb, sig2, N_tot, K1, p_zeta_alpha, p_zeta_gamma, p_zeta_delta,
                    sigma_sq_alpha, sigma_sq_gamma, sigma_sq_delta);
    const dvec nuis = nuisance_term(nu, tr, N_tot);

    // (3) error variance
    sig2 = update_sigma_sq(tr, fit_mb, nuis, N_tot);

    // (4) clustering of mu
    for (int j = 0; j < N_tot; ++j) r[j] = tr.Ys[j] - beta[d.ID0[j]] * tr.As[j] - nuis[j];
    subject_TZ(tr.X0, r, d.obs_by_subj, Tv, Zv);
    accept_mu_store[jj] = (sampler == 1)
      ? update_clusters_onesweep(zeta_mu, mu, Tv, Zv, sig2, m_mu, tau_mu, r_mu, q_sd_mu)
      : update_clusters_corrected(zeta_mu, mu, Tv, Zv, sig2, m_mu, tau_mu, r_mu, q_sd_mu);
    { dvec hv; for (int i = 0; i < N_id; ++i) if (zeta_mu[i] == i) hv.push_back(mu[i]);
      update_base_corrected(hv, m_mu, tau_mu, a_mu, A_tau_mu, fix_mu); }
    if (estimate_pc) { pc_mu = update_pc(pc_mu, N_id, count_homes(zeta_mu), pc_a, pc_b, pc_step, acc_pc);
                       r_mu = pc_mu / (1.0 - pc_mu); acc_pc_mu_store[jj] = acc_pc; }

    // (5) clustering of beta
    for (int j = 0; j < N_tot; ++j) r[j] = tr.Ys[j] - mu[d.ID0[j]] * tr.X0[j] - nuis[j];
    subject_TZ(tr.As, r, d.obs_by_subj, Tv, Zv);
    accept_beta_store[jj] = (sampler == 1)
      ? update_clusters_onesweep(zeta_beta, beta, Tv, Zv, sig2, m_beta, tau_beta, r_beta, q_sd_beta)
      : update_clusters_corrected(zeta_beta, beta, Tv, Zv, sig2, m_beta, tau_beta, r_beta, q_sd_beta);
    { dvec hv; for (int i = 0; i < N_id; ++i) if (zeta_beta[i] == i) hv.push_back(beta[i]);
      update_base_corrected(hv, m_beta, tau_beta, a_beta, A_tau_beta, fix_beta); }
    if (estimate_pc) { pc_beta = update_pc(pc_beta, N_id, count_homes(zeta_beta), pc_a, pc_b, pc_step, acc_pc);
                       r_beta = pc_beta / (1.0 - pc_beta); acc_pc_beta_store[jj] = acc_pc; }

    // (6) AR(1)
    if (ar1) rho = update_rho(rho, rho_jump, raw_residuals(d, mu, beta, nu), d, sig2);

    // (7) store (zeta 1-based)
    store_row(mu_store, jj, mu); store_row_int(zeta_mu_store, jj, zeta_mu, 1);
    store_row(beta_store, jj, beta); store_row_int(zeta_beta_store, jj, zeta_beta, 1);
    alpha_store[jj] = nu.alpha; zeta_alpha_store[jj] = nu.zeta_alpha; prob_alpha_store[jj] = nu.prob_alpha;
    if (K1 > 0) { store_row(gamma_store, jj, nu.gamma); store_row_int(zeta_gamma_store, jj, nu.zeta_gamma);
                  store_row(prob_gamma_store, jj, nu.prob_gamma); }
    delta_store[jj] = nu.delta; zeta_delta_store[jj] = nu.zeta_delta; prob_delta_store[jj] = nu.prob_delta;
    sigma_sq_store[jj] = sig2; rho_store[jj] = rho;
    m_mu_store[jj] = m_mu; tau_mu_store[jj] = tau_mu; m_beta_store[jj] = m_beta; tau_beta_store[jj] = tau_beta;
    pc_mu_store[jj] = pc_mu; pc_beta_store[jj] = pc_beta;
  }

  // (List::create takes at most 20 elements, so the list is filled by name)
  List lev = design_levels(d);
  List out;
  out["mu"] = mu_store;             out["zeta_mu"] = zeta_mu_store;
  out["beta"] = beta_store;         out["zeta_beta"] = zeta_beta_store;
  out["alpha"] = alpha_store;       out["zeta_alpha"] = zeta_alpha_store; out["prob_alpha"] = prob_alpha_store;
  out["gamma"] = gamma_store;       out["zeta_gamma"] = zeta_gamma_store; out["prob_gamma"] = prob_gamma_store;
  out["delta"] = delta_store;       out["zeta_delta"] = zeta_delta_store; out["prob_delta"] = prob_delta_store;
  out["sigma_sq"] = sigma_sq_store; out["rho"] = rho_store;
  out["m_mu"] = m_mu_store;         out["tau_mu"] = tau_mu_store;
  out["m_beta"] = m_beta_store;     out["tau_beta"] = tau_beta_store;
  out["accept_mu"] = accept_mu_store; out["accept_beta"] = accept_beta_store;
  if (estimate_pc) {   // only when p_c is estimated, so that the output of version 0.3.0 is unchanged
    out["pc_mu"] = pc_mu_store; out["pc_beta"] = pc_beta_store;
    out["accept_pc_mu"] = acc_pc_mu_store; out["accept_pc_beta"] = acc_pc_beta_store;
  }
  out["trt_levels"] = lev["trt_levels"]; out["block_levels"] = lev["block_levels"];
  out["period_levels"] = lev["period_levels"];
  return out;
}

