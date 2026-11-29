// =====================================================================
// NOF1_ONESWEEP.h  -- one sweep of N moves, as in the dissertation (Fig. 3.4):
// pick a patient i uniformly.
//  * i is a home (with or without guests), probability 1/2 each:
//      CLUSTER MERGE: pick another home j (1/(K-1)); i and all its guests (n_i
//        patients) become guests of j; b_i is removed.
//      SPLIT: if i has G >= 2 guests, pick a subset S of them with |S| >= 2
//        uniformly (1/(2^G - G - 1)), a new home h in S (1/|S|) and u ~ N(b_i, q^2);
//        S becomes a new cluster with home h and value u.
//  * i is a guest of h, probability 1/2 each:
//      RETURN HOME: u ~ N(b_h, q^2); i becomes a home with value u.
//      SWITCH: pick another home k (1/(K-1)); i becomes a guest of k.
// Pairs of reverse moves: merge of a cluster of size 1 <-> return home;
// merge of a cluster of size >= 2 <-> split; switch <-> switch.
// After the N moves every home value is drawn exactly.
// =====================================================================
#ifndef NOF1_ONESWEEP_H
#define NOF1_ONESWEEP_H
#include "NOF1_COMMON_CORRECTED.h"

inline double log_n_big_subsets(const int G) {           // log(2^G - G - 1), G >= 2
  return std::log(std::ldexp(1.0, G) - (double) G - 1.0);
}

inline int update_clusters_onesweep(ivec& zeta, dvec& val, const dvec& Tv, const dvec& Zv,
                                    const double sig2, const double m, const double tau,
                                    const double r, const double q_sd) {
  const int N = zeta.size(); const double logr = std::log(r);
  int accepted = 0;
  for (int mv = 0; mv < N; ++mv) {
    const int i = draw_index(N);
    ivec H; for (int q = 0; q < N; ++q) if (zeta[q] == q) H.push_back(q);
    const int K = H.size();
    if (zeta[i] == i) {
      ivec C; for (int q = 0; q < N; ++q) if (zeta[q] == i) C.push_back(q);   // i and its guests
      const int ni = C.size();
      if (R::runif(0.0, 1.0) < 0.5) {
        // ---- cluster merge: C_i joins home j ----
        if (K == 1) continue;
        ivec others; for (int q = 0; q < K; ++q) if (H[q] != i) others.push_back(H[q]);
        const int j = others[draw_index(K - 1)];
        int nj = 0; for (int q = 0; q < N; ++q) if (zeta[q] == j) nj++;
        double dll = 0.0;
        for (int k = 0; k < ni; ++k) dll += ll_i(C[k], val[j], Tv, Zv, sig2) - ll_i(C[k], val[i], Tv, Zv, sig2);
        double logR = logr + dll - R::dnorm4(val[i], m, tau, 1) + R::dnorm4(val[i], val[j], q_sd, 1) +
                      std::log((double) (K - 1));
        if (ni >= 2) logR -= log_n_big_subsets(nj + ni - 1) + std::log((double) ni);   // reverse is a split
        if (std::log(R::runif(0.0, 1.0)) < logR) {
          const double vj = val[j];
          for (int k = 0; k < ni; ++k) { zeta[C[k]] = j; val[C[k]] = vj; }
          accepted++;
        }
      } else {
        // ---- split: a subset S (|S| >= 2) of i's guests forms a new cluster ----
        const int G = ni - 1;
        if (G < 2) continue;
        ivec Gs; for (int k = 0; k < ni; ++k) if (C[k] != i) Gs.push_back(C[k]);
        ivec S;
        do { S.clear(); for (int k = 0; k < G; ++k) if (R::runif(0.0, 1.0) < 0.5) S.push_back(Gs[k]); } while ((int) S.size() < 2);
        const int ns = S.size();
        const int h = S[draw_index(ns)];
        const double u = R::rnorm(val[i], q_sd);
        double dll = 0.0;
        for (int k = 0; k < ns; ++k) dll += ll_i(S[k], u, Tv, Zv, sig2) - ll_i(S[k], val[i], Tv, Zv, sig2);
        const double logR = -logr + dll + R::dnorm4(u, m, tau, 1) - R::dnorm4(u, val[i], q_sd, 1) -
                            std::log((double) K) + log_n_big_subsets(G) + std::log((double) ns);
        if (std::log(R::runif(0.0, 1.0)) < logR) {
          for (int k = 0; k < ns; ++k) { zeta[S[k]] = h; val[S[k]] = u; }
          accepted++;
        }
      }
    } else {
      const int h = zeta[i];
      if (R::runif(0.0, 1.0) < 0.5) {
        // ---- return home ----
        const double u = R::rnorm(val[h], q_sd);
        const double logR = ll_i(i, u, Tv, Zv, sig2) - ll_i(i, val[h], Tv, Zv, sig2) - logr +
                            R::dnorm4(u, m, tau, 1) - std::log((double) K) - R::dnorm4(u, val[h], q_sd, 1);
        if (std::log(R::runif(0.0, 1.0)) < logR) { zeta[i] = i; val[i] = u; accepted++; }
      } else {
        // ---- switch host ----
        if (K == 1) continue;
        ivec others; for (int q = 0; q < K; ++q) if (H[q] != h) others.push_back(H[q]);
        const int k = others[draw_index(K - 1)];
        const double logR = ll_i(i, val[k], Tv, Zv, sig2) - ll_i(i, val[h], Tv, Zv, sig2);
        if (std::log(R::runif(0.0, 1.0)) < logR) { zeta[i] = k; val[i] = val[k]; accepted++; }
      }
    }
  }
  for (int h = 0; h < N; ++h) {                          // exact draw of every home value
    if (zeta[h] != h) continue;
    long double sT = 0.0, sZ = 0.0;
    for (int q = 0; q < N; ++q) if (zeta[q] == h) { sT += Tv[q]; sZ += Zv[q]; }
    const double prec = (double) sT / sig2 + 1.0 / (tau * tau);
    const double mn   = ((double) sZ / sig2 + m / (tau * tau)) / prec;
    const double draw = R::rnorm(mn, std::sqrt(1.0 / prec));
    for (int q = 0; q < N; ++q) if (zeta[q] == h) val[q] = draw;
  }
  return accepted;
}
#endif
