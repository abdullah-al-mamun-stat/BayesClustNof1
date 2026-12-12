// =====================================================================
// NOF1_PC_UPDATE.h -- estimated clustering probability p_c (clustering_sampler(estimate_pc = TRUE), version 0.4.0).
// Prior p_c ~ Beta(a, b). Given the indicators zeta with K homes among N patients,
//   p(zeta | p_c) = r^(N-K) / Z(r),  r = p_c / (1 - p_c),
//   Z(r) = sum_{K'=1}^{N} choose(N, K') K'^(N-K') r^(N-K')     (Proposition 1),
// so p(p_c | zeta) is known up to a constant and is updated by a random-walk
// Metropolis step on logit(p_c) (Jacobian p_c (1 - p_c) included), with |logit(p_c)| <= 30.
// =====================================================================
#ifndef NOF1_PC_UPDATE_H
#define NOF1_PC_UPDATE_H
#include <cmath>
#include <vector>
#include <Rcpp.h>

// log Z(r) by log-sum-exp; logr = log(r)
inline double log_Z_partition(const int N, const double logr) {
  std::vector<double> lw(N);
  double mx = -INFINITY;
  for (int K = 1; K <= N; ++K) {
    lw[K - 1] = R::lchoose((double) N, (double) K) + (double) (N - K) * std::log((double) K) + (double) (N - K) * logr;
    if (lw[K - 1] > mx) mx = lw[K - 1];
  }
  double s = 0.0; for (int K = 1; K <= N; ++K) s += std::exp(lw[K - 1] - mx);
  return mx + std::log(s);
}

// log posterior of x = logit(p_c) given K homes: Beta(a,b) prior, Jacobian, p(zeta | p_c)
inline double log_post_logit_pc(const double x, const int N, const int K, const double a, const double b) {
  // log p_c = -log(1 + e^-x), log(1 - p_c) = -log(1 + e^x), log r = x
  const double lp = -std::log1p(std::exp(-x)), l1p = -std::log1p(std::exp(x));
  return a * lp + b * l1p + (double) (N - K) * x - log_Z_partition(N, x);   // (a-1)+1 and (b-1)+1 from the Jacobian
}

// one random-walk Metropolis step; returns the new p_c, sets accepted
inline double update_pc(const double pc, const int N, const int K, const double a, const double b,
                        const double step, int& accepted) {
  const double x = std::log(pc / (1.0 - pc));
  const double xn = x + R::rnorm(0.0, step);
  if (std::fabs(xn) > 30.0) { accepted = 0; return pc; }   // bound |logit(p_c)| <= 30 (p_c in [1e-13, 1 - 1e-13]),
                                                            // so that p_c is never rounded to 0 or 1; no practical effect
  const double logR = log_post_logit_pc(xn, N, K, a, b) - log_post_logit_pc(x, N, K, a, b);
  if (std::log(R::runif(0.0, 1.0)) < logR) { accepted = 1; return 1.0 / (1.0 + std::exp(-xn)); }
  accepted = 0; return pc;
}

inline int count_homes(const std::vector<int>& zeta) {
  int K = 0; for (std::size_t i = 0; i < zeta.size(); ++i) if (zeta[i] == (int) i) K++; return K;
}
#endif
