# BayesClustNof1: Bayesian clustering and hierarchical models for series of N-of-1 trials

All models of the accompanying paper (Al-Mamun and Chapple, 2026,
[arXiv:2612.09767](https://arxiv.org/abs/2612.09767)):

- [`clustering_sampler`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/clustering_sampler.md):
  home-host clustering model, with a fixed clustering probability
  \\p_c\\ or with \\p_c\\ estimated (`estimate_pc = TRUE`); \\p_c = 0\\
  gives the hierarchical model and \\p_c = 1\\ complete pooling;

- [`hierarchical_sampler`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/hierarchical_sampler.md):
  hierarchical model (global borrowing); with fixed variances, the
  no-pooling reference;

- [`dp_sampler`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/dp_sampler.md):
  Dirichlet-process mixture, with the concentration estimated or fixed
  ([`calibrate_dp_kappa`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/calibrate_dp_kappa.md)
  gives the calibrated value);

- [`exnex_sampler`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/exnex_sampler.md):
  exchangeability-nonexchangeability (EXNEX) model;

- [`mem_fit`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/mem_fit.md):
  two-stage multisource exchangeability model (MEM); with more than 10
  other patients, the 10 most exchangeable sources are kept, as in the
  iterated MEM.

[`nof1_fit`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/nof1_fit.md)
fits any of them from a data frame, and
[`patient_effects`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/patient_effects.md)
returns the patient-specific treatment effects of any fit.
[`estimate_partition`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/estimate_partition.md)
gives the partition that minimizes the posterior expected variation of
information, and
[`prior_n_clusters`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/prior_n_clusters.md)
the prior distribution of the number of clusters. Data:
[`nof1_example`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/nof1_example.md)
(simulated) and
[`raynaud`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/raynaud.md).
See
[`vignette("BayesClustNof1")`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/articles/BayesClustNof1.md)
for a worked example.

## See also

Useful links:

- <https://github.com/abdullah-al-mamun-stat/BayesClustNof1>

- Report bugs at
  <https://github.com/abdullah-al-mamun-stat/BayesClustNof1/issues>

## Author

**Maintainer**: Md. Abdullah Al-Mamun <abdullah.al.mamun.stat@gmail.com>

Authors:

- Andrew G. Chapple
