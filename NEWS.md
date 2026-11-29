# BayesClustNof1 0.3.0

* `clustering_sampler()` uses a new set of clustering moves (argument `sampler = "one-sweep"`,
  the default). In each iteration a patient is picked at random N times. A home, with or
  without guests, proposes a cluster move (it and all its guests join another home) or a split
  (two or more of its guests leave to form a new cluster with a new home), with probability
  1/2 each; a guest proposes to return home or to switch host, with probability 1/2 each.
  This is the algorithm of the dissertation (Figure 3.4) with the split added as the reverse of
  the cluster move and with acceptance probabilities derived from detailed balance; checked
  against exact posteriors over all partitions and against the proposal probabilities of the code.
* `clust_prob = 1` (complete pooling: all patients in one cluster) is now allowed.
* The model is unchanged, and the posterior for 0 < `clust_prob` < 1 is the same as in 0.1.x
  (checked); the draws differ because the sampler differs. `sampler = "lone-home"` gives the
  sampler of 0.1.x, with identical draws.
* This version produced all results in the paper. (A development version 0.2.0, with a separate
  split-merge step, was not released.)

# BayesClustNof1 0.1.1

* `clustering_sampler()` now accepts `clust_prob = 0`, which gives the hierarchical model
  (every patient is its own cluster; checked against `hierarchical_sampler()`). Values
  outside [0, 1) are refused as before; 1 (complete pooling) is refused because the sampler
  cannot reach a single cluster from several clusters that each contain guests.
* No other change: for 0 < `clust_prob` < 1 the draws are identical to version 0.1.0.

# BayesClustNof1 0.1.0

* First release. This version contains the code used for all results in
  Al-Mamun and Chapple (in preparation): `clustering_sampler()`,
  `hierarchical_sampler()` (including the no-pooling reference with fixed
  variances), `estimate_partition()`, and the data `nof1_example` and
  `raynaud`.
* Compared with the samplers in the dissertation (development package
  `mynof1pkg` 0.0.0.9000):
  * the home values of the clustering model have a proper base distribution
    N(m, tau^2) with a half-Cauchy prior on tau, so the hierarchical model is
    the limit p_c -> 0;
  * the acceptance probabilities of the merge, switch and return-home moves are
    derived from detailed balance (checked against exact posteriors);
  * the hierarchical model estimates the between-patient variances with
    half-Cauchy priors (fixed variances are still available);
  * spike-and-slab indicators are drawn by collapsed Gibbs sampling, the error
    variance has prior 1/sigma^2, and AR(1) errors are available (`ar1 = TRUE`).
