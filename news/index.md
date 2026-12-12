# Changelog

## BayesClustNof1 0.4.0

- Every model of the paper is now in the package, with posterior draws
  identical to the code that produced the paper’s results (same seeds):
  - `clustering_sampler(..., estimate_pc = TRUE)`: the clustering
    probabilities of the baselines and of the treatment effects are
    estimated, each with a Beta prior (`pc_prior`, default Beta(1, 1)),
    by a random-walk Metropolis step on logit(p_c) that uses the
    closed-form normalizing constant of the prior on partitions. This is
    the default recommended in the paper.
  - [`dp_sampler()`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/dp_sampler.md):
    Dirichlet-process mixtures with the same base distribution
    (Algorithm 8 of Neal, 2000); concentration with a Gamma prior
    (Escobar and West, 1995) or fixed.
  - [`exnex_sampler()`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/exnex_sampler.md):
    exchangeability-nonexchangeability (EXNEX) model.
  - [`mem_fit()`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/mem_fit.md):
    two-stage multisource exchangeability model; with more than 10 other
    patients, the 10 most exchangeable sources are kept, as in the
    iterated MEM (no random numbers).
- New helpers:
  [`nof1_fit()`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/nof1_fit.md)
  fits any model from a data frame, with the paper’s recommended
  settings as defaults;
  [`patient_effects()`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/patient_effects.md)
  gives the patient-specific effects of any fit;
  [`prior_n_clusters()`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/prior_n_clusters.md)
  gives the prior distribution of the number of clusters (home-host or
  Dirichlet-process prior);
  [`calibrate_dp_kappa()`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/calibrate_dp_kappa.md)
  gives the concentration matched to the prior mean number of clusters
  of the clustering model.
- Every call that version 0.3.0 accepts gives exactly the same output
  (checked for the clustering sampler with p_c = 0, 0.3, 0.9 and 1, both
  sets of moves, fixed base variances, the hierarchical model and the
  no-pooling reference).
- The vignette has new sections on estimating p_c and on the other
  local-borrowing models, and reproduces the Raynaud results of these
  models in the paper.
- A guide, *Borrowing Strength Across a Series of N-of-1 Trials*,
  explains the models, their priors and sampler, how to read their
  output and how to choose among them, with worked analyses of
  `nof1_example` and `raynaud`. It is an article on the new package
  website, <https://abdullah-al-mamun-stat.github.io/BayesClustNof1/>,
  and a PDF in `guide/` of the GitHub repository.
- `raynaud`: the year of the Dryad data citation is 2019.
- `citation("BayesClustNof1")` cites the paper as arXiv:2612.09767; the
  vignette links the reproducibility archive of the paper (Zenodo);
  author name as in the paper (Md. Abdullah Al-Mamun).

## BayesClustNof1 0.3.0

- [`clustering_sampler()`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/clustering_sampler.md)
  uses a new set of clustering moves (argument `sampler = "one-sweep"`,
  the default). In each iteration a patient is picked at random N times.
  A home, with or without guests, proposes a cluster move (it and all
  its guests join another home) or a split (two or more of its guests
  leave to form a new cluster with a new home), with probability 1/2
  each; a guest proposes to return home or to switch host, with
  probability 1/2 each. This is the algorithm of the dissertation
  (Figure 3.4) with the split added as the reverse of the cluster move
  and with acceptance probabilities derived from detailed balance;
  checked against exact posteriors over all partitions and against the
  proposal probabilities of the code.
- `clust_prob = 1` (complete pooling: all patients in one cluster) is
  now allowed.
- The model is unchanged, and the posterior for 0 \< `clust_prob` \< 1
  is the same as in 0.1.x (checked); the draws differ because the
  sampler differs. `sampler = "lone-home"` gives the sampler of 0.1.x,
  with identical draws.
- This version produced all results in the paper. (A development version
  0.2.0, with a separate split-merge step, was not released.)

## BayesClustNof1 0.1.1

- [`clustering_sampler()`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/clustering_sampler.md)
  now accepts `clust_prob = 0`, which gives the hierarchical model
  (every patient is its own cluster; checked against
  [`hierarchical_sampler()`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/hierarchical_sampler.md)).
  Values outside \[0, 1) are refused as before; 1 (complete pooling) is
  refused because the sampler cannot reach a single cluster from several
  clusters that each contain guests.
- No other change: for 0 \< `clust_prob` \< 1 the draws are identical to
  version 0.1.0.

## BayesClustNof1 0.1.0

- First release. This version contains the code used for all results in
  Al-Mamun and Chapple (in preparation):
  [`clustering_sampler()`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/clustering_sampler.md),
  [`hierarchical_sampler()`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/hierarchical_sampler.md)
  (including the no-pooling reference with fixed variances),
  [`estimate_partition()`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/estimate_partition.md),
  and the data `nof1_example` and `raynaud`.
- Compared with the samplers in the dissertation (development package
  `mynof1pkg` 0.0.0.9000):
  - the home values of the clustering model have a proper base
    distribution N(m, tau^2) with a half-Cauchy prior on tau, so the
    hierarchical model is the limit p_c -\> 0;
  - the acceptance probabilities of the merge, switch and return-home
    moves are derived from detailed balance (checked against exact
    posteriors);
  - the hierarchical model estimates the between-patient variances with
    half-Cauchy priors (fixed variances are still available);
  - spike-and-slab indicators are drawn by collapsed Gibbs sampling, the
    error variance has prior 1/sigma^2, and AR(1) errors are available
    (`ar1 = TRUE`).
