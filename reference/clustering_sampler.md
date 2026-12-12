# Bayesian home-host clustering model for series of N-of-1 trials

Fits the home-host clustering model (indicators `zeta_mu`, `zeta_beta`;
prior \\p(\zeta) \propto r^{N-K}\\, \\r = p_c/(1-p_c)\\). Home values
have a proper base distribution \\N(m, \tau^2)\\ (m flat, \\\tau\\
half-Cauchy), so \\p_c = 0\\ gives the hierarchical model and \\p_c =
1\\ complete pooling (one cluster). Each iteration makes \\N\\ moves,
each with an acceptance probability derived from detailed balance: a
patient is picked at random; a home (with or without guests) proposes a
cluster move (it and all its guests join another home) or a split (two
or more of its guests leave to form a new cluster), with probability 1/2
each; a guest proposes to return home or to switch host, with
probability 1/2 each. Home values are then drawn exactly. Design
effects, error variance and AR(1) as in
[`hierarchical_sampler`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/hierarchical_sampler.md).

## Usage

``` r
clustering_sampler(
  iter,
  ID,
  Y,
  A,
  t,
  B,
  P,
  clust_prob = 0.3,
  p_zeta_alpha = 0.1,
  p_zeta_gamma = 0.1,
  p_zeta_delta = 0.1,
  sigma_sq_alpha = 1,
  sigma_sq_gamma = 1,
  sigma_sq_delta = 1,
  A_tau_mu = 5,
  A_tau_beta = 1,
  tau_sq_mu_fixed = NULL,
  tau_sq_beta_fixed = NULL,
  q_sd_mu = 1,
  q_sd_beta = 1,
  ar1 = FALSE,
  rho_jump = 0.05,
  sampler = c("one-sweep", "lone-home"),
  estimate_pc = FALSE,
  pc_prior = c(1, 1),
  pc_step = 1.5
)
```

## Arguments

- iter:

  Total number of MCMC iterations; the first half is burn-in.

- ID:

  Subject IDs (one per observation). Data must be sorted by subject and
  time.

- Y:

  Outcome.

- A:

  Treatment indicator (lowest level = reference).

- t:

  Time within period.

- B:

  Block indicator (lowest level = reference).

- P:

  Period position within a block, e.g. 1 and 2 (lowest level =
  reference).

- clust_prob:

  Clustering probability \\p_c\\, with \\0 \le p_c \le 1\\. With
  `clust_prob = 0` every patient is its own cluster and the model is the
  hierarchical model (as fitted by
  [`hierarchical_sampler`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/hierarchical_sampler.md));
  with `clust_prob = 1` all patients form one cluster (complete pooling:
  one baseline and one treatment effect for all patients). With
  `estimate_pc = TRUE` it is the starting value of both clustering
  probabilities and must lie strictly between 0 and 1.

- p_zeta_alpha, p_zeta_gamma, p_zeta_delta:

  Prior inclusion probabilities.

- sigma_sq_alpha, sigma_sq_gamma, sigma_sq_delta:

  Slab variances.

- A_tau_mu, A_tau_beta:

  Half-Cauchy scales for the base standard deviations.

- tau_sq_mu_fixed, tau_sq_beta_fixed:

  `NULL` = estimate the base variance (default, as in the paper); a
  number fixes it.

- q_sd_mu, q_sd_beta:

  Standard deviation of the proposal for a new home value (return-home
  and split moves).

- ar1:

  Logical; AR(1) errors within each treatment period.

- rho_jump:

  Random-walk standard deviation for `atanh(rho)`.

- sampler:

  `"one-sweep"` (default) for the moves described above, or
  `"lone-home"` for the sampler of versions 0.1.x (identical draws), in
  which only a home without guests can merge; `"lone-home"` cannot be
  combined with `clust_prob = 1`.

- estimate_pc:

  Logical; if `TRUE`, the clustering probabilities of \\\mu\\ and
  \\\beta\\ are estimated (separately), each with the prior `pc_prior`.
  With `FALSE` (default) the draws are identical to version 0.3.0.

- pc_prior:

  Shape parameters `c(a, b)` of the Beta prior on each clustering
  probability when `estimate_pc = TRUE`.

- pc_step:

  Standard deviation of the random walk on \\logit(p_c)\\.

## Value

As
[`hierarchical_sampler`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/hierarchical_sampler.md),
plus `coclustering_mu`, `coclustering_beta` (posterior similarity
matrices: the posterior probability that two patients share a cluster),
`n_clusters_summary` and `clustering_summary` (posterior probability
that each subject is a home). `raw` also holds the numbers of accepted
clustering moves in each iteration (`accept_mu`, `accept_beta`). With
`estimate_pc = TRUE`, the draws of the clustering probabilities are in
`posterior_samples$pc_mu` and `posterior_samples$pc_beta` and are
summarised in `other_summary`.

## Details

With `estimate_pc = TRUE`, the clustering probabilities of the baselines
and of the treatment effects are estimated, each with a \\Beta(a, b)\\
prior (`pc_prior = c(a, b)`). Because the prior on the indicators has
the closed-form normalizing constant \\Z(r) = \sum\_{K=1}^{N}
\binom{N}{K} K^{N-K} r^{N-K}\\ (see
[`prior_n_clusters`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/prior_n_clusters.md)),
each \\p_c\\ is updated after its clustering moves by a random-walk
Metropolis step on \\logit(p_c)\\. This is the model recommended as the
default in the paper (`pc_prior = c(1, 1)`).

## See also

[`nof1_fit`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/nof1_fit.md)
for a single interface to all models.

## Examples

``` r
d <- nof1_example
set.seed(1)
fit <- clustering_sampler(iter = 2000, ID = d$ID, Y = d$Y, A = d$A, t = d$t,
                          B = d$B, P = d$P, clust_prob = 0.3, ar1 = TRUE)
fit$subject_summary
#>    ID         mu         beta            mu_95CI       beta_95CI
#> 1   1 -14.730162  0.086665055 (-15.211, -14.263) (-0.389, 0.695)
#> 2   2   8.079700  0.366276357     (7.607, 8.578) (-0.155, 1.113)
#> 3   3  -4.789887  1.481068826   (-5.233, -4.314)    (0.89, 2.03)
#> 4   4  15.149067  0.011772800   (14.559, 15.743)  (-0.536, 0.55)
#> 5   5   8.049785 -0.020989098     (7.565, 8.551) (-0.501, 0.467)
#> 6   6  -4.790338 -0.033722684   (-5.233, -4.314) (-0.534, 0.434)
#> 7   7  12.151202  1.475985718   (11.592, 12.774)   (0.735, 2.09)
#> 8   8 -14.722699  0.063781649 (-15.186, -14.259)  (-0.43, 0.592)
#> 9   9   2.651744  0.133019802     (2.092, 3.209) (-0.388, 0.709)
#> 10 10 -14.733213  0.007184313 (-15.213, -14.263) (-0.468, 0.468)
# \donttest{
# clustering probability estimated (the default recommended in the paper)
set.seed(1)
fit_pc <- clustering_sampler(iter = 4000, ID = d$ID, Y = d$Y, A = d$A, t = d$t,
                             B = d$B, P = d$P, ar1 = TRUE, estimate_pc = TRUE)
fit_pc$other_summary
#>          parameter       mean    lower_95   upper_95
#> 1 sigma_sq_epsilon  1.0190908  0.90712429  1.1433583
#> 2             m_mu  2.9392221 -7.69283487 12.5891609
#> 3           tau_mu 12.1625065  6.85453728 23.7260302
#> 4           m_beta  0.4619494 -0.64840037  1.7260019
#> 5         tau_beta  0.9975173  0.39429503  2.4793280
#> 6              rho  0.3904848  0.30572189  0.4725035
#> 7            pc_mu  0.2702751  0.03868954  0.6543269
#> 8          pc_beta  0.5434797  0.05814184  0.9704936
# }
```
