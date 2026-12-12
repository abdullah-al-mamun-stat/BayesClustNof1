# Dirichlet-process mixture model for series of N-of-1 trials

Fits a Dirichlet-process (DP) mixture to the patient means and to the
treatment effects, \\\beta_i \mid G \sim G\\ with \\G \sim DP\\\kappa,
N(m, \tau^2)\\\\ (likewise for \\\mu_i\\), with the base distribution
and priors of
[`clustering_sampler`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/clustering_sampler.md):
\\m\\ flat and \\\tau\\ half-Cauchy. Like the clustering model, the DP
mixture contains the hierarchical model (\\\kappa \to \infty\\) and
complete pooling (\\\kappa \to 0\\); its partition prior is the product
partition model with cohesion \\\kappa (n-1)!\\, which favors one large
cluster. The clusters are updated with Algorithm 8 of Neal (2000) (three
auxiliary values), every cluster value is then drawn exactly, followed
by \\m\\ and \\\tau\\; with \\\kappa \sim Gamma(a, b)\\ the
concentration is updated as in Escobar and West (1995). Design effects,
error variance and AR(1) errors as in
[`hierarchical_sampler`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/hierarchical_sampler.md).

## Usage

``` r
dp_sampler(
  iter,
  ID,
  Y,
  A,
  t,
  B,
  P,
  kappa_mu = NULL,
  kappa_beta = NULL,
  kappa_prior = c(1, 1),
  p_zeta_alpha = 0.1,
  p_zeta_gamma = 0.1,
  p_zeta_delta = 0.1,
  sigma_sq_alpha = 1,
  sigma_sq_gamma = 1,
  sigma_sq_delta = 1,
  A_tau_mu = 5,
  A_tau_beta = 1,
  n_aux = 3L,
  ar1 = FALSE,
  rho_jump = 0.05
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

- kappa_mu, kappa_beta:

  `NULL` (default): the concentration has a Gamma prior (`kappa_prior`)
  and is estimated; a positive number fixes it.

- kappa_prior:

  Shape and rate `c(a, b)` of the Gamma prior on a concentration that is
  estimated.

- p_zeta_alpha, p_zeta_gamma, p_zeta_delta:

  Prior inclusion probabilities.

- sigma_sq_alpha, sigma_sq_gamma, sigma_sq_delta:

  Slab variances.

- A_tau_mu, A_tau_beta:

  Half-Cauchy scales for the base standard deviations.

- n_aux:

  Number of auxiliary values in Algorithm 8 of Neal (2000).

- ar1:

  Logical; AR(1) errors within each treatment period.

- rho_jump:

  Random-walk standard deviation for `atanh(rho)`.

## Value

As
[`hierarchical_sampler`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/hierarchical_sampler.md),
plus `coclustering_mu` and `coclustering_beta` (posterior similarity
matrices) and `n_clusters_summary`. The cluster labels are in
`posterior_samples$c_mu` and `posterior_samples$c_beta`, the
concentrations in `posterior_samples$kappa_mu` and
`posterior_samples$kappa_beta`.

## Details

The paper uses two versions: \\\kappa \sim Gamma(1, 1)\\
(`kappa_mu = NULL`, `kappa_beta = NULL`, the default) and \\\kappa\\
fixed so that the prior mean number of clusters equals that of the
clustering model with \\p_c = 0.3\\ (`kappa_mu = k, kappa_beta = k` with
`k <- calibrate_dp_kappa(N)`;
[`nof1_fit`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/nof1_fit.md)
does this with `model = "dp", kappa = "calibrated"`).

## References

Neal, R. M. (2000). Markov chain sampling methods for Dirichlet process
mixture models. *Journal of Computational and Graphical Statistics* 9,
249–265.

Escobar, M. D. and West, M. (1995). Bayesian density estimation and
inference using mixtures. *Journal of the American Statistical
Association* 90, 577–588.

## See also

[`calibrate_dp_kappa`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/calibrate_dp_kappa.md),
[`nof1_fit`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/nof1_fit.md).

## Examples

``` r
d <- nof1_example
set.seed(1)
fit <- dp_sampler(iter = 2000, ID = d$ID, Y = d$Y, A = d$A, t = d$t,
                  B = d$B, P = d$P, ar1 = TRUE)
fit$n_clusters_summary
#>   parameter  mean median
#> 1        mu 6.256      6
#> 2      beta 2.722      2
# concentration calibrated to the prior mean number of clusters of p_c = 0.3
k <- calibrate_dp_kappa(N = 10, clust_prob = 0.3)
set.seed(1)
fit_cal <- dp_sampler(iter = 2000, ID = d$ID, Y = d$Y, A = d$A, t = d$t,
                      B = d$B, P = d$P, kappa_mu = k, kappa_beta = k, ar1 = TRUE)
```
