# Calibrate the concentration of a Dirichlet-process mixture

Finds the concentration \\\kappa\\ for which the prior mean number of
clusters of a Dirichlet-process mixture, \\\sum\_{i=0}^{N-1}
\kappa/(\kappa + i)\\, equals that of the home-host clustering prior
with clustering probability `clust_prob` (the DP-cal model of the
paper). For the paper's values (\\p_c = 0.3\\) this gives \\\kappa =
3.93\\, 6.05 and 9.12 for \\N = 10\\, 20 and 38.

## Usage

``` r
calibrate_dp_kappa(N, clust_prob = 0.3)
```

## Arguments

- N:

  Number of patients.

- clust_prob:

  Clustering probability of the home-host prior, strictly between 0 and
  1.

## Value

The calibrated concentration.

## See also

[`dp_sampler`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/dp_sampler.md),
[`prior_n_clusters`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/prior_n_clusters.md).

## Examples

``` r
calibrate_dp_kappa(10)
#> [1] 3.927307
calibrate_dp_kappa(38, clust_prob = 0.3)
#> [1] 9.115064
```
