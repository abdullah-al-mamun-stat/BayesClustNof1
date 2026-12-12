# Prior distribution of the number of clusters

For the home-host clustering prior \\p(\zeta) \propto r^{N-K}\\, \\r =
p_c/(1-p_c)\\, the prior on the number of clusters \\K\\ is \$\$p(K)
\propto \binom{N}{K} K^{N-K} r^{N-K},\$\$ with normalizing constant
\\Z(r) = \sum\_{K=1}^{N} \binom{N}{K} K^{N-K} r^{N-K}\\ (Proposition 1
of the paper). For a Dirichlet-process mixture with concentration
\\\kappa\\, \\p(K) = \kappa^K \|s(N, K)\| \Gamma(\kappa)/\Gamma(\kappa +
N)\\, where \\\|s(N, K)\|\\ are the unsigned Stirling numbers of the
first kind. Give exactly one of `clust_prob` and `kappa`.

## Usage

``` r
prior_n_clusters(N, clust_prob = NULL, kappa = NULL)
```

## Arguments

- N:

  Number of patients.

- clust_prob:

  Clustering probability \\p_c\\ of the home-host prior (\\0 \le p_c \le
  1\\).

- kappa:

  Concentration of a Dirichlet-process prior (\\\kappa \> 0\\).

## Value

A list with `prob` (the prior probabilities of \\K = 1, \dots, N\\),
`mean` (the prior mean of \\K\\) and, for the home-host prior, `log_Z`
(\\\log Z(r)\\, `NA` for \\p_c\\ equal to 0 or 1).

## See also

[`calibrate_dp_kappa`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/calibrate_dp_kappa.md).

## Examples

``` r
# prior mean number of clusters for N = 10 and p_c = 0.1, 0.3, 0.5, 0.9
sapply(c(0.1, 0.3, 0.5, 0.9), function(pc) prior_n_clusters(10, clust_prob = pc)$mean)
#> [1] 6.907998 5.349970 4.528064 3.022986
prior_n_clusters(38, clust_prob = 0.3)$mean
#> [1] 15.38505
prior_n_clusters(10, kappa = calibrate_dp_kappa(10))$mean
#> [1] 5.349974
```
