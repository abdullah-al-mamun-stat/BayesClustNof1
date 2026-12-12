# Point estimate of the partition from posterior cluster labels

Chooses, among the sampled partitions, the one with the smallest
posterior expected loss: Binder's loss (Dahl's least-squares method) or
the variation of information (Wade and Ghahramani, 2018).

## Usage

``` r
estimate_partition(label_draws, loss = c("VI", "Binder"), max_draws = 500)
```

## Arguments

- label_draws:

  Matrix of cluster labels, draws in rows and patients in columns (e.g.
  `fit$posterior_samples$zeta_beta` from
  [`clustering_sampler`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/clustering_sampler.md)).

- loss:

  `"VI"` or `"Binder"`.

- max_draws:

  Maximum number of draws used (thinned evenly) to keep the VI
  computation fast.

## Value

A list with `labels` (1..K), `groups` and `expected_loss`.
