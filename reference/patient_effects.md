# Patient-specific treatment effects from any fitted model

Posterior mean, credible interval and posterior probabilities of a
positive and of a negative effect for each patient. Which sign is a
benefit depends on the outcome: if lower values are better (as for the
Raynaud Condition Score), a negative effect favors the active treatment.

## Usage

``` r
patient_effects(fit, level = 0.95)
```

## Arguments

- fit:

  The output of
  [`nof1_fit`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/nof1_fit.md),
  [`clustering_sampler`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/clustering_sampler.md),
  [`hierarchical_sampler`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/hierarchical_sampler.md),
  [`dp_sampler`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/dp_sampler.md),
  [`exnex_sampler`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/exnex_sampler.md)
  or
  [`mem_fit`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/mem_fit.md).

- level:

  Probability of the equal-tailed credible interval (for a MEM fit, only
  0.95).

## Value

A data frame with columns `ID`, `mean`, `lower`, `upper`, `Pr_positive`
and `Pr_negative`.

## Examples

``` r
fit <- nof1_fit(nof1_example, model = "hierarchical", iter = 2000, seed = 1)
patient_effects(fit)
#>    ID          mean      lower     upper Pr_positive Pr_negative
#> 1   1  1.324395e-01 -0.5523427 0.7531785       0.679       0.321
#> 2   2  3.221184e-01 -0.3297471 0.9305109       0.826       0.174
#> 3   3  1.320018e+00  0.4733316 2.0759745       1.000       0.000
#> 4   4  2.842646e-02 -0.6689437 0.6629496       0.546       0.454
#> 5   5  8.409029e-02 -0.5855476 0.6661733       0.609       0.391
#> 6   6 -1.124178e-01 -0.7962202 0.5395997       0.376       0.624
#> 7   7  1.244851e+00  0.4897453 2.0120184       1.000       0.000
#> 8   8 -1.726424e-06 -0.7093368 0.6695863       0.501       0.499
#> 9   9  1.524438e-01 -0.5664210 0.8184313       0.684       0.316
#> 10 10  9.147290e-02 -0.6091464 0.7333893       0.621       0.379
```
