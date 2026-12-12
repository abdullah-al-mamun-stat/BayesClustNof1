# Two-stage multisource exchangeability model (MEM) for series of N-of-1 trials

Multisource exchangeability models (Kaizer et al., 2018) work from
summary estimates, so they are fitted in two stages.

1.  The outcome model of the package, with the baselines, the treatment
    effects and the time, block and period effects all as fixed effects,
    is fitted by generalized least squares, with AR(1) errors that
    restart in every treatment period (Prais-Winsten transformation;
    \\\rho\\ by maximum profile likelihood over \\(-0.95, 0.95)\\) or
    with independent errors. This gives each patient's estimate
    \\\hat\beta_i\\ and standard error \\s_i\\.

2.  Each patient in turn is the primary source and the others are
    supplementary sources. A Gaussian MEM with known variances
    \\s_i^2\\, flat priors on the source means and prior probability
    `prior_ex` that each source is exchangeable with the primary one
    averages in closed form over all sets of exchangeable sources. If
    there are more than `max_sources` sources, the iterated MEM of Brown
    et al. (2021) keeps the `max_sources` sources with the largest
    marginal posterior probability of exchangeability (each from the MEM
    with the primary source and that source alone).

No random numbers are used. The posterior of each patient's effect is a
mixture of normal distributions; its 95\\ mixture distribution function.

## Usage

``` r
mem_fit(ID, Y, A, t, B, P, ar1 = TRUE, max_sources = 10, prior_ex = 0.5)
```

## Arguments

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

- ar1:

  Logical; AR(1) errors within each treatment period in the first stage
  (default `TRUE`, as in the paper).

- max_sources:

  Maximum number of supplementary sources kept for each patient
  (iterated MEM); the paper uses 10.

- prior_ex:

  Prior probability that a source is exchangeable with the primary
  source.

## Value

A list with

- subject_summary:

  for each patient, the MEM posterior mean of \\\beta_i\\, its 95\\
  \\\beta_i \> 0\\ and \\\beta_i \< 0\\;

- first_stage:

  the first-stage estimates, standard errors, intervals \\\hat\beta_i
  \pm 1.96 s_i\\ and normal-approximation probabilities;

- sources:

  for each patient, the supplementary sources kept and their posterior
  probabilities of exchangeability with the primary source;

- rho, sigma_sq:

  the first-stage autocorrelation and error variance;

- settings:

  the arguments used.

## References

Kaizer, A. M., Koopmeiners, J. S. and Hobbs, B. P. (2018). Bayesian
hierarchical modeling based on multisource exchangeability.
*Biostatistics* 19, 169–184.

Brown, R., Fan, Y., Das, K. and Wolfson, J. (2021). Iterated multisource
exchangeability models for individualized inference with an application
to mobile sensor data. *Biometrics* 77, 401–412.

## See also

[`nof1_fit`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/nof1_fit.md).

## Examples

``` r
d <- nof1_example
fit <- mem_fit(ID = d$ID, Y = d$Y, A = d$A, t = d$t, B = d$B, P = d$P)
fit$subject_summary
#>    ID         beta   lower_95  upper_95 Pr_positive  Pr_negative
#> 1   1  0.060486697 -0.3376658 0.5035060   0.6064590 0.3935410128
#> 2   2  0.071762955 -0.3208796 0.5183896   0.6265625 0.3734374679
#> 3   3  1.608130279  0.6590708 2.2988359   0.9998297 0.0001702596
#> 4   4  0.002875441 -0.4159596 0.4140666   0.5081958 0.4918042179
#> 5   5 -0.025334141 -0.4591266 0.3759160   0.4594878 0.5405122447
#> 6   6 -0.071611109 -0.5250242 0.3137409   0.3764367 0.6235632851
#> 7   7  1.554947886  0.5164772 2.2516556   0.9996649 0.0003351113
#> 8   8  0.001740211 -0.4175949 0.4124103   0.5062482 0.4937518350
#> 9   9  0.005449986 -0.4145414 0.4200944   0.5125635 0.4874365213
#> 10 10  0.043038436 -0.3611641 0.4764180   0.5765553 0.4234447122
fit$first_stage
#>    ID    estimate        se   lower_95  upper_95 Pr_positive  Pr_negative
#> 1   1  0.24259570 0.3690299 -0.4807029 0.9658943   0.7445342 2.554658e-01
#> 2   2  0.28560683 0.3621636 -0.4242338 0.9954475   0.7848308 2.151692e-01
#> 3   3  1.67763452 0.3621636  0.9677939 2.3874752   0.9999982 1.808512e-06
#> 4   4 -0.03382443 0.3621636 -0.7436651 0.6760162   0.4627947 5.372053e-01
#> 5   5 -0.17234961 0.3690299 -0.8956482 0.5509489   0.3202377 6.797623e-01
#> 6   6 -0.36331681 0.3621636 -1.0731575 0.3465239   0.1578860 8.421140e-01
#> 7   7  1.62375205 0.3621636  0.9139114 2.3335927   0.9999963 3.671832e-06
#> 8   8 -0.03935155 0.3621636 -0.7491922 0.6704891   0.4567373 5.432627e-01
#> 9   9 -0.02218657 0.3690299 -0.7454851 0.7011120   0.4760295 5.239705e-01
#> 10 10  0.16265091 0.3690299 -0.5606476 0.8859495   0.6703040 3.296960e-01
```
