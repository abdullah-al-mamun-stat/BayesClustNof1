# Bayesian hierarchical model for series of N-of-1 trials

Fits the hierarchical model, in which the patient means and treatment
effects are drawn from normal distributions, \\\mu_i \sim N(\tilde\mu,
\sigma^2\_\mu)\\ and \\\beta_i \sim N(\tilde\beta, \sigma^2\_\beta)\\,
with flat priors on the centres and half-Cauchy priors on
\\\sigma\_\mu\\ and \\\sigma\_\beta\\ (or fixed variances). Patient
effects are drawn exactly by Gibbs sampling, spike-and-slab indicators
by collapsed Gibbs sampling, the error variance has prior
\\1/\sigma^2\\, and AR(1) errors within treatment periods are available
(`ar1 = TRUE`).

## Usage

``` r
hierarchical_sampler(
  iter,
  ID,
  Y,
  A,
  t,
  B,
  P,
  p_zeta_alpha = 0.1,
  p_zeta_gamma = 0.1,
  p_zeta_delta = 0.1,
  sigma_sq_alpha = 1,
  sigma_sq_gamma = 1,
  sigma_sq_delta = 1,
  sigma_sq_mu = NULL,
  sigma_sq_beta = NULL,
  A_mu = 5,
  A_beta = 1,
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

- p_zeta_alpha, p_zeta_gamma, p_zeta_delta:

  Prior inclusion probabilities.

- sigma_sq_alpha, sigma_sq_gamma, sigma_sq_delta:

  Slab variances.

- sigma_sq_mu, sigma_sq_beta:

  `NULL` (default) estimates the between-subject variance with a
  half-Cauchy prior; a number fixes it (e.g. 25 reproduces the original
  comparator).

- A_mu, A_beta:

  Half-Cauchy scales for \\\sigma\_\mu\\ and \\\sigma\_\beta\\, in
  outcome units.

- ar1:

  Logical; AR(1) errors within each treatment period.

- rho_jump:

  Random-walk standard deviation for `atanh(rho)`.

## Value

A list with the same components as before (`subject_summary`,
`other_summary`, `bar_summary`, `alpha_summary`, `gamma_summary`,
`delta_summary`, `posterior_samples`, ...), plus `sigma_sq_mu`,
`sigma_sq_beta` and `rho` in `other_summary`, Rao-Blackwellised
inclusion probabilities, and the raw sampler output in `raw`.

## See also

[`nof1_fit`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/nof1_fit.md)
for a single interface to all models.

## Examples

``` r
d <- nof1_example
set.seed(1)
fit <- hierarchical_sampler(iter = 2000, ID = d$ID, Y = d$Y, A = d$A,
                            t = d$t, B = d$B, P = d$P, ar1 = TRUE)
fit$subject_summary
#>    ID         mu          beta            mu_95CI       beta_95CI
#> 1   1 -14.685166  1.324395e-01 (-15.244, -14.043) (-0.552, 0.753)
#> 2   2   8.298101  3.221184e-01     (7.671, 8.955)  (-0.33, 0.931)
#> 3   3  -4.666708  1.320018e+00    (-5.359, -3.99)  (0.473, 2.076)
#> 4   4  15.206567  2.842646e-02   (14.571, 15.903) (-0.669, 0.663)
#> 5   5   7.932580  8.409029e-02     (7.396, 8.512) (-0.586, 0.666)
#> 6   6  -4.654202 -1.124178e-01   (-5.251, -4.024)  (-0.796, 0.54)
#> 7   7  12.324785  1.244851e+00   (11.665, 12.972)   (0.49, 2.012)
#> 8   8 -14.546260 -1.726424e-06 (-15.177, -13.856)  (-0.709, 0.67)
#> 9   9   2.726663  1.524438e-01     (2.145, 3.392) (-0.566, 0.818)
#> 10 10 -14.757816  9.147290e-02 (-15.329, -14.109) (-0.609, 0.733)
# no-pooling reference: between-patient variances fixed at 25
fit_np <- hierarchical_sampler(iter = 2000, ID = d$ID, Y = d$Y, A = d$A, t = d$t,
                               B = d$B, P = d$P, sigma_sq_mu = 25, sigma_sq_beta = 25)
```
