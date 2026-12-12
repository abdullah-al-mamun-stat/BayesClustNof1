# Exchangeability-nonexchangeability (EXNEX) model for series of N-of-1 trials

Fits the EXNEX prior of Neuenschwander et al. (2016) to the patient
means and to the treatment effects. With prior probability `pi_ex` a
patient's effect is exchangeable (EX), \\\beta_i \sim N(m, \tau^2)\\,
and otherwise (NEX) it has its own weakly informative prior, \\\beta_i
\sim N(\\`nex_mean_beta`\\, \\`nex_sd_beta`\\^2)\\; for \\\mu_i\\ the
NEX prior is \\N(\bar y,\\ `nex_sd_mu`\\^2)\\, where \\\bar y\\ is the
average of the patients' sample means. The exchangeable mean has the
vague prior \\m \sim N(0,\\ `m_prior_sd`\\^2)\\ for \\\beta\\ and
\\N(\bar y,\\ `m_prior_sd`\\^2)\\ for \\\mu\\ (with a flat prior the
EXNEX posterior is improper), and \\\tau\\ has the half-Cauchy prior of
[`clustering_sampler`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/clustering_sampler.md).
Each iteration draws every patient's component with its value integrated
out, then the value from its normal full conditional, then \\m\\ and
\\\tau\\ given the EX values (from their priors if no patient is EX).
Design effects, error variance and AR(1) errors as in
[`hierarchical_sampler`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/hierarchical_sampler.md).

## Usage

``` r
exnex_sampler(
  iter,
  ID,
  Y,
  A,
  t,
  B,
  P,
  pi_ex = 0.5,
  nex_sd_mu = 10,
  nex_mean_beta = 0,
  nex_sd_beta = 5,
  m_prior_sd = 100,
  p_zeta_alpha = 0.1,
  p_zeta_gamma = 0.1,
  p_zeta_delta = 0.1,
  sigma_sq_alpha = 1,
  sigma_sq_gamma = 1,
  sigma_sq_delta = 1,
  A_tau_mu = 5,
  A_tau_beta = 1,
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

- pi_ex:

  Prior probability that a patient is exchangeable.

- nex_sd_mu:

  Standard deviation of the NEX prior of the patient means.

- nex_mean_beta, nex_sd_beta:

  Mean and standard deviation of the NEX prior of the treatment effects.

- m_prior_sd:

  Standard deviation of the prior of the exchangeable means.

- p_zeta_alpha, p_zeta_gamma, p_zeta_delta:

  Prior inclusion probabilities.

- sigma_sq_alpha, sigma_sq_gamma, sigma_sq_delta:

  Slab variances.

- A_tau_mu, A_tau_beta:

  Half-Cauchy scales for the exchangeable standard deviations.

- ar1:

  Logical; AR(1) errors within each treatment period.

- rho_jump:

  Random-walk standard deviation for `atanh(rho)`.

## Value

As
[`hierarchical_sampler`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/hierarchical_sampler.md),
plus `exchangeability_summary` (posterior probability that each
patient's baseline and treatment effect are exchangeable), the EX
indicators in `posterior_samples$ex_mu` and `posterior_samples$ex_beta`,
and `n_empty_ex`, the number of iterations (burn-in included) in which
no patient was exchangeable.

## References

Neuenschwander, B., Wandel, S., Roychoudhury, S. and Bailey, S. (2016).
Robust exchangeability designs for early phase clinical trials with
multiple strata. *Pharmaceutical Statistics* 15, 123–134.

## See also

[`nof1_fit`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/nof1_fit.md).

## Examples

``` r
d <- nof1_example
set.seed(1)
fit <- exnex_sampler(iter = 2000, ID = d$ID, Y = d$Y, A = d$A, t = d$t,
                     B = d$B, P = d$P, ar1 = TRUE)
fit$exchangeability_summary
#>    ID Pr_EX_mu Pr_EX_beta
#> 1   1    0.904      0.919
#> 2   2    0.057      0.894
#> 3   3    0.064      0.084
#> 4   4    0.056      0.902
#> 5   5    0.051      0.881
#> 6   6    0.069      0.873
#> 7   7    0.047      0.086
#> 8   8    0.896      0.917
#> 9   9    0.040      0.898
#> 10 10    0.910      0.915
```
