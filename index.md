# BayesClustNof1

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24429339.svg)](https://doi.org/10.5281/zenodo.24429339)

Bayesian clustering and hierarchical models for series of N-of-1 trials.

When several patients complete N-of-1 trials with a common protocol, the
standard hierarchical model pulls every patient’s treatment effect
toward the same population mean. **BayesClustNof1** fits the *home–host
clustering model*, which groups patients with similar treatment effects
and borrows information mainly within those groups, with its clustering
probability fixed or estimated. It also fits every comparison model of
the accompanying paper: the hierarchical model, Dirichlet-process
mixtures, the exchangeability–nonexchangeability (EXNEX) model, a
two-stage multisource exchangeability model (MEM), and the no-pooling
and complete-pooling references. All Bayesian models include
spike-and-slab priors for time, block and period effects and optional
AR(1) errors within treatment periods; the samplers are written in C++
(Rcpp).

Website: <https://abdullah-al-mamun-stat.github.io/BayesClustNof1/>

## Installation

``` r

# install.packages("remotes")
remotes::install_github("abdullah-al-mamun-stat/BayesClustNof1", build_vignettes = TRUE)
```

A C++ compiler is needed (Rtools on Windows, Xcode command line tools on
macOS).

## Guide

*Borrowing Strength Across a Series of N-of-1 Trials* ([read
online](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/articles/nof1-borrowing-guide.html),
[PDF, 20
pages](https://github.com/abdullah-al-mamun-stat/BayesClustNof1/blob/main/guide/nof1_borrowing_guide.pdf))
explains global and local borrowing of patient-specific treatment
effects: the outcome model, the hierarchical model, the home–host
clustering model and the prior it induces on partitions, the estimation
of the clustering probability, the sampler, the other local-borrowing
models, and how to read and choose among them, with worked analyses of
the simulated example and the Raynaud data. Its LaTeX source, its
figures and the scripts that reproduce every number are in
[`guide/`](https://github.com/abdullah-al-mamun-stat/BayesClustNof1/tree/main/guide).

## Example

``` r

library(BayesClustNof1)
d <- nof1_example                      # 10 simulated patients; patients 3 and 7 respond

# the model recommended in the paper: clustering model with the clustering
# probability estimated, AR(1) errors, 20,000 iterations
fit <- nof1_fit(d, model = "clustering", seed = 1)
fit                                    # patient-specific effects
patient_effects(fit)                   # mean, 95% interval, P(beta > 0), P(beta < 0)
fit$coclustering_beta                  # posterior probability that two patients share an effect

# every model of the paper
models <- c("clustering", "hierarchical", "dp", "exnex", "mem", "no_pooling", "complete_pooling")
fits <- lapply(models, function(m) nof1_fit(d, model = m, seed = 1))
names(fits) <- models
sapply(fits, function(f) round(patient_effects(f)$mean, 2))
```

The samplers can also be called directly, with the data as vectors:

``` r

set.seed(1)
fit_c <- clustering_sampler(iter = 20000, ID = d$ID, Y = d$Y, A = d$A, t = d$t,
                            B = d$B, P = d$P, clust_prob = 0.3, ar1 = TRUE)
```

The vignette,
[`vignette("BayesClustNof1")`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/articles/BayesClustNof1.md)
(“Get started” on the website), covers the data format, the output, the
choice of the clustering probability, the other local-borrowing models,
convergence checks and the reanalysis of the Raynaud data (`raynaud`)
from the paper.

## Main functions

| Function | Model |
|----|----|
| [`nof1_fit()`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/nof1_fit.md) | any model below, from a data frame, with the paper’s recommended settings as defaults |
| [`clustering_sampler()`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/clustering_sampler.md) | home–host clustering model; `clust_prob = 0` gives the hierarchical model, `clust_prob = 1` complete pooling, and `estimate_pc = TRUE` estimates the clustering probabilities (Beta priors) |
| [`hierarchical_sampler()`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/hierarchical_sampler.md) | hierarchical model (half-Cauchy priors on the between-patient SDs); with `sigma_sq_mu = 25, sigma_sq_beta = 25`, the no-pooling reference |
| [`dp_sampler()`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/dp_sampler.md) | Dirichlet-process mixture with the same base distribution; concentration with a Gamma prior or fixed ([`calibrate_dp_kappa()`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/calibrate_dp_kappa.md) gives the value matched to the clustering model) |
| [`exnex_sampler()`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/exnex_sampler.md) | exchangeability–nonexchangeability (EXNEX) model |
| [`mem_fit()`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/mem_fit.md) | two-stage multisource exchangeability model; with more than 10 other patients, the 10 most exchangeable sources are kept, as in the iterated MEM |
| [`patient_effects()`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/patient_effects.md) | patient-specific treatment effects of any fit |
| [`estimate_partition()`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/estimate_partition.md) | partition minimizing the posterior expected variation of information |
| [`prior_n_clusters()`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/prior_n_clusters.md) | prior distribution of the number of clusters (home–host or Dirichlet-process prior) |

## Reproducibility

The package contains the samplers that produced all results in the
paper: with the same seeds, it gives the same posterior draws as the
code used for the paper, for every model. The simulation scripts with
their seeds, the saved simulation results and the scripts that write
every table, figure and number in the paper are archived at Zenodo,
[doi:10.5281/zenodo.24430845](https://doi.org/10.5281/zenodo.24430845)
(all versions). Version 0.4.0 adds the models that the paper compares
with the clustering model (estimated clustering probability,
Dirichlet-process mixtures, EXNEX and MEM); every call that version
0.3.0 accepts gives exactly the same output as before. The clustering
sampler picks a patient at random N times per iteration: a home proposes
to join another home with all its guests (cluster move) or to split off
part of its cluster, and a guest proposes to return home or switch host.
`sampler = "lone-home"` gives the sampler of versions 0.1.x.

## Citation

Al-Mamun, M. A. and Chapple, A. G. (2026). Local versus global borrowing
of patient-specific treatment effects in series of N-of-1 trials: a
Bayesian home–host clustering model. arXiv:2612.09767.
<https://arxiv.org/abs/2612.09767>

Software: Al-Mamun, M. A. and Chapple, A. G. (2026). BayesClustNof1:
Bayesian Clustering and Hierarchical Models for Series of N-of-1 Trials.
R package version 0.4.0. <https://doi.org/10.5281/zenodo.24429339> (all
versions).

See `citation("BayesClustNof1")`.

## License

MIT
