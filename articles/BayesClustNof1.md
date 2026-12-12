# Getting started with BayesClustNof1

This vignette shows how to fit the models of the accompanying paper
(Al-Mamun and Chapple, 2026) to a series of N-of-1 trials, how to read
the output, and how to reproduce the analysis of the Raynaud data in the
paper. The package contains every model of the paper, and its samplers
are the code that produced the paper’s results: with the same seeds they
give identical posterior draws. The simulation scripts, their saved
results and the scripts that write every table and figure of the paper
are archived at Zenodo (<https://doi.org/10.5281/zenodo.24430845>, all
versions). The guide *Borrowing Strength Across a Series of N-of-1
Trials*, an article on the package website
(<https://abdullah-al-mamun-stat.github.io/BayesClustNof1/articles/nof1-borrowing-guide.html>),
explains the models, their priors and the sampler in more depth.

## The models

Let \\y\_{ik}\\ be the \\k\\th outcome of patient \\i = 1, \dots, N\\.
All models use \\ y\_{ik} = \mu_i + \beta_i A\_{ik} + \alpha t\_{ik} +
\mathbf{B}\_{ik}^\top \boldsymbol\gamma + \delta P\_{ik} +
\varepsilon\_{ik}, \\ where \\A\_{ik}\\ indicates active treatment,
\\t\_{ik}\\ is the day within the treatment period, \\\mathbf{B}\_{ik}\\
holds block indicators and \\P\_{ik}\\ indicates the second period
within a block. The patient-specific treatment effect \\\beta_i\\ is the
parameter of interest. The time, block and period effects have
spike-and-slab priors, and the errors are either independent or AR(1)
within each treatment period. The models differ in the prior on the
\\\mu_i\\ and \\\beta_i\\:

- **Hierarchical model**
  ([`hierarchical_sampler()`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/hierarchical_sampler.md)):
  \\\beta_i \sim N(\tilde\beta, \sigma^2\_\beta)\\ with a half-Cauchy
  prior on \\\sigma\_\beta\\. Every patient borrows from the same
  population distribution.
- **Home–host clustering model**
  ([`clustering_sampler()`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/clustering_sampler.md)):
  each patient is either a *home* with its own value \\b_i \sim N(m,
  \tau^2)\\, or a *guest* that takes the value of a home. The prior on
  the indicators is \\p(\boldsymbol\zeta) \propto r^{N-K}\\ with \\r =
  p_c/(1-p_c)\\, where \\K\\ is the number of homes (clusters) and
  \\p_c\\ is the clustering probability. Patients borrow exactly within
  a cluster and partially across clusters. `clust_prob = 0` gives the
  hierarchical model (every patient is its own home) and
  `clust_prob = 1` complete pooling (all patients in one cluster,
  sharing one baseline and one treatment effect). In each iteration the
  sampler picks a patient \\N\\ times: a home proposes to join another
  home with all its guests or to split off part of its cluster, and a
  guest proposes to return home or to switch host.
- **Clustering model with estimated \\p_c\\**
  (`clustering_sampler(..., estimate_pc = TRUE)`): the clustering
  probabilities of the baselines and of the treatment effects each get a
  Beta prior (default Beta(1, 1)) and are learned from the data. The
  paper recommends this as the default.
- **No-pooling reference**: the hierarchical model with the
  between-patient variances fixed at 25
  (`hierarchical_sampler(..., sigma_sq_mu = 25, sigma_sq_beta = 25)`),
  so that each \\\beta_i\\ is estimated almost entirely from the
  patient’s own data.
- **Other forms of local borrowing**, used in the paper for comparison:
  Dirichlet-process mixtures with the same base distribution
  ([`dp_sampler()`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/dp_sampler.md);
  concentration \\\kappa \sim\\ Gamma(1, 1), or fixed, for example at
  the value from
  [`calibrate_dp_kappa()`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/calibrate_dp_kappa.md)
  that gives the same prior mean number of clusters as the clustering
  model with \\p_c = 0.3\\), the exchangeability–nonexchangeability
  model
  ([`exnex_sampler()`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/exnex_sampler.md))
  and the two-stage multisource exchangeability model
  ([`mem_fit()`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/mem_fit.md)).

[`nof1_fit()`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/nof1_fit.md)
fits any of these models from a data frame, with the settings
recommended in the paper as defaults (AR(1) errors, 20,000 iterations,
\\p_c\\ estimated), and
[`patient_effects()`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/patient_effects.md)
returns the patient-specific effects of any fit.

## Data format

``` r

library(BayesClustNof1)
head(nof1_example)
#>   ID        Y A t B P beta_true
#> 1  1 -12.9181 1 0 1 1         0
#> 2  1 -12.2363 1 1 1 1         0
#> 3  1 -13.5164 1 2 1 1         0
#> 4  1 -13.3212 1 3 1 1         0
#> 5  1 -12.0429 1 4 1 1         0
#> 6  1 -13.6661 1 5 1 1         0
```

Each sampler takes the columns as separate vectors:

| Argument | Meaning |
|----|----|
| `ID` | patient identifier |
| `Y` | outcome |
| `A` | treatment (the lowest value is the control condition) |
| `t` | day within the treatment period |
| `B` | block (the lowest value is the reference block) |
| `P` | position of the period within its block (the lowest value is the reference) |

The data must be **sorted by patient and time**, because the AR(1)
errors restart at the start of every treatment period and are evaluated
in that order. `nof1_example` has 10 patients, 5 blocks and 6 days per
period. Patients 3 and 7 respond to treatment (true effect 1.5); the
others do not.

## Fitting the models

`iter` is the total number of iterations; the first half is discarded as
burn-in. The paper uses 20,000 iterations and `ar1 = TRUE`.

``` r

d <- nof1_example
set.seed(1)
fit_c <- clustering_sampler(iter = 20000, ID = d$ID, Y = d$Y, A = d$A, t = d$t,
                            B = d$B, P = d$P, clust_prob = 0.3, ar1 = TRUE)
set.seed(1)
fit_h <- hierarchical_sampler(iter = 20000, ID = d$ID, Y = d$Y, A = d$A, t = d$t,
                              B = d$B, P = d$P, ar1 = TRUE)
```

## Patient-specific treatment effects

`subject_summary` gives the posterior mean and 95% credible interval of
each \\\mu_i\\ and \\\beta_i\\. The posterior draws after burn-in are in
`posterior_samples`; from them we compute the posterior probability of
benefit, \\P(\beta_i \> 0 \mid y)\\.

``` r

p_benefit <- function(fit) colMeans(fit$posterior_samples$beta > 0)
truth <- tapply(d$beta_true, d$ID, unique)
data.frame(ID = fit_c$subject_summary$ID, true = truth,
           clustering = round(fit_c$subject_summary$beta, 2),
           clustering_95CI = fit_c$subject_summary$beta_95CI,
           P_benefit_clust = round(p_benefit(fit_c), 3),
           hierarchical = round(fit_h$subject_summary$beta, 2),
           P_benefit_hier = round(p_benefit(fit_h), 3))
#>    ID true clustering clustering_95CI P_benefit_clust hierarchical
#> 1   1  0.0       0.08 (-0.376, 0.572)           0.617         0.16
#> 2   2  0.0       0.33 (-0.213, 1.133)           0.856         0.33
#> 3   3  1.5       1.48  (0.871, 2.037)           1.000         1.31
#> 4   4  0.0       0.01 (-0.512, 0.552)           0.519         0.02
#> 5   5  0.0      -0.05 (-0.553, 0.432)           0.423         0.09
#> 6   6  0.0      -0.04 (-0.523, 0.429)           0.436        -0.11
#> 7   7  1.5       1.48  (0.814, 2.069)           1.000         1.27
#> 8   8  0.0       0.06 (-0.402, 0.556)           0.591         0.03
#> 9   9  0.0       0.11 (-0.411, 0.748)           0.640         0.17
#> 10 10  0.0       0.01  (-0.464, 0.49)           0.510         0.10
#>    P_benefit_hier
#> 1           0.677
#> 2           0.835
#> 3           1.000
#> 4           0.528
#> 5           0.604
#> 6           0.387
#> 7           0.999
#> 8           0.543
#> 9           0.699
#> 10          0.621
```

In the paper a patient is called a responder when \\P(\beta_i \> 0 \mid
y) \> 0.95\\:

``` r

which(p_benefit(fit_c) > 0.95)
#> [1] 3 7
which(p_benefit(fit_h) > 0.95)
#> [1] 3 7
```

A forest plot of the two fits:

``` r

ci <- function(fit) apply(fit$posterior_samples$beta, 2, quantile, c(0.025, 0.975))
N <- length(truth); yy <- seq_len(N)
plot(NA, xlim = range(ci(fit_c), ci(fit_h)), ylim = c(0.5, N + 0.5), yaxt = "n",
     xlab = expression(beta[i]), ylab = "Patient")
axis(2, at = yy, labels = names(truth), las = 1); abline(v = 0, lty = 2, col = "grey50")
segments(ci(fit_c)[1, ], yy + 0.15, ci(fit_c)[2, ], yy + 0.15, col = "#1b6ca8", lwd = 2)
points(fit_c$subject_summary$beta, yy + 0.15, pch = 19, col = "#1b6ca8")
segments(ci(fit_h)[1, ], yy - 0.15, ci(fit_h)[2, ], yy - 0.15, col = "#c0392b", lwd = 2)
points(fit_h$subject_summary$beta, yy - 0.15, pch = 17, col = "#c0392b")
points(truth, yy, pch = 4, cex = 1.2)
legend("bottomright", c("Clustering", "Hierarchical", "True effect"), pch = c(19, 17, 4),
       col = c("#1b6ca8", "#c0392b", "black"), bty = "n")
```

![](BayesClustNof1_files/figure-html/forest-1.png)

## Other parameters

``` r

fit_c$other_summary      # error variance, base mean and SD, rho
#>          parameter       mean   lower_95   upper_95
#> 1 sigma_sq_epsilon  1.0189976  0.9080201  1.1480134
#> 2             m_mu  3.0660726 -7.7640414 13.5617208
#> 3           tau_mu 12.1663180  6.7801754 23.4058790
#> 4           m_beta  0.4038310 -0.5824096  1.4718690
#> 5         tau_beta  0.9196148  0.3853012  2.1436140
#> 6              rho  0.3917338  0.3060600  0.4731757
fit_c$alpha_summary      # time effect and its inclusion probability
#>          parameter      mean  lower_95  upper_95 RaoBlackwell_Pr
#> 1            alpha 0.1642064 0.1049113 0.2222476              NA
#> 2 Pr(zeta_alpha=1) 0.9997000        NA        NA       0.9998156
fit_c$gamma_summary      # block effects
#>   parameter         mean   lower_95  upper_95 Pr_included RaoBlackwell_Pr
#> 1   gamma_2 -0.322077881 -0.8867124 0.0000000      0.5760      0.57816922
#> 2   gamma_3 -0.007488109 -0.2146129 0.0000000      0.0553      0.05444667
#> 3   gamma_4  0.336012020  0.0000000 0.8566260      0.6083      0.60926422
#> 4   gamma_5  0.519810941  0.0000000 0.9965825      0.8114      0.80804109
fit_c$delta_summary      # period effect
#>          parameter       mean lower_95  upper_95 RaoBlackwell_Pr
#> 1            delta 0.07100495        0 0.4575271              NA
#> 2 Pr(zeta_delta=1) 0.23340000       NA        NA       0.2298401
```

`RaoBlackwell_Pr` is the posterior inclusion probability of each
nuisance effect, averaged over the conditional probabilities (lower
Monte Carlo error than the proportion of draws).

## Clusters and similarity between patients

`coclustering_beta[i, j]` is the posterior probability that patients
\\i\\ and \\j\\ share the same treatment effect.

``` r

S <- fit_c$coclustering_beta
image(1:N, 1:N, S[, N:1], zlim = c(0, 1), axes = FALSE, xlab = "Patient", ylab = "Patient",
      col = hcl.colors(20, "Blues 3", rev = TRUE))
axis(1, 1:N); axis(2, 1:N, labels = N:1, las = 1)
```

![](BayesClustNof1_files/figure-html/cocluster-1.png)

``` r

round(S[c(3, 7), ], 2)
#>      [,1] [,2] [,3] [,4] [,5] [,6] [,7] [,8] [,9] [,10]
#> [1,]    0 0.04 1.00    0    0    0 0.77    0 0.01     0
#> [2,]    0 0.04 0.77    0    0    0 1.00    0 0.01     0
```

The posterior number of clusters, and a single partition that summarises
the posterior (minimising the expected variation of information):

``` r

fit_c$n_clusters_summary
#>   parameter   mean median
#> 1        mu 6.1424      6
#> 2      beta 5.0439      5
part <- estimate_partition(fit_c$posterior_samples$zeta_beta, loss = "VI")
part
#> $labels
#>  [1] 1 2 3 4 5 6 3 7 1 8
#> 
#> $groups
#> $groups[[1]]
#> [1] 1 9
#> 
#> $groups[[2]]
#> [1] 2
#> 
#> $groups[[3]]
#> [1] 3 7
#> 
#> $groups[[4]]
#> [1] 4
#> 
#> $groups[[5]]
#> [1] 5
#> 
#> $groups[[6]]
#> [1] 6
#> 
#> $groups[[7]]
#> [1] 8
#> 
#> $groups[[8]]
#> [1] 10
#> 
#> 
#> $expected_loss
#> [1] 0.7934387
#> 
#> $loss
#> [1] "VI"
```

## Choosing the clustering probability

\\p_c\\ sets the prior number of clusters, which
[`prior_n_clusters()`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/prior_n_clusters.md)
computes. For \\N = 10\\ the prior mean of \\K\\ is 6.9, 5.3, 4.5 and
3.0 for \\p_c = 0.1, 0.3, 0.5, 0.9\\:

``` r

sapply(c(0.1, 0.3, 0.5, 0.9), function(pc) round(prior_n_clusters(10, clust_prob = pc)$mean, 2))
#> [1] 6.91 5.35 4.53 3.02
```

The paper recommends estimating \\p_c\\, separately for the baselines
and the treatment effects, each with a Beta(1, 1) prior:

``` r

set.seed(1)
fit_pc <- clustering_sampler(iter = 20000, ID = d$ID, Y = d$Y, A = d$A, t = d$t,
                             B = d$B, P = d$P, ar1 = TRUE, estimate_pc = TRUE)
fit_pc$other_summary[fit_pc$other_summary$parameter %in% c("pc_mu", "pc_beta"), ]
#>   parameter      mean   lower_95  upper_95
#> 7     pc_mu 0.2589138 0.04231834 0.6223346
#> 8   pc_beta 0.5836560 0.07370809 0.9787692
```

With a fixed \\p_c\\, it is good practice to refit the model with
several values:

``` r

sens <- sapply(c(0.1, 0.3, 0.5, 0.9), function(pc) {
  set.seed(1)
  f <- clustering_sampler(20000, d$ID, d$Y, d$A, d$t, d$B, d$P, clust_prob = pc, ar1 = TRUE)
  c(p_c = pc, RMSE = sqrt(mean((f$subject_summary$beta - truth)^2)),
    mean_K = f$n_clusters_summary$mean[2])
})
round(t(sens), 3)
#>      p_c  RMSE mean_K
#> [1,] 0.1 0.136  6.580
#> [2,] 0.3 0.115  5.044
#> [3,] 0.5 0.106  4.305
#> [4,] 0.9 0.072  3.076
```

(The RMSE uses the known true effects, so it is only available for
simulated data.)

## Checking convergence

Run several chains from different seeds and compare them, for example
with the potential scale reduction factor of each \\\beta_i\\:

``` r

chains <- lapply(1:3, function(s) {
  set.seed(100 + s)
  clustering_sampler(20000, d$ID, d$Y, d$A, d$t, d$B, d$P, clust_prob = 0.3, ar1 = TRUE)$posterior_samples$beta
})
rhat <- function(x) {                           # x: draws x chains
  n <- nrow(x); B <- n * var(colMeans(x)); W <- mean(apply(x, 2, var))
  sqrt(((n - 1) / n * W + B / n) / W)
}
round(sapply(1:N, function(i) rhat(sapply(chains, function(ch) ch[, i]))), 3)
#>  [1] 1 1 1 1 1 1 1 1 1 1
plot(chains[[1]][, 3], type = "l", col = "grey40", xlab = "Iteration after burn-in",
     ylab = expression(beta[3]))
```

![](BayesClustNof1_files/figure-html/convergence-1.png)

## Other forms of local borrowing

[`nof1_fit()`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/nof1_fit.md)
fits every model of the paper to the same data. Here the true effects
are known, so the accuracy of the posterior means can be compared (for
this one simulated dataset; the paper compares the models over 80,000
datasets):

``` r

models <- c("hierarchical", "clustering", "dp", "exnex", "mem", "no_pooling")
fits <- lapply(models, function(m) nof1_fit(d, model = m, seed = 1))
names(fits) <- models
data.frame(model = models,
           RMSE = sapply(fits, function(f) round(sqrt(mean((patient_effects(f)$mean - truth)^2)), 3)),
           responders = sapply(fits, function(f) paste(which(patient_effects(f)$Pr_positive > 0.95), collapse = ", ")),
           row.names = NULL)
#>          model  RMSE responders
#> 1 hierarchical 0.169       3, 7
#> 2   clustering 0.094       3, 7
#> 3           dp 0.059       3, 7
#> 4        exnex 0.094       3, 7
#> 5          mem 0.056       3, 7
#> 6   no_pooling 0.191       3, 7
```

The Dirichlet-process mixture can also be calibrated to the prior mean
number of clusters of the clustering model (`kappa = "calibrated"`), and
the clustering model can be fitted with a fixed \\p_c\\
(`clust_prob = 0.3`):

``` r

calibrate_dp_kappa(N = 10, clust_prob = 0.3)
#> [1] 3.927307
fit_dpcal <- nof1_fit(d, model = "dp", kappa = "calibrated", seed = 1)
fit_dpcal$n_clusters_summary
#>   parameter   mean median
#> 1        mu 6.3242      6
#> 2      beta 4.5895      5
```

For EXNEX, `exchangeability_summary` gives the posterior probability
that each patient is exchangeable, and for MEM, `sources` lists the
patients kept as supplementary sources for each patient:

``` r

fits$exnex$exchangeability_summary
#>    ID Pr_EX_mu Pr_EX_beta
#> 1   1   0.8301     0.9094
#> 2   2   0.0956     0.8789
#> 3   3   0.0848     0.0753
#> 4   4   0.0991     0.9048
#> 5   5   0.0969     0.9040
#> 6   6   0.0824     0.8708
#> 7   7   0.1002     0.0814
#> 8   8   0.8247     0.9153
#> 9   9   0.0742     0.9014
#> 10 10   0.8290     0.9132
fits$mem$sources[["3"]]
#>   source Pr_exchangeable
#> 1      1     0.027072871
#> 2      2     0.029951897
#> 3      4     0.010671846
#> 4      5     0.006660910
#> 5      6     0.002776486
#> 6      7     0.416721537
#> 7      8     0.010467338
#> 8      9     0.011508862
#> 9     10     0.021078450
```

## Further options

- `ar1 = FALSE` assumes independent errors.
- `hierarchical_sampler(..., sigma_sq_mu = 25, sigma_sq_beta = 25)`
  gives the no-pooling reference used in the paper.
- `clustering_sampler(..., estimate_pc = TRUE, pc_prior = c(a, b))` sets
  the Beta prior of the estimated clustering probabilities.
- `dp_sampler(..., kappa_prior = c(a, b))` sets the Gamma prior of the
  concentration; `exnex_sampler(..., pi_ex = 0.5)` the prior probability
  of exchangeability; `mem_fit(..., max_sources = 10, prior_ex = 0.5)`
  the number of sources kept and their prior probability of
  exchangeability.
- `A_beta`, `A_tau_beta` (and `A_mu`, `A_tau_mu`) set the half-Cauchy
  scales, in the units of the outcome; the defaults are 1 for the
  treatment effects and 5 for the patient means.
- `p_zeta_alpha`, `p_zeta_gamma`, `p_zeta_delta` and `sigma_sq_alpha`,
  `sigma_sq_gamma`, `sigma_sq_delta` set the spike-and-slab priors
  (defaults 0.1 and 1).
- `fit$raw` holds every draw, including the burn-in.

## Reproducing the Raynaud analysis in the paper

The paper reanalyses the series of N-of-1 trials of sildenafil for
Raynaud phenomenon (Roustit et al., 2018), comparing placebo with
sildenafil 40 mg in 38 patients (1,537 daily observations). These data
are included as `raynaud` (see
[`?raynaud`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/raynaud.md)
for how they were derived from the public data). Lower scores mean fewer
symptoms, so \\\beta_i \< 0\\ favors sildenafil.

The paper fits the hierarchical model, the clustering model with \\p_c =
0.3\\ and the no-pooling reference, each with independent and with AR(1)
errors, using 20,000 iterations and seed 123. The following code refits
all six models (about a minute) and rebuilds the table of the
application in the paper; the posterior draws are identical to those
reported.

``` r

r <- raynaud
fit_raynaud <- function(model, ar1) {
  set.seed(123)
  switch(model,
    hier   = hierarchical_sampler(20000, r$ID, r$Y, r$A, r$t, r$B, r$P, ar1 = ar1),
    clust  = clustering_sampler(20000, r$ID, r$Y, r$A, r$t, r$B, r$P, clust_prob = 0.3, ar1 = ar1),
    nopool = hierarchical_sampler(20000, r$ID, r$Y, r$A, r$t, r$B, r$P,
                                  sigma_sq_mu = 25, sigma_sq_beta = 25, ar1 = ar1))
}
ray <- list()
for (ar1 in c(FALSE, TRUE)) for (m in c("hier", "clust", "nopool"))
  ray[[paste0(m, if (ar1) "_AR1" else "")]] <- fit_raynaud(m, ar1)
```

``` r

ids <- ray$hier$subject_summary$ID
f2 <- function(x) sub("^-(0\\.0+)$", "\\1", sprintf("%.2f", x))     # print -0.00 as 0.00
est <- function(x) sprintf("%s (%s, %s)", f2(mean(x)), f2(quantile(x, 0.025)), f2(quantile(x, 0.975)))
width <- function(f) mean(apply(f$posterior_samples$beta, 2, function(x) diff(quantile(x, c(0.025, 0.975)))))
n95 <- function(f) sum(apply(f$posterior_samples$beta, 2, function(x) {
  q <- quantile(x, c(0.025, 0.975)); q[1] > 0 | q[2] < 0 }))
K <- function(f) if (is.null(f$posterior_samples$zeta_beta)) "--" else
  sprintf("%.1f", mean(apply(f$posterior_samples$zeta_beta, 1, function(z) length(unique(z)))))
tab <- do.call(rbind, lapply(names(ray), function(nm) {
  f <- ray[[nm]]; B <- f$posterior_samples$beta
  data.frame(errors = if (grepl("AR1", nm)) "AR(1)" else "independent",
             model = c(hier = "Hierarchical", clust = "Clustering (p_c = 0.3)",
                       nopool = "No pooling")[sub("_AR1", "", nm)],
             beta_bar = est(f$beta_bar),
             beta_31 = est(B[, ids == 31]), beta_32 = est(B[, ids == 32]),
             width = f2(width(f)), n95 = n95(f),
             rho = if (grepl("AR1", nm)) f2(mean(f$posterior_samples$rho)) else "--",
             K_beta = K(f))
}))
knitr::kable(tab, row.names = FALSE)
```

| errors | model | beta_bar | beta_31 | beta_32 | width | n95 | rho | K_beta |
|:---|:---|:---|:---|:---|:---|---:|:---|:---|
| independent | Hierarchical | -0.08 (-0.30, 0.08) | -0.16 (-0.60, 0.13) | 0.00 (-0.31, 0.47) | 0.64 | 0 | – | – |
| independent | Clustering (p_c = 0.3) | -0.08 (-0.23, 0.06) | -0.14 (-0.54, 0.13) | -0.01 (-0.30, 0.43) | 0.63 | 0 | – | 15.4 |
| independent | No pooling | -0.09 (-0.24, 0.07) | -1.50 (-2.64, -0.36) | 1.13 (-0.04, 2.31) | 1.95 | 1 | – | – |
| AR(1) | Hierarchical | -0.09 (-0.32, 0.11) | -0.13 (-0.51, 0.19) | -0.03 (-0.34, 0.39) | 0.65 | 0 | 0.22 | – |
| AR(1) | Clustering (p_c = 0.3) | -0.08 (-0.27, 0.12) | -0.11 (-0.47, 0.17) | -0.05 (-0.34, 0.31) | 0.63 | 0 | 0.22 | 15.4 |
| AR(1) | No pooling | -0.09 (-0.28, 0.10) | -1.51 (-2.89, -0.10) | 1.30 (-0.09, 2.71) | 2.38 | 1 | 0.23 | – |

Here \\\bar\beta\\ is the average of the 38 patient effects,
\\\beta\_{31}\\ and \\\beta\_{32}\\ are the patients with the most
negative and most positive separate estimates, width is the mean width
of the 95% intervals of the \\\beta_i\\, \\n\_{95}\\ is the number of
patients whose 95% interval excludes zero, and \\K\_\beta\\ is the
posterior mean number of clusters.

The posterior probability that each patient benefits, \\P(\beta_i \< 0
\mid y)\\, in the models with AR(1) errors:

``` r

p_sild <- function(f) colMeans(f$posterior_samples$beta < 0)
round(sapply(ray[c("hier_AR1", "clust_AR1", "nopool_AR1")], function(f) range(p_sild(f))), 2)
#>      hier_AR1 clust_AR1 nopool_AR1
#> [1,]     0.61      0.62       0.03
#> [2,]     0.79      0.76       0.98
```

The models that pool find little heterogeneity and no individual
responder; the no-pooling reference gives much wider intervals.

The paper also fits the other local-borrowing models to these data (Web
Table 10 of its Supplementary Materials). The following code refits them
with the same settings; the results are identical to those reported.

``` r

other <- list()
for (ar1 in c(FALSE, TRUE)) {
  tag <- if (ar1) "AR(1)" else "independent"
  other[[paste("Clustering, p_c estimated", tag, sep = "|")]] <-
    nof1_fit(r, model = "clustering", ar1 = ar1, seed = 123)
  other[[paste("DP, calibrated kappa", tag, sep = "|")]] <-
    nof1_fit(r, model = "dp", kappa = "calibrated", ar1 = ar1, seed = 123)
  other[[paste("DP, kappa ~ Gamma(1, 1)", tag, sep = "|")]] <-
    nof1_fit(r, model = "dp", ar1 = ar1, seed = 123)
  other[[paste("EXNEX", tag, sep = "|")]] <- nof1_fit(r, model = "exnex", ar1 = ar1, seed = 123)
  other[[paste("MEM (10 sources)", tag, sep = "|")]] <- nof1_fit(r, model = "mem", ar1 = ar1)
}
tab2 <- do.call(rbind, lapply(names(other), function(nm) {
  f <- other[[nm]]; pe <- patient_effects(f)
  bb <- if (is.null(f$beta_bar)) NULL else f$beta_bar
  data.frame(errors = sub(".*\\|", "", nm), model = sub("\\|.*", "", nm),
             beta_bar = if (is.null(bb)) f2(mean(pe$mean)) else est(bb),
             width = f2(mean(pe$upper - pe$lower)), n95 = sum(pe$lower > 0 | pe$upper < 0),
             max_P_benefit = f2(max(pe$Pr_negative)), max_P_harm = f2(max(pe$Pr_positive)),
             K_beta = if (is.null(f$n_clusters_summary)) "--" else sprintf("%.1f", f$n_clusters_summary$mean[2]))
}))
knitr::kable(tab2, row.names = FALSE)
```

| errors | model | beta_bar | width | n95 | max_P_benefit | max_P_harm | K_beta |
|:---|:---|:---|:---|---:|:---|:---|:---|
| independent | Clustering, p_c estimated | -0.08 (-0.23, 0.07) | 0.62 | 0 | 0.86 | 0.40 | 13.0 |
| independent | DP, calibrated kappa | -0.07 (-0.23, 0.08) | 0.64 | 0 | 0.82 | 0.43 | 15.3 |
| independent | DP, kappa ~ Gamma(1, 1) | -0.07 (-0.22, 0.08) | 0.45 | 0 | 0.84 | 0.26 | 2.4 |
| independent | EXNEX | -0.09 (-0.24, 0.08) | 1.11 | 1 | 0.98 | 0.83 | – |
| independent | MEM (10 sources) | -0.08 | 0.90 | 15 | 1.00 | 1.00 | – |
| AR(1) | Clustering, p_c estimated | -0.07 (-0.25, 0.11) | 0.64 | 0 | 0.76 | 0.40 | 14.5 |
| AR(1) | DP, calibrated kappa | -0.08 (-0.26, 0.11) | 0.68 | 0 | 0.79 | 0.40 | 15.3 |
| AR(1) | DP, kappa ~ Gamma(1, 1) | -0.08 (-0.26, 0.11) | 0.48 | 0 | 0.79 | 0.27 | 2.5 |
| AR(1) | EXNEX | -0.08 (-0.28, 0.10) | 1.29 | 0 | 0.91 | 0.78 | – |
| AR(1) | MEM (10 sources) | -0.07 | 1.04 | 6 | 0.99 | 0.99 | – |

Here `max_P_benefit` is the largest posterior probability over patients
that \\\beta_i \< 0\\, and `max_P_harm` the largest that \\\beta_i \>
0\\. With 38 patients, MEM keeps for each patient the 10 patients whose
estimates are most similar to its own, so an estimate that is extreme by
chance is pooled with other extreme estimates; it is the only model here
whose intervals exclude zero for some patients.

## References

Al-Mamun MA, Chapple AG (2026). Local versus global borrowing of
patient-specific treatment effects in series of N-of-1 trials: a
Bayesian home-host clustering model. arXiv:2612.09767.
<https://arxiv.org/abs/2612.09767>

Brown R, Fan Y, Das K, Wolfson J (2021). Iterated multisource
exchangeability models for individualized inference with an application
to mobile sensor data. *Biometrics*, 77, 401–412.

Escobar MD, West M (1995). Bayesian density estimation and inference
using mixtures. *Journal of the American Statistical Association*, 90,
577–588.

Kaizer AM, Koopmeiners JS, Hobbs BP (2018). Bayesian hierarchical
modeling based on multisource exchangeability. *Biostatistics*, 19,
169–184.

Neal RM (2000). Markov chain sampling methods for Dirichlet process
mixture models. *Journal of Computational and Graphical Statistics*, 9,
249–265.

Neuenschwander B, Wandel S, Roychoudhury S, Bailey S (2016). Robust
exchangeability designs for early phase clinical trials with multiple
strata. *Pharmaceutical Statistics*, 15, 123–134.

Roustit M, Giai J, Gaget O, et al. (2018). On-demand sildenafil as a
treatment for Raynaud phenomenon: a series of n-of-1 trials. *Annals of
Internal Medicine*, 169, 694–703.
