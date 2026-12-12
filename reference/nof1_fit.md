# Fit any model of the package to a series of N-of-1 trials

A single interface to all models of the paper. The data are given as a
data frame; the function calls
[`clustering_sampler`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/clustering_sampler.md),
[`hierarchical_sampler`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/hierarchical_sampler.md),
[`dp_sampler`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/dp_sampler.md),
[`exnex_sampler`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/exnex_sampler.md)
or
[`mem_fit`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/mem_fit.md)
and returns their output, with the model and its settings in `$model`.
The defaults are the recommendations of the paper: AR(1) errors within
treatment periods, 20,000 iterations and, for the clustering model, the
clustering probabilities estimated with \\Beta(1, 1)\\ priors.

## Usage

``` r
nof1_fit(
  data,
  model = c("clustering", "hierarchical", "dp", "exnex", "mem", "no_pooling",
    "complete_pooling"),
  clust_prob = "estimate",
  kappa = "gamma",
  iter = 20000,
  ar1 = TRUE,
  seed = NULL,
  columns = c(ID = "ID", Y = "Y", A = "A", t = "t", B = "B", P = "P"),
  ...
)
```

## Arguments

- data:

  A data frame with one row per observation, sorted by patient and time,
  with the columns named in `columns`.

- model:

  The model; see Details.

- clust_prob:

  For `model = "clustering"`: `"estimate"` (default) or a fixed
  clustering probability between 0 and 1 (inclusive).

- kappa:

  For `model = "dp"`: `"gamma"` (default), `"calibrated"` or a fixed
  positive concentration.

- iter:

  Total number of MCMC iterations; the first half is burn-in.

- ar1:

  Logical; AR(1) errors within treatment periods (default `TRUE`).

- seed:

  If not `NULL`, the random seed set before fitting.

- columns:

  Names of the columns of `data` holding the patient identifier (`ID`),
  outcome (`Y`), treatment (`A`), day within the period (`t`), block
  (`B`) and period within the block (`P`).

- ...:

  Further arguments passed to the function that fits the model.

## Value

The output of the function that fits the model (see its help page), of
class `"nof1_fit"`, with `$model` added. Use
[`patient_effects`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/patient_effects.md)
for the patient-specific treatment effects.

## Details

|  |  |
|----|----|
| `model` | model fitted |
| `"clustering"` | home-host clustering model; `clust_prob = "estimate"` (default) estimates \\p_c\\, a number fixes it |
| `"hierarchical"` | hierarchical model (global borrowing) |
| `"dp"` | Dirichlet-process mixture; `kappa = "gamma"` (default) gives \\\kappa \sim Gamma(1, 1)\\, `"calibrated"` the concentration with the prior mean number of clusters of the clustering model with \\p_c = 0.3\\ (or `clust_prob`, if a number), and a number fixes it |
| `"exnex"` | exchangeability-nonexchangeability model |
| `"mem"` | two-stage multisource exchangeability model (no MCMC) |
| `"no_pooling"` | hierarchical model with the between-patient variances fixed at 25 (reference with essentially no pooling) |
| `"complete_pooling"` | clustering model with \\p_c = 1\\: one baseline and one treatment effect for all patients |

## Examples

``` r
fit <- nof1_fit(nof1_example, model = "clustering", iter = 2000, seed = 1)
fit
#> BayesClustNof1 fit: model = clustering 
#>   iter = 2000
#>   ar1 = TRUE
#>   seed = 1
#>   clust_prob = estimated, Beta prior
#> Patient-specific treatment effects (posterior mean, 95% interval):
#>  ID   mean  lower upper Pr_positive Pr_negative
#>   1  0.074 -0.340 0.531       0.620       0.380
#>   2  0.269 -0.210 1.222       0.815       0.185
#>   3  1.514  0.940 2.103       1.000       0.000
#>   4  0.030 -0.392 0.475       0.550       0.450
#>   5 -0.009 -0.439 0.453       0.474       0.526
#>   6 -0.009 -0.453 0.413       0.483       0.517
#>   7  1.507  0.812 2.105       1.000       0.000
#>   8  0.051 -0.363 0.469       0.591       0.409
#>   9  0.108 -0.340 0.658       0.668       0.332
#>  10  0.017 -0.396 0.426       0.529       0.471
patient_effects(fit)
#>    ID         mean      lower     upper Pr_positive Pr_negative
#> 1   1  0.073830913 -0.3401703 0.5312097       0.620       0.380
#> 2   2  0.268936741 -0.2103881 1.2221858       0.815       0.185
#> 3   3  1.514053598  0.9402196 2.1033989       1.000       0.000
#> 4   4  0.030306002 -0.3919061 0.4750812       0.550       0.450
#> 5   5 -0.009138581 -0.4390498 0.4534473       0.474       0.526
#> 6   6 -0.009260528 -0.4525595 0.4131069       0.483       0.517
#> 7   7  1.507119506  0.8115467 2.1051627       1.000       0.000
#> 8   8  0.051422372 -0.3627036 0.4686892       0.591       0.409
#> 9   9  0.107839448 -0.3399266 0.6577481       0.668       0.332
#> 10 10  0.016545630 -0.3963025 0.4263753       0.529       0.471
# \donttest{
# all models of the paper on the same data
models <- c("hierarchical", "clustering", "dp", "exnex", "mem")
fits <- lapply(models, function(m) nof1_fit(nof1_example, model = m, iter = 4000, seed = 1))
names(fits) <- models
sapply(fits, function(f) round(patient_effects(f)$mean, 2))
#>       hierarchical clustering   dp exnex   mem
#>  [1,]         0.16       0.08 0.02  0.04  0.06
#>  [2,]         0.34       0.30 0.12  0.13  0.07
#>  [3,]         1.31       1.49 1.56  1.70  1.61
#>  [4,]         0.03       0.03 0.01 -0.01  0.00
#>  [5,]         0.08      -0.03 0.00  0.02 -0.03
#>  [6,]        -0.10      -0.03 0.00 -0.08 -0.07
#>  [7,]         1.26       1.49 1.57  1.65  1.55
#>  [8,]         0.03       0.07 0.02  0.00  0.00
#>  [9,]         0.18       0.09 0.03  0.05  0.01
#> [10,]         0.12       0.04 0.01  0.00  0.04
# }
```
