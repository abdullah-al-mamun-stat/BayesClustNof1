# Borrowing Strength Across a Series of N-of-1 Trials

A PDF version of this guide is in the package’s GitHub repository:
[nof1_borrowing_guide.pdf](https://github.com/abdullah-al-mamun-stat/BayesClustNof1/blob/main/guide/nof1_borrowing_guide.pdf).

> **The story in brief**
>
> - A series of N-of-1 trials gives every patient a short run of
>   repeated outcomes under both treatments. Each patient’s own data
>   estimate that patient’s effect with a large error; analysing the
>   series jointly lets each estimate borrow strength from the others.
>   How much to borrow, and from whom, is what this guide is about.
>
> - The hierarchical model borrows *globally*: every effect is shrunk
>   toward one population mean, by an amount set by one between-patient
>   standard deviation. When most patients are alike and a few respond
>   differently, that one number cannot describe both groups, and the
>   responders are pulled toward the majority.
>
> - The home–host clustering model borrows *locally*: each patient
>   either keeps its own value (a home) or copies the value of another
>   patient (a guest). Patients with similar effects share one value,
>   and the home values are themselves shrunk toward a common mean. A
>   single clustering probability \\p_c\\ runs from the hierarchical
>   model (\\p_c=0\\) to complete pooling (\\p_c=1\\), and the prior it
>   induces on partitions has a closed form, so \\p_c\\ can be learned
>   from the data.
>
> - `BayesClustNof1` fits these models and the main alternatives
>   (Dirichlet-process mixtures, EXNEX and a multisource exchangeability
>   model) through one function,
>   [`nof1_fit()`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/nof1_fit.md),
>   with the recommendations of the paper as defaults: AR(1) errors
>   within treatment periods, 20,000 iterations and \\p_c\\ estimated.
>   Report each patient’s effect with its interval, and read the base
>   standard deviation and the similarity matrix before interpreting any
>   partition.

## 1 Many small trials, one question per patient

In an N-of-1 trial a single patient receives two treatments, an active
one and a control, in repeated periods, usually arranged in blocks with
the order randomized within each block, and the outcome is measured many
times in each period. The trial answers a question about one person:
does *this* patient do better on the active treatment? Guyatt et
al. (1986) introduced the design to medicine, and Lillie et al. (2011)
and Kravitz and Duan (2014) describe how such trials are planned and
run.

When several patients complete N-of-1 trials under a common protocol,
the series can be analysed jointly to estimate both the average effect
and each patient’s own effect (Zucker et al., 1997; Zucker, Ruthazer and
Schmid, 2010; Schmid and Yang, 2022). Joint analysis matters because
each patient contributes only a few dozen observations, often
autocorrelated within a period, so that a patient’s effect estimated
from that patient’s data alone is imprecise. Treating every patient as
the same removes the imprecision but answers a different question.
Between these two extremes lies *borrowing*: each patient’s estimate is
pulled toward those of other patients, by an amount that depends on how
much the patients appear to differ.

This guide tells the story of borrowing for patient-specific treatment
effects. It sets out the outcome model shared by all models
(Section [2](#sec:outcome)); shows how the hierarchical model borrows
and why its borrowing is global (Section [3](#sec:global)); presents the
home–host clustering model, the prior it places on partitions and the
estimation of its clustering probability
(Sections [4](#sec:clust)–[5](#sec:pc)); explains how the models are
fitted (Section [6](#sec:mcmc)); reads the output on a simulated example
(Section [7](#sec:output)); describes the other forms of local borrowing
in the package (Section [8](#sec:other)); analyses a published series of
trials of sildenafil for Raynaud phenomenon (Section [9](#sec:raynaud));
and ends with advice on choosing a model and a recipe
(Sections [10](#sec:choose)–[11](#sec:recipe)). The methods and their
evaluation in simulations are in Al-Mamun and Chapple (2026). Every
result for the two data sets below was computed with `BayesClustNof1`
(version 0.4.0); the code of each fit is shown, and the scripts that
compute every number and draw every figure are in the `guide` folder of
the package’s GitHub repository.

Two data sets come with the package. `nof1_example` is a simulated
series of 10 patients with 5 blocks, each block holding one treatment
period and one control period in random order, and 6 daily outcomes per
period (600 observations); patients 3 and 7 have a true treatment effect
of 1.5 and the other eight have none, and the errors are autocorrelated
with \\\rho=0.4\\. `raynaud` holds the 1,537 daily Raynaud Condition
Scores of 38 patients from the trials of Roustit et al. (2018),
restricted to the placebo and sildenafil 40 mg weeks.

## 2 The outcome model

Let \\y\_{ik}\\ be the \\k\\th outcome of patient \\i=1,\dots,N\\. Every
model in the package uses

\\y\_{ik} = \mu_i + \beta_i A\_{ik} + \alpha\\ t\_{ik} +
\mathbf{B}\_{ik}^{\top}\boldsymbol\gamma + \delta P\_{ik} +
\varepsilon\_{ik}, \tag{1}\\

where \\A\_{ik}\in\\0,1\\\\ indicates the active treatment, \\t\_{ik}\\
is the day within the treatment period, \\\mathbf{B}\_{ik}\\ holds
indicators of blocks \\2,\dots,B\\, and \\P\_{ik}\\ indicates the second
period of a block. The patient-specific treatment effects \\\beta_i\\
are the parameters of interest; \\\mu_i\\ is patient \\i\\’s mean under
control (in the first block and period, at \\t\_{ik}=0\\). The time
trend \\\alpha\\, the block effects \\\boldsymbol\gamma\\ and the period
effect \\\delta\\ describe the design and are shared by all patients.
Table [1](#tab:columns) shows how the terms map to the columns of a data
set.

**Table 1:** The columns that
[`nof1_fit()`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/nof1_fit.md)
expects (other names can be mapped with its `columns` argument). The
rows must be sorted by patient and time.

| Column | Term in (1) | Meaning |
|----|----|----|
| `ID` | \\i\\ | patient identifier; each patient’s rows contiguous |
| `Y` | \\y\_{ik}\\ | outcome |
| `A` | \\A\_{ik}\\ | treatment; the lower of its two values is the control |
| `t` | \\t\_{ik}\\ | day within the treatment period |
| `B` | \\\mathbf{B}\_{ik}\\ | block; the lowest value is the reference block |
| `P` | \\P\_{ik}\\ | position of the period within its block; the lowest value is the reference |

### 2.1 Nuisance effects that may be absent

Whether a trial has a time trend, block effects or a period effect is
not known in advance, and including a term that is absent costs
precision. Each of
\\\theta\in\\\alpha,\gamma_2,\dots,\gamma_B,\delta\\\\ therefore has a
spike-and-slab prior (George and McCulloch, 1993): \\\theta = 0 \\
\text{ if } \omega\_\theta = 0, \qquad \theta \mid \omega\_\theta = 1
\sim \mathcal{N}(0,\sigma^2\_\theta), \qquad \omega\_\theta \sim
\text{Bernoulli}(p\_\theta),\\ with \\p\_\theta = 0.1\\ and
\\\sigma^2\_\theta = 1\\ by default. Each effect is a priori probably
absent, and it enters the model only when the data ask for it. The
output reports each effect’s posterior mean and its posterior inclusion
probability \\P(\omega\_\theta = 1\mid \mathbf{y})\\, averaged over the
conditional probabilities of inclusion, which has a smaller Monte Carlo
error than the proportion of draws with \\\omega\_\theta=1\\.

### 2.2 Errors that remember yesterday

A patient who feels poorly today is likely to feel poorly tomorrow. The
errors are either independent,
\\\varepsilon\_{ik}\sim\mathcal{N}(0,\sigma^2)\\, or follow a stationary
first-order autoregressive process within each treatment period,
\\\varepsilon\_{ik} = \rho\\\varepsilon\_{i,k-1} + u\_{ik}, \qquad
u\_{ik}\sim\mathcal{N}(0,\sigma^2),\\ restarted at the start of every
period, where the first error of a period has the stationary variance
\\\sigma^2/(1-\rho^2)\\. The likelihood is evaluated exactly by the
transformation of Prais and Winsten (1954): within a period with
outcomes \\y_1,\dots,y_n\\, replace \\y_1\\ by \\\sqrt{1-\rho^2}\\y_1\\
and \\y_k\\ by \\y_k-\rho\\y\_{k-1}\\ for \\k\ge2\\, and transform every
column of the design in the same way. The transformed errors are
independent \\\mathcal{N}(0,\sigma^2)\\, so the likelihood is that of an
ordinary normal regression on the transformed variables, multiplied by
\\(1-\rho^2)^{1/2}\\ for each period. Every update of the model with
independent errors therefore applies unchanged to the transformed data,
and only \\\rho\\ needs a step of its own. The priors are
\\p(\sigma^2)\propto 1/\sigma^2\\ and
\\\rho\sim\mathrm{Uniform}(-1,1)\\.

Modelling the autocorrelation is the default (`ar1 = TRUE`). Positive
autocorrelation makes consecutive outcomes partly redundant, so a model
that ignores it treats the data as more informative than they are and
gives intervals that are too narrow; when there is no autocorrelation,
modelling it costs little (Al-Mamun and Chapple, 2026). In
`nof1_example`, where the true value is 0.4, the posterior mean of
\\\rho\\ is 0.39 to 0.41 in every model.

The models of the package differ only in the prior they place on the
patient means \\\mu_i\\ and the treatment effects \\\beta_i\\. The rest
of this guide is about that prior. It is described for
\\\boldsymbol\beta\\; the same prior, with its own parameters, is placed
on \\\boldsymbol\mu\\.

## 3 Global borrowing: the hierarchical model

### 3.1 Three ways to estimate a patient’s effect

There are two extreme ways to estimate the effects. *No pooling*
estimates each \\\beta_i\\ from patient \\i\\’s data alone; the
estimates are unbiased but noisy, and in `nof1_example` each patient’s
95% interval is about 1.6 units wide. *Complete pooling* gives all
patients the same effect; its single estimate is precise but wrong for
every patient who differs from the others.

*Partial pooling* lies between them. Suppose patient \\i\\’s data give a
separate estimate \\\hat\beta_i\\ with standard error \\s_i\\, and the
effects themselves vary around a population mean,
\\\beta_i\sim\mathcal{N}(\tilde\beta,\sigma^2\_\beta)\\. Given
\\\tilde\beta\\ and \\\sigma\_\beta\\, the posterior mean of \\\beta_i\\
is a weighted average of the patient’s own estimate and the population
mean,

\\E(\beta_i \mid \hat\beta_i, \tilde\beta, \sigma\_\beta) =
w_i\\\hat\beta_i + (1-w_i)\\\tilde\beta, \qquad w_i =
\frac{\sigma^2\_\beta}{\sigma^2\_\beta + s_i^2}, \tag{2}\\

with posterior variance \\w_i s_i^2\\, smaller than \\s_i^2\\. When the
effects barely differ (\\\sigma\_\beta \ll s_i\\), \\w_i\\ is near 0 and
every estimate is pulled to the mean; when they differ greatly
(\\\sigma\_\beta \gg s_i\\), \\w_i\\ is near 1 and each patient stands
alone. The amount of borrowing is learned from the data through
\\\sigma\_\beta\\.

### 3.2 The hierarchical model

The hierarchical model puts this idea into a full Bayesian model:

\\\begin{gathered}\mu_i\sim\mathcal{N}(\tilde\mu,\sigma^2\_\mu),\qquad
\beta_i\sim\mathcal{N}(\tilde\beta,\sigma^2\_\beta),\qquad
p(\tilde\mu)\propto p(\tilde\beta)\propto 1,\\
\sigma\_\mu\sim\mathrm{HC}(0,A\_\mu),\qquad
\sigma\_\beta\sim\mathrm{HC}(0,A\_\beta).\end{gathered} \tag{3}\\

The half-Cauchy prior \\\mathrm{HC}(0,A)\\ on a between-patient standard
deviation is weakly informative: it has its median at \\A\\ and a heavy
tail, so it neither forces the effects together nor keeps them apart
(Gelman, 2006; Polson and Scott, 2012). The defaults are \\A\_\mu=5\\
and \\A\_\beta=1\\, in the units of the outcome; for an outcome on a
very different scale, rescale the outcome or change `A_mu` and `A_beta`.
The model is fitted by `nof1_fit(data, model = "hierarchical")`.

### 3.3 Why global borrowing fails for rare responders

Model (3) borrows *globally*: every patient is pulled toward the same
mean, and one standard deviation decides how hard. In `nof1_example`,
eight patients have no effect and two have an effect of 1.5. The ten
true effects have mean 0.3 and standard deviation 0.6, and the
hierarchical model recovers exactly this picture: the posterior mean of
\\\tilde\beta\\ is 0.34 and the posterior median of \\\sigma\_\beta\\ is
0.65 (95% interval 0.26 to 1.26). The model then treats the ten effects
as draws from one normal distribution with these values. The two
responders, whose no-pooling estimates are 1.73 and 1.72, are pulled
down to 1.31 and 1.27, below their true effect, and the null patients
are pulled toward 0.34. With \\s_3=0.40\\ and \\\sigma\_\beta=0.65\\,
equation (2) gives patient 3 a weight of 0.73 on its own estimate, which
reproduces the shrinkage of the full model to within 0.04. The model did
what it was built to do; the error lies in the assumption that all
effects come from one normal distribution. A single \\\sigma\_\beta\\ is
inflated by the responders, so the similar patients are pooled too
little, yet it stays small enough to pull the responders toward the
majority. N-of-1 trials are often run precisely to find such patients
(Punja et al., 2016).

### 3.4 A reference with no pooling

Fixing \\\sigma^2\_\mu=\sigma^2\_\beta=25\\ in model (3) makes the
weight \\w_i\\ in (2) about \\0.99\\ for every patient of
`nof1_example`, so each \\\beta_i\\ is estimated almost entirely from
that patient’s data. The package fits this *no-pooling reference* with
`model = "no_pooling"`. It is useful for showing how much the other
models borrow, but it is not a fair competitor: a hierarchical
comparator should always estimate the between-patient variance (Al-Mamun
and Chapple, 2026).

## 4 Local borrowing: the home–host clustering model

### 4.1 Homes and guests

The clustering model lets patients with similar effects share one value.
Each patient has an indicator \\\zeta_i\in\\1,\dots,N\\\\. If
\\\zeta_i=i\\, patient \\i\\ is a *home* and has its own value,
\\\beta_i=b_i\\. If \\\zeta_i=j\neq i\\, patient \\i\\ is a *guest* of
home \\j\\ and copies its value, \\\beta_i=b_j\\. Only homes can host,
so a guest’s host is always a home (\\\zeta\_{\zeta_i}=\zeta_i\\). A
home and its guests form a cluster, and the number of homes, \\K\\, is
the number of clusters (Figure [1](#fig:homehost)a).

![Figure 1: The home–host clustering model. (a) A configuration of N=8
patients: homes (filled) have their own values b_h, drawn from the base
distribution \mathcal{N}(m,\tau^2); guests (open) copy the value of
their home. With K=4 homes and N-K=4 guests, the configuration has prior
weight r^{4}. (b) The four moves that the sampler proposes for one
patient, each shown as the state before and after. A cluster move of a
home without guests is undone by a return home, a cluster move of a home
with guests by a split, and a switch by a
switch.](figures/fig1_homehost.svg)

Figure 1: The home–host clustering model. (a) A configuration of \\N=8\\
patients: homes (filled) have their own values \\b_h\\, drawn from the
base distribution \\\mathcal{N}(m,\tau^2)\\; guests (open) copy the
value of their home. With \\K=4\\ homes and \\N-K=4\\ guests, the
configuration has prior weight \\r^{4}\\. (b) The four moves that the
sampler proposes for one patient, each shown as the state before and
after. A cluster move of a home without guests is undone by a return
home, a cluster move of a home with guests by a split, and a switch by a
switch.

### 4.2 The prior

The prior on the indicators and the home values is

\\\begin{gathered}p(\boldsymbol\zeta)\propto r^{\\N-K},\qquad
r=\frac{p_c}{1-p_c},\\ b_h\mid m,\tau
\overset{\text{iid}}{\sim}\mathcal{N}(m,\tau^2)\\ \\
(h:\zeta_h=h),\qquad p(m)\propto1,\qquad
\tau\sim\mathrm{HC}(0,A\_\tau),\end{gathered} \tag{4}\\

with \\A\_\tau=5\\ for \\\boldsymbol\mu\\ and \\1\\ for
\\\boldsymbol\beta\\ by default. Every guest multiplies the prior weight
of a configuration by \\r\\ relative to staying home. Compare a patient
that is a home without guests with the same patient as a guest of a
given home: the second configuration has one guest more and one home
fewer, so its weight is \\r\\ times the first, and among these two
possibilities the patient joins the host with prior probability
\\r/(1+r)=p_c\\. This is the meaning of the clustering probability: the
conditional prior probability of joining a given host rather than
staying home.

### 4.3 Why the base distribution must be proper

The normal base distribution \\\mathcal{N}(m,\tau^2)\\ of the home
values, with \\\tau\\ estimated, has three roles.

1.  The moves of the sampler create and remove home values. Their
    acceptance probabilities contain the prior density of the value
    created or removed, which a flat improper prior would leave
    undefined.

2.  The home values are shrunk toward \\m\\, exactly as the \\\beta_i\\
    are shrunk toward \\\tilde\beta\\ in the hierarchical model.
    Patients therefore borrow exactly within a cluster and partially
    across clusters.

3.  If every patient is a home (\\K=N\\), model (4) *is* the
    hierarchical model (3), priors included, with \\m=\tilde\beta\\ and
    \\\tau=\sigma\_\beta\\. This configuration has weight \\r^0=1\\, the
    \\N(N-1)\\ configurations with one guest have weight \\r\\, and all
    others weight \\r^{N-K}\\ with \\N-K\ge2\\, so \\P(K=N) =
    \bigl\\1+N(N-1)\\r+O(r^2)\bigr\\^{-1} \\\to\\ 1 \quad\text{as }
    p_c\to0 .\\ The hierarchical model is the case \\p_c=0\\. With a
    flat base distribution this limit would instead be the no-pooling
    model.

At the other end, by Proposition 1 below, \\P(K=1) =
\bigl\\1+(N-1)\\2^{N-3}/r+O(r^{-2})\bigr\\^{-1} \\\to\\ 1 \quad\text{as
} p_c\to1,\\ and all patients share one value: complete pooling. A
single number thus moves the model from global borrowing (\\p_c=0\\) to
complete pooling (\\p_c=1\\), and `clust_prob = 0` and `clust_prob = 1`
fit the two extreme models.

### 4.4 The prior on partitions

The indicators determine a partition of the patients into clusters, and
the prior (4) induces a prior on partitions with a simple closed form.

**Proposition 1 (Induced prior on partitions).** Let \\\mathcal
C=\\C_1,\dots,C_K\\\\ be the partition of \\\\1,\dots,N\\\\ induced by
\\\boldsymbol\zeta\\, with cluster sizes \\n_1,\dots,n_K\\. Under
\\p(\boldsymbol\zeta)\propto r^{N-K}\\, \\p(\mathcal C)\propto
r^{\\N-K}\prod\_{k=1}^{K} n_k, \qquad p(K)\propto \binom{N}{K}K^{\\N-K}
r^{\\N-K}.\\

*Proof.* A partition with cluster sizes \\n_k\\ arises from \\\prod_k
n_k\\ indicator vectors (one choice of home in each cluster), all with
weight \\r^{N-K}\\. An indicator vector with \\K\\ homes is determined
by choosing the homes (\\\binom{N}{K}\\ ways) and assigning each of the
\\N-K\\ guests to one of them (\\K^{N-K}\\ ways). \\\square\\

Two consequences matter in practice.

*The prior favours many clusters.* For \\N=10\\ patients, the prior mean
of \\K\\ is 6.9, 5.3, 4.5 and 3.0 for \\p_c=0.1\\, 0.3, 0.5 and 0.9, and
the prior probability of a single cluster is at most 0.002
(Figure [2](#fig:prior)a). For \\p_c=0.3\\, the prior mean is 9.2 with
\\N=20\\ and 15.4 with \\N=38\\.
[`prior_n_clusters()`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/prior_n_clusters.md)
computes these distributions. A large \\K\\ does not mean little
borrowing, however: when \\\tau\\ is small, the home values are pulled
together as well.

*The prior favours clusters of similar size.* For a given \\K\\, the
factor \\\prod_k n_k\\ is largest when the sizes are equal. With
\\N=10\\ and \\K=3\\, a partition with sizes \\(4,3,3)\\ has
\\36/8=4.5\\ times the prior weight of one with sizes \\(8,1,1)\\.

Because \\r^{N-K}=\prod_k r^{\\n_k-1}\\, the prior is a product
partition model (Hartigan, 1990; Quintana and Iglesias, 2003) with
cohesion \\c(n)=n\\r^{\\n-1}\\ for a cluster of size \\n\\. The
partition prior of a Dirichlet-process (DP) mixture belongs to the same
family, with cohesion \\\kappa\\(n-1)!\\, which grows much faster with
\\n\\: the DP favours one large cluster and many small ones. In the
comparison above, the DP gives the partition with sizes \\(8,1,1)\\
\\7!/(3!\\2!\\2!)=210\\ times the weight of the one with sizes
\\(4,3,3)\\. Figure [2](#fig:prior)b shows the consequence. With the
concentration \\\kappa=3.93\\, the DP has the same prior mean number of
clusters as the home–host prior with \\p_c=0.3\\ (5.3 for \\N=10\\), but
its largest cluster has six or more patients with prior probability
0.15, against 0.007 under the home–host prior, and it expects 3.0
single-patient clusters, against 2.2. The indicators also resemble the
customer links of the distance-dependent Chinese restaurant process
(Blei and Frazier, 2011), except that only homes can host, so every
cluster has exactly one home.

![Figure 2: Prior distributions induced on partitions of N=10 patients.
(a) Number of clusters K under the home–host prior for four values of
p_c; the prior means are 6.9, 5.3, 4.5 and 3.0. (b) Size of the largest
cluster under the home–host prior with p_c=0.3 and under a
Dirichlet-process prior with \kappa=3.93, chosen so that both have prior
mean K=5.3; computed exactly from the 115,975 partitions of 10
patients.](figures/fig2_prior.svg)

Figure 2: Prior distributions induced on partitions of \\N=10\\
patients. (a) Number of clusters \\K\\ under the home–host prior for
four values of \\p_c\\; the prior means are 6.9, 5.3, 4.5 and 3.0. (b)
Size of the largest cluster under the home–host prior with \\p_c=0.3\\
and under a Dirichlet-process prior with \\\kappa=3.93\\, chosen so that
both have prior mean \\K=5.3\\; computed exactly from the 115,975
partitions of 10 patients.

The baselines \\\boldsymbol\mu\\ and the effects \\\boldsymbol\beta\\
are clustered separately, each with its own indicators, base
distribution and clustering probability, so that patients can share a
baseline without sharing an effect. The model is fitted by
`nof1_fit(data, model = "clustering")`.

## 5 Learning how much to cluster: estimating \\p_c\\

Proposition 1 also gives the normalizing constant of the prior. Summing
the weights over \\K\\,

\\p(\boldsymbol\zeta\mid p_c)=\frac{r^{\\N-K}}{Z(r)},\qquad
Z(r)=\sum\_{K=1}^{N}\binom{N}{K}K^{\\N-K}r^{\\N-K}, \tag{5}\\

a polynomial of degree \\N-1\\ in \\r\\. With a prior
\\p_c\sim\mathrm{Beta}(a,b)\\, the full conditional distribution of
\\p_c\\,

\\p(p_c\mid\boldsymbol\zeta)\\\propto\\
p_c^{\\a-1}(1-p_c)^{b-1}\\\frac{r^{\\N-K}}{Z(r)}, \tag{6}\\

depends on the indicators only through \\K\\. The sampler updates
\\p_c\\ after the clustering moves of each iteration by a random-walk
Metropolis step on \\\mathrm{logit}(p_c)\\, at a cost of order \\N\\.
The baselines and the effects have separate clustering probabilities,
each with a \\\mathrm{Beta}(1,1)\\ prior by default (`pc_prior`), so the
data decide how strongly each is clustered. This is the default of
`nof1_fit(model = "clustering")`; a number, as in `clust_prob = 0.3`,
fixes \\p_c\\ instead.

How much the data say about \\p_c\\ depends on how clearly the patients
fall into groups. In `nof1_example`, the posterior mean of \\p_c\\ for
the effects is 0.58 (95% interval 0.07 to 0.98) and for the baselines
0.26 (0.04 to 0.62): the intervals are wide, as expected with ten
patients, and the data favour more clustering of the effects than of the
baselines. In the Raynaud data (Section [9](#sec:raynaud)), where the
effects barely differ, the posterior of \\p_c\\ for the effects is
essentially its prior.

## 6 Fitting the models: Markov chain Monte Carlo

### 6.1 One iteration

Each iteration updates, in order, the nuisance effects, \\\sigma^2\\,
the parameters for \\\boldsymbol\mu\\, those for \\\boldsymbol\beta\\,
and \\\rho\\. Each nuisance effect is drawn together with its inclusion
indicator by collapsed Gibbs sampling; the variances and the half-Cauchy
scales by Gibbs steps, using the representation of a half-Cauchy prior
as a scale mixture of inverse-gamma distributions (Makalic and Schmidt,
2016); and the hierarchical effects and the home values from their
normal full conditional distributions. Only the clustering indicators,
\\\rho\\ and, when it is estimated, \\p_c\\ require Metropolis–Hastings
steps.

### 6.2 The clustering moves

Each iteration makes \\N\\ clustering moves. Each move picks a patient
\\i\\ uniformly at random and proposes one of the four changes in
Figure [1](#fig:homehost)b.

- If \\i\\ is a home, with or without guests, it proposes with
  probability \\1/2\\ each a *cluster move* or a *split*. In a cluster
  move (possible if \\K\>1\\), another home \\j\\ is chosen uniformly,
  all members of \\i\\’s cluster become guests of \\j\\, and \\b_i\\ is
  removed. In a split (possible if \\i\\ has \\G\ge2\\ guests), a subset
  \\S\\ of the guests with \\\|S\|\ge2\\ is chosen uniformly among the
  \\2^G-G-1\\ such subsets, a new home \\h\in S\\ is chosen uniformly,
  and a value \\u\\ is drawn from the proposal \\q(\cdot\mid b_i)\\; the
  patients in \\S\\ form a new cluster with \\b_h=u\\.

- If \\i\\ is a guest of home \\h\\, it proposes with probability
  \\1/2\\ each to *return home* (\\\zeta_i=i\\, with a new value
  \\b_i=u\\ drawn from \\q(\cdot\mid b_h)\\) or to *switch* to another
  home \\k\neq h\\, chosen uniformly.

A move that is not possible leaves the state unchanged. Write \\L_l(v)\\
for patient \\l\\’s likelihood as a function of its value, \\g\\ for the
\\\mathcal{N}(m,\tau^2)\\ density, \\q(\cdot\mid b)\\ for the
\\\mathcal{N}(b,1)\\ proposal density of a new home value (its scale is
set by `q_sd_beta` and `q_sd_mu`), \\C_i\\ for the cluster of a home
\\i\\, with \\n_i\\ patients, and \\K\\ for the number of homes before
the move. The acceptance probabilities are \\\min(1,R)\\, with

\\R\_{\text{cluster}} = r\prod\_{l\in
C_i}\frac{L_l(b_j)}{L_l(b_i)}\\\frac{(K-1)\\q(b_i\mid
b_j)}{g(b_i)}\times\begin{cases}1, & n_i=1,\\\[2pt\]
\\(2^G-G-1)\\n_i\\^{-1}, & n_i\ge2,\end{cases} \tag{7}\\

\\R\_{\text{split}} = \frac1r\prod\_{l\in
S}\frac{L_l(u)}{L_l(b_i)}\\\frac{(2^G-G-1)\\\|S\|\\g(u)}{K\\q(u\mid
b_i)}, \tag{8}\\

\\R\_{\text{return}} =
\frac1r\\\frac{L_i(u)}{L_i(b_h)}\\\frac{g(u)}{K\\q(u\mid b_h)},\qquad
R\_{\text{switch}} = \frac{L_i(b_k)}{L_i(b_h)}, \tag{9}\\

where in (7) \\G=n_j+n_i-1\\ is the number of guests of \\j\\ after the
move, and in (8) \\G\\ is the number of guests of \\i\\ before it.

Each ratio has the same anatomy: the likelihood ratio of the patients
whose value changes; the prior ratio of the indicators, \\r\\ for one
more guest and \\1/r\\ for one fewer; the base density \\g\\ of a home
value that is created or removed, divided by its proposal density \\q\\;
and the ratio of the probabilities of proposing the move and its
reverse. The moves form reverse pairs: a cluster move of a home without
guests is undone by a return home, a cluster move of a home with guests
by a split, and a switch by a switch. Each ratio is the reciprocal of
that of its reverse move, which is what detailed balance requires. With
\\p_c=1\\, every proposed cluster move is accepted and every proposed
split and return home is rejected, so the chain reaches and keeps
\\K=1\\; with \\p_c=0\\, no cluster move is accepted. After the \\N\\
moves, each home value is drawn from its full conditional distribution
given its members, followed by \\m\\ and \\\tau\\.

The split is essential: it is the reverse of a cluster move of a home
with guests, and without it such a move could not be undone, so detailed
balance would fail. Al-Mamun and Chapple (2026) found that a sampler
with the cluster move but without the split converges to a different
distribution, whereas the full sampler agreed with exact posterior
probabilities computed by enumerating all partitions of four to six
patients. The DP and EXNEX samplers were checked against exact
posteriors in the same way, and the MEM computations against numerical
integration; the package gives the same posterior draws, for the same
seed, as the code used for the paper.

### 6.3 How long to run

The defaults, 20,000 iterations with the first half discarded as
burn-in, follow the paper. Convergence is best checked by running
several chains from different seeds and comparing them. For the
clustering model with estimated \\p_c\\ on `nof1_example`, four chains
(seeds 1 to 4) gave posterior means of \\\beta_3\\ between 1.50 and 1.51
and of \\p_c\\ between 0.58 and 0.60, and the potential scale reduction
factor was 1.00 for every \\\beta_i\\ and 1.001 for \\p_c\\ (code in
Section [11](#sec:recipe)). In each iteration, about 1.6 of the 10
proposed moves of the effects were accepted. One fit took about 1.3
seconds on one processor core for these 600 observations, and about 3
seconds for the 1,537 observations of the Raynaud data.

## 7 Reading the output: a worked example

The following code fits the no-pooling reference, the hierarchical model
and the clustering model with estimated \\p_c\\ to `nof1_example`, each
with the default settings.

``` r

library(BayesClustNof1)
d <- nof1_example
fit_np <- nof1_fit(d, model = "no_pooling",   seed = 1)
fit_h  <- nof1_fit(d, model = "hierarchical", seed = 1)
fit_c  <- nof1_fit(d, model = "clustering",   seed = 1)   # p_c estimated
fit_c                     # settings and the patient-specific effects
patient_effects(fit_c)    # mean, 95% interval, P(beta > 0), P(beta < 0)
```

### 7.1 Patient-specific effects

[`patient_effects()`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/patient_effects.md)
returns, for any fit, each patient’s posterior mean, an equal-tailed
credible interval (95% by default) and the posterior probabilities of a
positive and of a negative effect. Figure [3](#fig:example)a compares
the three models. The clustering model estimates the responders’ effects
at 1.50 (95% interval 0.89 to 2.04) and 1.50 (0.85 to 2.07), against
1.31 and 1.27 in the hierarchical model and 1.73 and 1.72 without
pooling, and its intervals are the narrowest: their mean width is 1.03,
against 1.42 and 1.57. Every interval of every model contains the true
effect, and all three models give patients 3 and 7, and only them, a
posterior probability above 0.95 of a positive effect. A patient is
called a responder when this probability, or that of benefit in the
direction that matters for the outcome, exceeds 0.95 (Al-Mamun and
Chapple, 2026).

![Figure 3: The simulated example (nof1_example; 10 patients, true
effect 1.5 for patients 3 and 7 and 0 for the others). (a) Posterior
means and 95% credible intervals of the treatment effects under the
no-pooling reference, the hierarchical model and the clustering model
with estimated p_c; vertical ticks mark the true effects. (b) Posterior
similarity matrix of the clustering model: the posterior probability
that two patients share a treatment effect, with patients ordered by
their true effect. All fits: AR(1) errors, 20,000 iterations (first half
discarded), seed 1.](figures/fig3_example.svg)

Figure 3: The simulated example (`nof1_example`; 10 patients, true
effect 1.5 for patients 3 and 7 and 0 for the others). (a) Posterior
means and 95% credible intervals of the treatment effects under the
no-pooling reference, the hierarchical model and the clustering model
with estimated \\p_c\\; vertical ticks mark the true effects. (b)
Posterior similarity matrix of the clustering model: the posterior
probability that two patients share a treatment effect, with patients
ordered by their true effect. All fits: AR(1) errors, 20,000 iterations
(first half discarded), seed 1.

### 7.2 Clusters

`fit$coclustering_beta` is the posterior similarity matrix: entry
\\(i,j)\\ is the posterior probability that patients \\i\\ and \\j\\
share a treatment effect (Figure [3](#fig:example)b). Patients 3 and 7
share a cluster with probability 0.85, and neither shares one with any
other patient with probability above 0.06. The eight patients without an
effect share clusters with probabilities of only 0.26 to 0.42, because
the prior favours several clusters of similar size
(Section [4](#sec:clust)), so that in a typical draw they are spread
over two or three clusters. Their home values are pulled together by
\\\tau\\, however, so their effects are pooled all the same: their
posterior means lie between \\-0.03\\ and 0.27.

`fit$n_clusters_summary` gives the posterior mean and median number of
clusters; here the posterior mean of \\K\\ for the effects is 4.2, with
\\K=3\\ and \\K=4\\ the most probable values (0.30 and 0.29). A single
partition that summarizes the posterior is given by
[`estimate_partition()`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/estimate_partition.md),
which returns the sampled partition with the smallest posterior expected
variation of information (Meilă, 2007; Wade and Ghahramani, 2018):

``` r

estimate_partition(fit_c$posterior_samples$zeta_beta, loss = "VI")$groups
#> {1, 2, 4, 5, 6, 8, 9, 10}  {3, 7}
```

The estimate recovers the true groups. With \\p_c\\ fixed at 0.3, the
same function returns \\\\3,7\\\\, \\\\1,9\\\\ and six single patients:
the prior’s preference for about five clusters dominates the point
estimate, although the effects are pooled in the same way. A partition
estimate is worth reporting only when the posterior number of clusters
is clearly not the prior’s; the similarity matrix and \\\tau\\ say more.

### 7.3 Everything else

A fit holds more than the effects:

- `fit$other_summary`: \\\sigma^2\\, the base means and standard
  deviations (\\m\\ and \\\tau\\ for \\\boldsymbol\mu\\ and
  \\\boldsymbol\beta\\), \\\rho\\ and, when estimated, the clustering
  probabilities;

- `fit$alpha_summary`, `fit$gamma_summary` and `fit$delta_summary`: the
  nuisance effects with their inclusion probabilities;

- `fit$clustering_summary`: the posterior probability that each patient
  is a home;

- `fit$posterior_samples`: the draws after burn-in, and `fit$raw`: every
  draw.

## 8 Other forms of local borrowing

Local-borrowing priors fall into three families. *Clustering priors*
partition all patients at once and give the members of a cluster a
common value; the home–host prior and the partition prior of a DP
mixture are both product partition models and differ only in the
cohesion. *Mixture priors* let each patient either be exchangeable with
one common group or stand alone (EXNEX). *Exchangeability model
averaging* (MEM) averages, for one primary patient at a time, over which
other patients are exchangeable with it, so that no single partition of
all patients is implied. The package fits one established method from
each family, and Table [2](#tab:models) summarizes them.

**Table 2:** The models of `BayesClustNof1`. All Bayesian models share
the outcome model (1) and its priors; the table describes the prior on
the effects \\\boldsymbol\beta\\, and the same prior is placed on the
baselines \\\boldsymbol\mu\\.

| Model | How patients borrow | `nof1_fit(model = ...)` |
|----|----|----|
| Hierarchical | all toward one mean, by an amount set by \\\sigma\_\beta\\ | `"hierarchical"` |
| Home–host clustering | exactly within clusters, partially across them through \\\tau\\; \\p_c\\ fixed or estimated | `"clustering"` (`clust_prob = "estimate"` or a number) |
| DP mixture | as the clustering model, with the DP partition prior; \\\kappa\\ calibrated, estimated or fixed | `"dp"` (`kappa = "gamma"`, `"calibrated"` or a number) |
| EXNEX | toward one common mean if exchangeable, otherwise not at all | `"exnex"` |
| MEM (two-stage) | each patient with the patients judged exchangeable with it | `"mem"` |
| No pooling | almost not at all (reference) | `"no_pooling"` |
| Complete pooling | one effect for all (\\p_c=1\\) | `"complete_pooling"` |

### 8.1 Dirichlet-process mixtures

In a DP mixture, \\\beta_i\mid G\overset{\text{iid}}{\sim}G\\ with
\\G\sim\mathrm{DP}\\\kappa,\mathcal{N}(m,\tau^2)\\\\ and the priors on
\\m\\ and \\\tau\\ of model (4) (Ferguson, 1973; Ohlssen, Sharples and
Spiegelhalter, 2007). Like the clustering model, a DP mixture with this
base distribution contains the hierarchical model (\\\kappa\to\infty\\)
and complete pooling (\\\kappa\to0\\), but its partition prior has the
cohesion \\\kappa\\(n-1)!\\ (Section [4](#sec:clust)). The package
offers two versions: \\\kappa\\ fixed so that the prior mean number of
clusters equals that of the clustering model with \\p_c=0.3\\ (DP-cal;
\\\kappa=3.93\\, 6.05 and 9.12 for \\N=10\\, 20 and 38, from
[`calibrate_dp_kappa()`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/calibrate_dp_kappa.md)),
and \\\kappa\sim\mathrm{Gamma}(1,1)\\, learned from the data
(DP-\\\Gamma\\). Both are sampled with Algorithm 8 of Neal (2000) with
three auxiliary values, and \\\kappa\\ in DP-\\\Gamma\\ with the update
of Escobar and West (1995).

### 8.2 EXNEX

In the exchangeability–nonexchangeability model (Neuenschwander et al.,
2016), a patient’s effect is, with prior probability 0.5, exchangeable,
\\\beta_i\sim\mathcal{N}(m,\tau^2)\\, and otherwise has its own weakly
informative prior, \\\beta_i\sim\mathcal{N}(0,5^2)\\; for \\\mu_i\\ the
nonexchangeable prior is \\\mathcal{N}(\bar y,10^2)\\, where \\\bar y\\
is the average of the patients’ sample means. The exchangeable mean has
the vague prior \\m\sim\mathcal{N}(0,100^2)\\ for \\\boldsymbol\beta\\
and \\\mathcal{N}(\bar y,100^2)\\ for \\\boldsymbol\mu\\ (with a flat
prior the posterior would be improper), and \\\tau\\ the half-Cauchy
prior of model (4). EXNEX protects outlying patients from the majority,
but outlying patients do not borrow from each other.
`fit$exchangeability_summary` gives each patient’s posterior probability
of being exchangeable.

### 8.3 The multisource exchangeability model

MEMs (Kaizer, Koopmeiners and Hobbs, 2018) work from summary estimates,
so the package uses them in two stages. First, model (1), with all its
effects treated as fixed, is fitted by generalized least squares with
AR(1) errors, with \\\rho\\ estimated by maximum profile likelihood;
this gives each patient’s separate estimate \\\hat\beta_i\\ and standard
error \\s_i\\ (`fit$first_stage`). Second, each patient in turn is the
primary source and the others are supplementary sources: a Gaussian MEM
with known variances \\s_i^2\\, flat priors on the source means and
prior probability \\1/2\\ that each source is exchangeable with the
primary one averages in closed form over the \\2^{N-1}\\ sets of
exchangeable sources. With more than 11 patients, the package follows
the iterated MEM of Brown et al. (2021) and keeps the 10 sources with
the largest marginal posterior probability of exchangeability
(`fit$sources`). Choosing the sources by their similarity to the primary
estimate and then treating them as exchangeable uses the data twice,
which Section [9](#sec:raynaud) shows can produce apparent responders.

### 8.4 What the simulations showed

Al-Mamun and Chapple (2026) compared these models on the same 80,000
simulated series of N-of-1 trials, in 80 settings covering rare
responders and grouped, continuous and null effects. The clustering
model with \\p_c=0.3\\ had a lower root mean squared error (RMSE) than
the hierarchical model in all 80 settings, 21% to 49% lower for rare
responders; with \\p_c\\ estimated, it was also more accurate than the
hierarchical model in all 80. The clustering model with estimated
\\p_c\\ and the DP mixture that learns its concentration were the most
accurate models overall: the clustering model was more accurate for tied
and continuous effects and better calibrated, whereas the DP mixture was
more accurate for rare responders and null effects. How much a prior
lets patients cluster mattered more than its form: the clustering model
and the DP mixture calibrated to the same prior number of clusters were
almost equally accurate. EXNEX improved on the hierarchical model but
remained less accurate than the clustering models for rare responders,
and MEM was less accurate than the hierarchical model in 50 of the 80
settings. In a separate study, the clustering model with \\p_c=0.3\\
gained nothing, and its intervals under-covered, when clustered effects
were compressed into a narrow range.

### 8.5 All models on the example

Table [3](#tab:example) fits every model to `nof1_example`. Every
local-borrowing model is more accurate here than the hierarchical model,
and all of them call patients 3 and 7, and only them, responders. One
simulated series cannot rank the models, however: MEM does well here
because the two groups are far apart and each patient’s ten most similar
sources are the right ones, which Section [9](#sec:raynaud) shows is not
always so.

**Table 3:** All models fitted to `nof1_example` with
`nof1_fit(d, model = ..., seed = 1)` (AR(1) errors, 20,000 iterations).
RMSE: root mean squared error of the posterior means against the true
effects. Width: mean width of the 95% intervals. \\K\_\beta\\: posterior
mean number of clusters of the effects.

| Model | RMSE | Width | Intervals covering the truth | \\K\_\beta\\ | Responders |
|----|----|----|----|----|----|
| No pooling | 0.191 | 1.57 | 10 of 10 | – | 3, 7 |
| Hierarchical | 0.169 | 1.42 | 10 of 10 | – | 3, 7 |
| Clustering, \\p_c\\ estimated | 0.094 | 1.03 | 10 of 10 | 4.2 | 3, 7 |
| Clustering, \\p_c=0.3\\ | 0.115 | 1.08 | 10 of 10 | 5.0 | 3, 7 |
| DP-cal (\\\kappa=3.93\\) | 0.096 | 1.04 | 10 of 10 | 4.6 | 3, 7 |
| DP-\\\Gamma\\ | 0.059 | 0.85 | 10 of 10 | 2.8 | 3, 7 |
| EXNEX | 0.094 | 1.15 | 10 of 10 | – | 3, 7 |
| MEM | 0.056 | 1.01 | 10 of 10 | – | 3, 7 |

## 9 A real series: sildenafil for Raynaud phenomenon

Roustit et al. (2018) conducted N-of-1 trials of on-demand sildenafil in
patients with Raynaud phenomenon and made the data public (Roustit et
al., 2019). Each patient completed two to five blocks of three one-week
periods (placebo, sildenafil 40 mg and 80 mg) in random order, and the
Raynaud Condition Score (RCS; 0 to 10, lower values meaning fewer
symptoms) was recorded daily. The data set `raynaud` compares placebo
with 40 mg in 38 patients and 1,537 daily observations, with \\t\\ the
day of the week and \\P\\ the position of the week among the two
retained weeks of its block. A negative \\\beta_i\\ favours sildenafil.

``` r

r <- raynaud
fit_np <- nof1_fit(r, model = "no_pooling",   seed = 123)
fit_h  <- nof1_fit(r, model = "hierarchical", seed = 123)
fit_c  <- nof1_fit(r, model = "clustering",   seed = 123)
fit_h$bar_summary                         # average effect beta_bar
quantile(sqrt(fit_h$posterior_samples$sigma_sq_beta), c(.025, .5, .975))
quantile(fit_c$posterior_samples$tau_beta, c(.025, .5, .975))
```

### 9.1 Little heterogeneity, no individual responder

All pooling models estimate a small average effect: in the hierarchical
model, \\\bar\beta=-0.09\\ (95% interval \\-0.32\\ to 0.11), with
posterior probability 0.79 that it is negative, and in the clustering
model \\-0.07\\ (\\-0.25\\ to 0.11). The autocorrelation is
\\\rho=0.22\\ (0.16 to 0.28). The data show very little heterogeneity:
the posterior median of \\\sigma\_\beta\\ is 0.09 (0.01 to 0.31), and
that of \\\tau\\ in the clustering model 0.10 (0.01 to 0.38). Both
models therefore pull all 38 effects close to the average, to between
\\-0.13\\ and \\-0.03\\ in the hierarchical model
(Figure [4](#fig:raynaud)). No patient’s 95% interval excludes zero in
either model, and the largest posterior probability of benefit is 0.79
(hierarchical) and 0.76 (clustering).

![Figure 4: Effects of sildenafil 40 mg on the Raynaud Condition Score
in 38 patients (raynaud): posterior means and 95% credible intervals
under the hierarchical model, the no-pooling reference and the
clustering model with estimated p_c, with patients ordered by their
no-pooling estimate. All fits: AR(1) errors, 20,000 iterations (first
half discarded), seed 123.](figures/fig4_raynaud.svg)

Figure 4: Effects of sildenafil 40 mg on the Raynaud Condition Score in
38 patients (`raynaud`): posterior means and 95% credible intervals
under the hierarchical model, the no-pooling reference and the
clustering model with estimated \\p_c\\, with patients ordered by their
no-pooling estimate. All fits: AR(1) errors, 20,000 iterations (first
half discarded), seed 123.

### 9.2 When the clusters are the prior’s

The clustering model with estimated \\p_c\\ finds 14.5 clusters of
effects on average. With \\p_c\\ fixed at 0.3, the posterior median is
15 (95% interval 12 to 19), and the prior mean for 38 patients is 15.4;
every pair of patients shares a cluster with posterior probability 0.04
to 0.07. The posterior of \\p_c\\, with mean 0.49 and 95% interval 0.01
to 0.97, is essentially its \\\mathrm{Beta}(1,1)\\ prior. When the
effects are this similar, the data carry almost no information about the
partition, and the number of clusters reflects the prior. The partition
should not be interpreted; the small \\\tau\\, which says that the home
values are nearly equal, is the finding.

### 9.3 What no pooling and MEM see

The no-pooling reference behaves differently: its intervals are 3.6
times as wide as those of the hierarchical model, and it gives patient
31 an effect of \\-1.51\\ (\\-2.89\\ to \\-0.10\\), with posterior
probability 0.98 of benefit, and patient 32 a posterior probability
above 0.95 of harm. Yet the 38 separate estimates of the first stage of
MEM have a standard deviation of 0.52, while their standard errors have
a root mean square of 0.57: the estimates vary no more than sampling
error alone would make them vary if every patient had the same effect.
The models that estimate the amount of pooling rightly decline to single
out these patients; the hierarchical model gives patient 31 an effect of
\\-0.13\\ (\\-0.51\\ to 0.19).

The other local-borrowing models agree with the clustering model, except
MEM. DP-cal gives similar results (mean interval width 0.68, against
0.64 for the clustering model), and DP-\\\Gamma\\ learns a small
concentration (\\\kappa\\ 0.61 on average, 2.5 clusters) and pools more
(width 0.48). EXNEX assigns patients to its exchangeable component with
posterior probability 0.85 on average and leaves the remaining weight on
its almost unpooled component, so its intervals are twice as wide
(1.29). MEM, in contrast, excludes zero from the 95% intervals of six
patients, three in each direction. For patient 31, whose separate
estimate (\\-1.36\\) is the most negative of all, MEM keeps as sources
the ten patients with the next most negative estimates (\\-0.88\\ to
\\-0.38\\) and pools with them: an estimate that is extreme by chance is
pooled with other extreme estimates instead of being shrunk toward the
majority.

## 10 Choosing a model and its settings

- **The default.** Fit the clustering model with estimated \\p_c\\,
  `nof1_fit(data)`. It adapts the amount of clustering to the data, and
  in the simulations of the paper it was as accurate overall as the most
  accurate alternative and better calibrated.

- **A comparator.** Fit the hierarchical model too, with
  \\\sigma\_\beta\\ estimated. If the two models agree, as in the
  Raynaud data, the conclusion does not depend on the form of borrowing.

- **A fixed \\p_c\\.** With \\p_c\\ fixed, refit with several values
  (`clust_prob` = 0.1, 0.3, 0.5); a fixed \\p_c=0.1\\ is an option when
  calibrated intervals for individual patients are the priority. Larger
  values help when a few patients differ strongly, but they worsen
  calibration and slow the mixing of the chain.

- **Autocorrelation.** Keep `ar1 = TRUE` unless the outcomes are clearly
  independent within a period.

- **Scales.** The half-Cauchy scales (`A_beta`, `A_tau_beta` = 1 and
  `A_mu`, `A_tau_mu` = 5) and the slab variances of the nuisance
  effects (1) are in the units of the outcome. For an outcome on a very
  different scale, rescale it or adjust them.

- **Convergence.** Run at least two chains from different seeds and
  compare them; increase `iter` if they differ.

- **Reporting.** Report each patient’s effect with its interval and its
  posterior probability of benefit; report \\\sigma\_\beta\\ or
  \\\tau\\; show the similarity matrix; report a partition only when the
  posterior number of clusters is clearly not the prior’s (compare with
  [`prior_n_clusters()`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/prior_n_clusters.md)).

- **Calibration.** When effects are compressed into a narrow range, the
  intervals of the clustering model can under-cover, mainly for the
  patients with the most extreme effects. If decisions about individual
  patients depend on the intervals, check their calibration in
  simulations that resemble the trial; the simulation scripts of the
  paper are in its reproducibility archive,
  [doi:10.5281/zenodo.24430845](https://doi.org/10.5281/zenodo.24430845).

- **MEM with many patients.** Interpret MEM results with care when
  sources are selected (more than 11 patients): in null simulations with
  independent errors, the share of patients whose intervals excluded
  zero was 0.5% with 10 patients (all sources kept), but 13% with 20 and
  40% with 38 (Al-Mamun and Chapple, 2026).

## 11 A recipe

1.  **Arrange the data** with one row per observation, sorted by patient
    and time, and the columns of Table [1](#tab:columns).

2.  **Fit the clustering model with estimated \\p_c\\** and AR(1)
    errors, the defaults of
    [`nof1_fit()`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/nof1_fit.md).

3.  **Check convergence** with two to four chains from different seeds.

4.  **Report the patient-specific effects** with their intervals and
    posterior probabilities of benefit, oriented so that the sign of
    benefit is clear.

5.  **Describe the heterogeneity** through \\\tau\\ (or
    \\\sigma\_\beta\\), the posterior of \\p_c\\ and the similarity
    matrix, and compare the posterior number of clusters with its prior
    before interpreting any partition.

6.  **Compare with the hierarchical model,** and with other
    local-borrowing models if the conclusions depend on the form of
    borrowing.

``` r

library(BayesClustNof1)
d <- nof1_example                                    # sorted by patient and time

fit <- nof1_fit(d, model = "clustering", seed = 1)   # p_c estimated, AR(1) errors
pe  <- patient_effects(fit)                          # mean, interval, P(+), P(-)
pe[pe$Pr_positive > 0.95 | pe$Pr_negative > 0.95, ]  # patients with a clear effect

fit$other_summary                                    # sigma^2, m, tau, rho, p_c
fit$n_clusters_summary                               # posterior number of clusters
prior_n_clusters(10, clust_prob = 0.3)$mean          # ... and a prior to compare
round(fit$coclustering_beta, 2)                      # posterior similarity matrix
estimate_partition(fit$posterior_samples$zeta_beta)  # one partition (VI loss)

chains <- lapply(1:4, function(s) nof1_fit(d, model = "clustering", seed = s))
rhat <- function(x) {                                # x: draws x chains
  n <- nrow(x); B <- n * var(colMeans(x)); W <- mean(apply(x, 2, var))
  sqrt(((n - 1) / n * W + B / n) / W)
}
draws <- function(i) sapply(chains, function(f) f$posterior_samples$beta[, i])
sapply(1:10, function(i) rhat(draws(i)))             # close to 1 for every patient

fit_h  <- nof1_fit(d, model = "hierarchical", seed = 1)  # global borrowing
fit_dp <- nof1_fit(d, model = "dp", seed = 1)            # DP, kappa ~ Gamma(1, 1)
```

## Appendix: `BayesClustNof1` at a glance

| Function | What it does |
|----|----|
| [`nof1_fit()`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/nof1_fit.md) | Fits any model from a data frame: `"clustering"` (`clust_prob = "estimate"` or a number), `"hierarchical"`, `"dp"` (`kappa = "gamma"`, `"calibrated"` or a number), `"exnex"`, `"mem"`, `"no_pooling"` and `"complete_pooling"`; AR(1) errors and 20,000 iterations by default |
| [`patient_effects()`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/patient_effects.md) | Posterior mean, credible interval and probabilities of a positive and of a negative effect for each patient, from any fit |
| [`clustering_sampler()`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/clustering_sampler.md), [`hierarchical_sampler()`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/hierarchical_sampler.md), [`dp_sampler()`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/dp_sampler.md), [`exnex_sampler()`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/exnex_sampler.md) | The samplers, with every prior setting as an argument; they take the columns as separate vectors |
| [`mem_fit()`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/mem_fit.md) | The two-stage multisource exchangeability model, with the first-stage estimates and the sources kept for each patient |
| [`prior_n_clusters()`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/prior_n_clusters.md) | Prior distribution and mean of the number of clusters under the home–host prior (\\p_c\\) or a DP prior (\\\kappa\\), with \\\log Z(r)\\ |
| [`calibrate_dp_kappa()`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/calibrate_dp_kappa.md) | The DP concentration with the same prior mean number of clusters as the home–host prior with a given \\p_c\\ |
| [`estimate_partition()`](https://abdullah-al-mamun-stat.github.io/BayesClustNof1/reference/estimate_partition.md) | A point estimate of the partition from posterior cluster labels (variation of information or Binder’s loss) |
| `nof1_example`, `raynaud` | A simulated series with two responders, and the Raynaud data of Roustit et al. (2018) |

## References

- Al-Mamun, M. A. and Chapple, A. G. (2026). Local versus global
  borrowing of patient-specific treatment effects in series of N-of-1
  trials: a Bayesian home–host clustering model. arXiv:2612.09767.
  <https://arxiv.org/abs/2612.09767>

- Al-Mamun, M. A. and Chapple, A. G. (2026). `BayesClustNof1`: Bayesian
  clustering and hierarchical models for series of N-of-1 trials. R
  package version 0.4.0.
  [doi:10.5281/zenodo.24429339](https://doi.org/10.5281/zenodo.24429339)

- Blei, D. M. and Frazier, P. I. (2011). Distance dependent Chinese
  restaurant processes. *Journal of Machine Learning Research*, 12,
  2461–2488.

- Brown, R., Fan, Y., Das, K. and Wolfson, J. (2021). Iterated
  multisource exchangeability models for individualized inference with
  an application to mobile sensor data. *Biometrics*, 77(2), 401–412.
  [doi:10.1111/biom.13294](https://doi.org/10.1111/biom.13294)

- Escobar, M. D. and West, M. (1995). Bayesian density estimation and
  inference using mixtures. *Journal of the American Statistical
  Association*, 90(430), 577–588.
  [doi:10.1080/01621459.1995.10476550](https://doi.org/10.1080/01621459.1995.10476550)

- Ferguson, T. S. (1973). A Bayesian analysis of some nonparametric
  problems. *The Annals of Statistics*, 1(2), 209–230.
  [doi:10.1214/aos/1176342360](https://doi.org/10.1214/aos/1176342360)

- Gelman, A. (2006). Prior distributions for variance parameters in
  hierarchical models. *Bayesian Analysis*, 1(3), 515–534.
  [doi:10.1214/06-BA117A](https://doi.org/10.1214/06-BA117A)

- George, E. I. and McCulloch, R. E. (1993). Variable selection via
  Gibbs sampling. *Journal of the American Statistical Association*,
  88(423), 881–889.
  [doi:10.1080/01621459.1993.10476353](https://doi.org/10.1080/01621459.1993.10476353)

- Guyatt, G., Sackett, D., Taylor, D. W., Chong, J., Roberts, R. and
  Pugsley, S. (1986). Determining optimal therapy—randomized trials in
  individual patients. *New England Journal of Medicine*, 314(14),
  889–892.
  [doi:10.1056/NEJM198604033141406](https://doi.org/10.1056/NEJM198604033141406)

- Hartigan, J. A. (1990). Partition models. *Communications in
  Statistics – Theory and Methods*, 19(8), 2745–2756.
  [doi:10.1080/03610929008830345](https://doi.org/10.1080/03610929008830345)

- Kaizer, A. M., Koopmeiners, J. S. and Hobbs, B. P. (2018). Bayesian
  hierarchical modeling based on multisource exchangeability.
  *Biostatistics*, 19(2), 169–184.
  [doi:10.1093/biostatistics/kxx031](https://doi.org/10.1093/biostatistics/kxx031)

- Kravitz, R. L. and Duan, N. (2014). *Design and Implementation of
  N-of-1 Trials: A User’s Guide*. AHRQ Publication No. 13(14)-EHC122-EF.
  Agency for Healthcare Research and Quality, Rockville, MD.

- Lillie, E. O., Patay, B., Diamant, J., Issell, B., Topol, E. J. and
  Schork, N. J. (2011). The n-of-1 clinical trial: the ultimate strategy
  for individualizing medicine? *Personalized Medicine*, 8(2), 161–173.
  [doi:10.2217/pme.11.7](https://doi.org/10.2217/pme.11.7)

- Makalic, E. and Schmidt, D. F. (2016). A simple sampler for the
  horseshoe estimator. *IEEE Signal Processing Letters*, 23(1), 179–182.
  [doi:10.1109/LSP.2015.2503725](https://doi.org/10.1109/LSP.2015.2503725)

- Meilă, M. (2007). Comparing clusterings—an information based distance.
  *Journal of Multivariate Analysis*, 98(5), 873–895.
  [doi:10.1016/j.jmva.2006.11.013](https://doi.org/10.1016/j.jmva.2006.11.013)

- Neal, R. M. (2000). Markov chain sampling methods for Dirichlet
  process mixture models. *Journal of Computational and Graphical
  Statistics*, 9(2), 249–265.
  [doi:10.1080/10618600.2000.10474879](https://doi.org/10.1080/10618600.2000.10474879)

- Neuenschwander, B., Wandel, S., Roychoudhury, S. and Bailey, S.
  (2016). Robust exchangeability designs for early phase clinical trials
  with multiple strata. *Pharmaceutical Statistics*, 15(2), 123–134.
  [doi:10.1002/pst.1730](https://doi.org/10.1002/pst.1730)

- Ohlssen, D. I., Sharples, L. D. and Spiegelhalter, D. J. (2007).
  Flexible random-effects models using Bayesian semi-parametric models:
  applications to institutional comparisons. *Statistics in Medicine*,
  26(9), 2088–2112.
  [doi:10.1002/sim.2666](https://doi.org/10.1002/sim.2666)

- Polson, N. G. and Scott, J. G. (2012). On the half-Cauchy prior for a
  global scale parameter. *Bayesian Analysis*, 7(4), 887–902.
  [doi:10.1214/12-BA730](https://doi.org/10.1214/12-BA730)

- Prais, S. J. and Winsten, C. B. (1954). Trend estimators and serial
  correlation. Cowles Commission Discussion Paper No. 383.

- Punja, S., Bukutu, C., Shamseer, L., Sampson, M., Hartling, L.,
  Urichuk, L. and Vohra, S. (2016). N-of-1 trials are a tapestry of
  heterogeneity. *Journal of Clinical Epidemiology*, 76, 47–56.
  [doi:10.1016/j.jclinepi.2016.03.023](https://doi.org/10.1016/j.jclinepi.2016.03.023)

- Quintana, F. A. and Iglesias, P. L. (2003). Bayesian clustering and
  product partition models. *Journal of the Royal Statistical Society,
  Series B*, 65(2), 557–574.
  [doi:10.1111/1467-9868.00402](https://doi.org/10.1111/1467-9868.00402)

- Roustit, M., Giai, J., Gaget, O., Khouri, C., Mouhib, M., Lotito, A.,
  Blaise, S., Seinturier, C., Subtil, F., Paris, A. et al. (2018).
  On-demand sildenafil as a treatment for Raynaud phenomenon: a series
  of n-of-1 trials. *Annals of Internal Medicine*, 169(10), 694–703.
  [doi:10.7326/M18-0517](https://doi.org/10.7326/M18-0517)

- Roustit, M., Giai, J., Gaget, O., Khouri, C., Mouhib, M., Lotito, A.,
  Blaise, S., Seinturier, C., Subtil, F., Paris, A. et al. (2019). Data
  from: On-demand sildenafil as a treatment for Raynaud phenomenon: a
  series of n-of-1 trials. Dryad Digital Repository.
  [doi:10.5061/dryad.c670tq2](https://doi.org/10.5061/dryad.c670tq2)

- Schmid, C. H. and Yang, J. (2022). Bayesian models for N-of-1 trials.
  *Harvard Data Science Review*, 4(Special Issue 3).
  [doi:10.1162/99608f92.3f1772ce](https://doi.org/10.1162/99608f92.3f1772ce)

- Wade, S. and Ghahramani, Z. (2018). Bayesian cluster analysis: point
  estimation and credible balls. *Bayesian Analysis*, 13(2), 559–626.
  [doi:10.1214/17-BA1073](https://doi.org/10.1214/17-BA1073)

- Zucker, D. R., Ruthazer, R. and Schmid, C. H. (2010). Individual
  (N-of-1) trials can be combined to give population comparative
  treatment effect estimates: methodologic considerations. *Journal of
  Clinical Epidemiology*, 63(12), 1312–1323.
  [doi:10.1016/j.jclinepi.2010.04.020](https://doi.org/10.1016/j.jclinepi.2010.04.020)

- Zucker, D. R., Schmid, C. H., McIntosh, M. W., D’Agostino, R. B.,
  Selker, H. P. and Lau, J. (1997). Combining single patient (N-of-1)
  trials to estimate population treatment effects and to evaluate
  individual patient responses to treatment. *Journal of Clinical
  Epidemiology*, 50(4), 401–410.
  [doi:10.1016/S0895-4356(96)00429-5](https://doi.org/10.1016/S0895-4356(96)00429-5)
