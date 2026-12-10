

<!-- Sections "Method" and "Project history": Generated using AI (Claude). Not yet reviewed by a human. -->

# ergmpow: Power calculation in Exponential-Family Random Graph Models <img src="man/figures/logo.png" align="right" height="200" alt="ergmpow hex sticker logo"/>

<!-- badges: start -->

[![R-CMD-check](https://github.com/gvegayon/ergmpow/actions/workflows/R-CMD-check.yml/badge.svg)](https://github.com/gvegayon/ergmpow/actions/workflows/R-CMD-check.yml)
[![pkgdown](https://github.com/gvegayon/ergmpow/actions/workflows/pkgdown.yaml/badge.svg)](https://github.com/gvegayon/ergmpow/actions/workflows/pkgdown.yaml)
[![codecov](https://codecov.io/gh/gvegayon/ergmpow/branch/main/graph/badge.svg)](https://app.codecov.io/gh/gvegayon/ergmpow)
[![R-universe](https://gvegayon.r-universe.dev/badges/ergmpow)](https://gvegayon.r-universe.dev/ergmpow)
[![Dependencies](https://tinyverse.netlify.app/badge/ergmpow)](https://tinyverse.netlify.app/)

<!-- badges: end -->

## Overview

The `ergmpow` package computes power and sample size for multilevel ERG
models: given what you expect your networks to look like and the effect
sizes you want to detect, it returns the number of networks you need to
collect. It works for collections of independent, whole networks,
directed or undirected, with nodal attributes. It does not (yet) cover
egocentric designs, snowball sampling, or longitudinal models
(TERGM/STERGM). Nor does it yet give the number of nodes a
single-network study needs, the way it gives the number of networks a
multi-network study needs; `pow_grid()` with `n = 1` gives the power of
one network at chosen sizes. We are considering extending `ergmpow` to
that case.

Any `ergm` term with fixed coefficients can be part of the
specification, including curved terms such as
`gwesp(0.5, fixed = TRUE)`. Power is computed from the Fisher
information of the model, estimated by simulation, so no ERGM is fitted
to simulated data (see “Method” below).

## Installation

`ergmpow` is built on
[R-universe](https://gvegayon.r-universe.dev/ergmpow). Install the
latest version with:

``` r
install.packages(
  "ergmpow",
  repos = c("https://gvegayon.r-universe.dev", "https://cloud.r-project.org")
)
```

Or from GitHub with `remotes::install_github("gvegayon/ergmpow")`.

## Usage

Power calculation needs prior information about the networks we are
sampling from. The user provides a prior for the node count and for the
mean degree, plus optionally priors for nodal attributes. Mean degree is
used rather than density because it stays comparable across network
sizes: a density of 0.1 is a mean degree of about 1 in a 10-node network
but about 10 in a 100-node one. Realized mean degrees are subject to
rounding and clipping to feasible edge counts, so their distribution can
still depend on size, especially for small networks. We use the
`pow_net_prior()` function. It has two modes:

- **Regular ERGM** (the default): an unconditional ERGM with an `edges`
  term, with `mean_degree` a single target. The `edges` coefficient is
  calibrated (`pow_calibrate()`) so the prior-averaged mean degree
  matches the target, and a fixed size adjustment, `edges_logn ~ -1` by
  default (Krivitsky, Handcock and Morris, 2011), keeps the mean degree
  comparable across network sizes.
- **Conditional** (`conditional = TRUE`): each network gets a mean
  degree drawn from the prior, which fixes its number of edges, and the
  model is conditional on that edge count. Since the edge count is
  highly collinear with most ERG terms, this keeps the model well
  behaved. See `?pow_net_prior`.

``` r
# Loading the package
library(ergmpow)

# Describing the network:
# This serves as a prior for the model
net_desc <- pow_net_prior(
  # Required parameters
  size           ~ uniform(20, 100),
  mean_degree    ~ 4,
  # Additional parameters
  node('gender') ~ binomial(n = 2, p = 0.5),
  node('age')    ~ normal(mean = 30, sd = 5),
  # `mutual` below needs directed networks
  directed       = TRUE
)
```

Each formula is used by the power calculation to integrate over the
prior distribution of networks. With the prior defined, we can then call
the power calculation function:

``` r
required_sample_size <- pow_calc(
  # The design
  net_desc ~
    # Actual effect sizes
    2 * mutual + 
    1 * nodematch('gender'),
  # The desired power
  pow = c(0.8, 0.9)
)
```

Power is computed for each coefficient separately, and the study needs
the largest of the resulting sample sizes. `edges` is never reported: in
the regular ERGM it is a nuisance parameter, and in the conditional mode
there is no `edges` coefficient to test.

Other `ergm` terms with fixed coefficients can be used too, for example
`gwdegree(0.5, fixed = TRUE)`, `nodefactor('gender', levels = I(1:2))`
or `absdiff('age')`. A curved term needs its decay fixed
(`fixed = TRUE`), and a term that takes its levels from an attribute
should name them, since a small network may not contain every value.
`?pow_terms` lists the rules.

`pow_calc()` returns, for each term and target power, the required
number of networks (`n`), its Monte Carlo standard error (`n_mcse`), and
a `binding` flag marking the term that sets the study’s sample size.
`pow_curve()` gives power at chosen sample sizes instead. Both simulate
the information once; `pow_information()` does that step on its own so
the result can be reused.

## Example: power for a GWESP term

Suppose we plan to collect networks of 30 to 60 nodes with a mean degree
of about 3, and want to detect a modest clustering effect,
`gwesp(0.5, fixed = TRUE)` with a coefficient of 0.1. The regular ERGM,
the default, calibrates the `edges` coefficient to the target mean
degree:

``` r
library(ergmpow)

set.seed(1)
net_desc <- pow_net_prior(
  size        ~ uniform(30, 60),
  mean_degree ~ 3
)

req <- pow_calc(
  net_desc ~ 0.1 * gwesp(0.5, fixed = TRUE),
  pow = c(0.8, 0.9)
)
req
```

                 term theta power  n    n_mcse binding
    1 gwesp.fixed.0.5   0.1   0.8 21 0.9125611    TRUE
    2 gwesp.fixed.0.5   0.1   0.9 28 1.2216605    TRUE

Here `n` is the number of networks needed for 80% and 90% power. The
power at other sample sizes comes from the simulation already done:

``` r
pow_curve(attr(req, "information"), n = c(5, 10, 20, 40))
```

                 term  n     power         se
    1 gwesp.fixed.0.5  5 0.2835975 0.07205770
    2 gwesp.fixed.0.5 10 0.5010566 0.05095249
    3 gwesp.fixed.0.5 20 0.7926325 0.03602885
    4 gwesp.fixed.0.5 40 0.9753080 0.02547625

## Method: power from the information matrix

`ergmpow` computes power analytically, with Wald asymptotics. ERGMs are
exponential families, so the Fisher information of the model equals the
variance–covariance matrix of its sufficient statistics, which can be
estimated by simulating networks under the effect sizes to detect. Power
then follows in closed form, so `ergmpow` never fits an ERGM to
simulated networks. `vignette("how-power-is-calculated")` gives the full
derivation.

**1. Information from one network.** For effect sizes $\theta$, the
information of one network is the covariance of its statistics,
$I(\theta) = \mathrm{Cov}_\theta\left[s(Y)\right]$, estimated from $m$
networks simulated under $\theta$ (`n_draws`):

$$
\hat I(\theta) = \frac{1}{m - 1}\sum_{i=1}^m \left(s(Y_i) - \bar s\right)\left(s(Y_i) - \bar s\right)^\top
$$

By default, networks come from the regular ERGM: the `edges` coefficient
is first calibrated, once across the prior, to the target mean degree,
and `edges` is among the statistics, as a nuisance parameter. With
`conditional = TRUE` in the prior, each network is simulated conditional
on its own edge count instead, so the covariance is among networks with
that edge count and there is no `edges` coefficient.

**2. Average over the prior.** The prior describes the population of
networks, $\mathcal{N} = \{X, M, D\}$: distributions of the node
attributes, the number of nodes and the mean degree. The networks in a
study are independent draws from it, so $P$ networks carry $P\,\bar I$
units of information, where

$$
\bar I = \mathbb{E}_{N \sim \mathcal{N}}\left[I(\theta; N)\right] \approx \frac{1}{S}\sum_{s=1}^S \hat I(\theta; N_s)
$$

averages the information of $S$ sampled networks drawn from the prior
(`n_setups`). Each sampled network is one network a study might observe,
with its size, mean degree and node attributes; the number of networks
$P$ enters only through $P\,\bar I$.

**3. Power and sample size.** Write $v_k$ for the $k$-th diagonal
element of $\bar I^{-1}$, so that the standard error with $P$ networks
is $\sigma_k(P) = \sqrt{v_k / P}$. For the two-sided Wald test of
$H_0: \theta_k = 0$ at level $\alpha$, the power to detect the effect
with the correct sign, and the number of networks needed for power
$1 - \beta$, are

$$
\text{power}_k(P) = \Phi\left(\frac{|\theta_k|}{\sigma_k(P)} - z_{1-\alpha/2}\right),
$$

$$
P^{\ast}_k = \frac{(z_{1-\alpha/2} + z_{1-\beta})^2\, v_k}{\theta_k^2}.
$$

The study needs the largest of these, $\max_k P_k^{\ast}$ (the functions
take the number of networks as `n`). Taking $v_k$ from the full inverse,
rather than using $1/\bar I_{kk}$, accounts for correlation between
terms. That correlation (for example between `gwesp` and `gwdsp`) is
what makes some specifications expensive.

``` mermaid
flowchart LR
  prior((Prior<br>net_desc)) -->|Draw S sampled<br>networks| setups[Sizes, mean degrees,<br>attributes]
  spec((Effect<br>sizes θ)) --> sim
  setups --> sim[Simulate m networks<br>per sampled network]
  sim -->|Covariance of<br>statistics| info[Average<br>information Ī]
  info -->|Wald, closed form| out[Power curve and<br>required sample size]
```

**Power by network size.** The information depends on the number of
nodes, so there is no closed form for the network size that reaches a
target power. `pow_grid()` computes power at successive sizes and
numbers of networks instead. A dedicated calculation of the number of
nodes for a single-network study is not available yet.

**Why this approach.** In a simulation study over networks of 15 to 500
nodes, mean degrees of 3 to 12 and samples of 5 to 40 networks, with
`nodematch`, `gwesp` and `gwdsp` terms, analytic power had a correlation
of 0.989 with empirical power from fitted ERGMs (mean absolute
difference 0.018). The analytic calculation took at most about 45
seconds and returned the whole power curve, while empirical power for a
single sample size could take over 100 hours of computing.

**Known limitations.** Agreement is weakest in small networks
(correlations of 0.93 and 0.96 with 15 and 30 nodes) and in dense
networks sampled in small numbers, mostly for `gwesp` and `gwdsp`, where
analytic power tends to be too generous. Wald asymptotics are also
weakest with few networks: in our calibration runs, a nominal 5% test
rejected a true null 9.2% of the time with 5 networks, and 5.0% of the
time with 15. A small-sample correction is being developed (see
[\#19](https://github.com/gvegayon/ergmpow/issues/19)).

We therefore recommend starting with analytic power whatever the network
size, and, for networks of fewer than about 50 nodes, checking it with
empirical power (`pow_empirical()`), which is affordable at those sizes.
The check matters most when analytic power says a sample is large
enough; when it says a test is underpowered, it is usually not needed.
`pow_fit()` fits the regular ERGM with `ergm::ergm()` and passes any
further arguments to it (for example
`control = ergm::control.ergm(...)`). You can also simulate at the
predicted sample size and check that realised power lands on target.

## Project history

The first version of `ergmpow` estimated power empirically. It simulated
networks, fitted a conditional ERGM to each one, and counted how often
the effect was detected. The resulting power curves were then used to
train a machine-learning model that predicted the required sample size.
That implementation is preserved in release
[`v0.0.1`](https://github.com/gvegayon/ergmpow/releases/tag/v0.0.1).

The empirical pipeline confirmed that the information matrix predicts
power accurately, and it is several orders of magnitude cheaper. The
package therefore now relies entirely on the information-matrix method.
