

<!-- Sections "Method" and "Project history": Generated using AI (Claude). Not yet reviewed by a human. -->

# ergmpow: Power calculation in Exponential-Family Random Graph Models <img src="man/figures/logo.png" align="right" height="200" alt="ergmpow hex sticker logo"/>

## Overview

The `ergmpow` package computes power and sample size for multilevel ERG
models: given what you expect your networks to look like and the effect
sizes you want to detect, it returns the number of networks you need to
collect. It works for collections of independent, whole networks,
directed or undirected, with nodal attributes. It does not (yet) cover
egocentric designs, snowball sampling, or longitudinal models
(TERGM/STERGM).

Any `ergm` term with fixed coefficients can be part of the
specification, including curved terms such as
`gwesp(0.5, fixed = TRUE)`. Power is computed from the Fisher
information of the model, estimated by simulation, so no ERGM is fitted
to simulated data (see “Method” below).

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

`ergmpow` computes power analytically. It uses the Fisher information of
the ERGM, so it never fits an ERGM to simulated networks.

**1. Information from one network.** In the conditional mode, each
network $i$ has $N_i$ nodes
and is conditioned on its own edge count $m_i$. For the remaining
coefficients, the information at the true $\theta$ is the covariance of
their statistics under the conditional model:

$$
I(\theta \mid N_i, m_i, x_i) = \mathrm{Cov}_\theta\left[s(Y) \mid |Y| = m_i\right]
$$

**2. Average over the prior.** The networks in a study are independent
draws from `net_desc`, so $n$ networks carry $n\,\bar I$ units of
information, where

$$
\bar I = \mathbb{E}_{\text{prior}}\left[I(\theta \mid N, m, x)\right]
$$

$\bar I$ is estimated by Monte Carlo. We draw network setups (size, mean
degree, node attributes) from the prior and simulate from the ERGM at
the fixed $\theta$ for each one. We then take the
covariance of the statistics within each setup and average across
setups.

**3. Power and sample size.** Write $v_k$ for the $k$-th diagonal
element of $\bar I^{-1}$. The Wald test of $H_0: \theta_k = 0$ at level
$\alpha$ has standard error $\mathrm{SE}_k(n) = \sqrt{v_k / n}$, so

$$
\text{power}_k(n) = \Phi\left(\frac{|\theta_k|}{\mathrm{SE}_k(n)} - z_{1-\alpha/2}\right),
\qquad
n^{\ast}_k = \frac{(z_{1-\alpha/2} + z_{\text{power}})^2\, v_k}{\theta_k^2}
$$

The required number of networks is the largest of these,
$\max_k n_k^{\ast}$. Taking $v_k$ from the full inverse, rather than
using $1/\bar I_{kk}$, accounts for correlation between terms. That
correlation (for example between `gwesp` and `kstar`) is what makes some
specifications expensive.

``` mermaid
flowchart LR
  prior((Prior<br>net_desc)) -->|Draw setups| setups[Sizes, densities,<br>attributes]
  spec((Effect<br>sizes θ)) --> sim
  setups --> sim[Simulate<br>ERGM at θ]
  sim -->|Covariance of<br>statistics| info[Average<br>information Ī]
  info -->|Wald, closed form| out[Power curve and<br>required sample size]
```

In the regular ERGM, the default, the networks are not conditioned on
their edge count. The information then also covers the `edges` coefficient, and
inverting the full matrix accounts for estimating it.

**Why this approach.** On a set of 30 simulated study designs, power
from the information matrix had a correlation of 0.994 with empirical
power from fitted ERGMs (mean absolute error 0.020). Each design took
1–4 seconds, against hours of model fitting.

**Known limitation.** Wald asymptotics are weakest when there are few
networks. In our calibration runs, a nominal 5% test rejected a true
null 9.2% of the time with 5 networks, and 5.0% of the time with 15. A
small-sample correction is being developed (see
[\#19](https://github.com/gvegayon/ergmpow/issues/19)).

The simulation and fitting functions (`pow_sim_networks()`, `pow_fit()`,
`pow_empirical()`) remain in the package as a validation tool.
`pow_fit()` fits the regular ERGM with `ergm::ergm()`, and passes any
further arguments to it (for example `control = ergm::control.ergm(...)`).
You can simulate at the predicted sample size and check that realised
power lands on target.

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
