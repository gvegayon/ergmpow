# The power model: architecture and rationale


<!-- Generated using AI (Claude). Not yet reviewed by a human. -->

This note explains how `ergmpow` turns a network prior and a model
specification into a power estimate, why the model is built the way it
is, and what has and has not been implemented. It is written for someone
who needs to change the model, so it records the evidence behind each
decision as well as the decision.

## Status

| Piece | State |
|----|----|
| Simulation of networks from a prior, conditional on density (`pow_sim_networks()`) | Implemented and checked |
| Fitting and empirical power (`pow_fit()`, `pow_empirical()`) | Implemented, with a known problem for some terms (see [the fitting problem](#the-fitting-problem)) |
| Version 0 of the surrogate: fixed term slots, one MLP (`pow_train()`, `pow_predict()`, `pow_calc()`) | Implemented, **overfits** on the small run |
| Analytic power estimate from the information matrix | Prototyped in scratch scripts, **not yet in the package** |
| Version 1: one prediction per term, set encoder, moment and covariance inputs | **Designed, not implemented** |
| Zero-shot prediction for terms never seen in training | Aim, not designed in detail |

## The problem

Power for an ERGM is the probability that the test of a term rejects
$H_0: \theta_k = 0$, in the right direction, given a population of
networks, a model with true effect sizes $\theta$, and a number of
networks $n$. There is no closed form. `pow_empirical()` estimates it by
brute force: for each $n$, simulate $E$ sets of $n$ networks, fit the
model to each set, and count rejections. That costs thousands of ERGM
fits per question, which is hours. The surrogate learns the answer from
a bank of such simulations once, so that a new question is cheap.

## How training data are made

Everything starts from a **prior** over networks (a size distribution, a
density distribution, nodal attributes) and a **specification** (terms
and effect sizes). A network is drawn as follows.

1.  Draw a size, a density and attributes from the prior.
2.  The density fixes the number of edges $m$ of that network.
3.  Start from a random graph with $m$ edges and run MCMC with the
    specification’s $\theta$ as coefficients, with the number of edges
    held fixed (`constraints = ~edges`).

The model for one network is therefore conditional on its edge count:

$$
P(Y = y \mid |y| = m) = \frac{\exp\{\sum_k \theta_k\, s_k(y)\}}
  {\sum_{y' : |y'| = m} \exp\{\sum_k \theta_k\, s_k(y')\}} .
$$

`edges` is not a parameter of this model, which is why it is not in the
term dictionary. A fit then estimates $\theta$ from $n$ such networks,
and the indicator for term $k$ is

$$
\text{reject}_k = \mathbf{1}\{|\hat\theta_k / \widehat{\mathrm{se}}_k| > z_{1-\alpha/2}\}
  \cdot \mathbf{1}\{\mathrm{sign}(\hat\theta_k) = \mathrm{sign}(\theta_k)\},
$$

with the sign condition dropped when $\theta_k = 0$ so that a null
effect gives the nominal type-I error. Power at $n$ is the mean of this
indicator over the $E$ replicates. (Coverage of the confidence interval,
which an earlier README draft used, is not power: it stays near
$1-\alpha$ whatever $n$ is.)

## Version 0: fixed term slots (implemented)

The first surrogate follows the padding idea in the README. A
configuration at a sample size $n$ becomes a vector of 19 numbers:

- directedness (1);
- for each of the six dictionary terms, whether it is present and its
  $\theta$, both zero when absent (12);
- five summaries of the prior: log mean size, coefficient of variation
  of size, log mean density, standard deviation of density, and the
  chance that two nodes agree on the first attribute;
- $\log n$ (1).

After standardising, two hidden layers of 64 ReLU units and a sigmoid
layer give one power per dictionary term (5,830 parameters). Only the
terms in the specification enter the loss, which is binary cross-entropy
against the empirical power, weighted by the number of converged
replicates. Prediction needs no libtorch: the weights are stored as
plain R arrays.

### What happened when it was trained

The `small` preset was run: 30 configurations, 30 replicates each,
sample sizes 5, 10, 15, 20, 30 and 50, so 5,400 fits and 294 (term, $n$)
power estimates. Six configurations were held out.

|  | Cross-entropy on held-out configurations |
|----|----|
| Always predict the mean power | 0.525 |
| Model at its best epoch (epoch 4) | 0.316 |
| Model after 1,000 epochs | 0.909 |

The model learns something, then memorises: training loss falls to 0.153
while validation loss climbs past the constant baseline. With 24
training configurations that is expected. The design has two further
weaknesses.

- The output layer has one unit per dictionary term. Adding a term
  changes the layer, so a trained model cannot be extended.
- Each term is seen in few configurations (`gwesp` in 4 of 30), so there
  is little to learn its behaviour from.

## What the small run taught us

### An analytic estimate carries most of the signal

For maximum likelihood, the covariance of $\hat\theta$ is approximately
the inverse of the Fisher information, and for an exponential family the
information is the covariance of the sufficient statistics under the
model. For one network with a given size, density and attributes, write
$I_i = \mathrm{Cov}_\theta(s(Y)
\mid \text{setup}_i)$. With $n$ independent networks the information
adds, so $I_n \approx n\,\bar I$ where $\bar I$ averages $I_i$ over
setups drawn from the prior. Then

$$
\mathrm{SE}_k = \sqrt{\big[(n\,\bar I)^{-1}\big]_{kk}}, \qquad
\text{power}_k \approx \Phi\!\left(\frac{|\theta_k|}{\mathrm{SE}_k} - z_{1-\alpha/2}\right)
 + \Phi\!\left(-\frac{|\theta_k|}{\mathrm{SE}_k} - z_{1-\alpha/2}\right).
$$

The covariance must be taken **within** a setup. Pooling across setups
would mix the variation from different sizes and densities into the
variance and make the standard errors too small.

The inverse is what accounts for collinearity between terms. Let $R_k^2$
be the share of the variance of $s_k$ explained by the other statistics,
and $\mathrm{VIF}_k = 1/(1 - R_k^2)$. Then

$$
\mathrm{SE}_k^2 = \frac{\mathrm{VIF}_k}{n\,\bar I_{kk}} ,
$$

so a term that the other terms nearly reproduce is hard to estimate
however large its own variance. The off-diagonal entries of $\bar I$,
equivalently the correlations
$\rho_{kj} = \bar I_{kj} / \sqrt{\bar I_{kk}\bar I_{jj}}$, are what set
the VIF.

On the small run this estimate, with no training, gave:

|                                                 | Value                   |
|-------------------------------------------------|-------------------------|
| Correlation with observed power (294 estimates) | 0.915                   |
| Mean absolute error                             | 0.079                   |
| Cross-entropy                                   | 0.283 (constant: 0.609) |

and it was almost exact for `nodematch`, `mutual` and `gwesp` (mean
absolute error below 0.03) but overpredicted power for `gwdsp` (error
0.20) and `kstar2` (0.18). It took one to four seconds per
configuration.

### The fitting problem

The mismatch for `gwdsp` and `kstar2` was traced to the fit, not the
simulator or the optimiser.

- The simulator applies $\theta$ correctly. At the true $\theta$ the
  score (observed minus expected statistic, summed over networks) has
  $z = -0.13$.
- Stochastic approximation and MCMLE return the same estimates, so the
  optimiser is not the cause.
- The fit is far from the truth: for `kstar2`, true $-0.081$, fitted
  $-0.016$ with standard error $0.002$, and the score at the fitted
  value has $z = -17$.
- The cause is that `ergm.multi` fits the networks as one combined
  block-diagonal network, and `constraints = ~edges` fixes the edge
  count of that **whole** network. Simulating from a fitted model moved
  edges between networks: the edge count changed in 149 of 150 networks,
  by up to 105 edges. The simulator holds each network’s own edge count,
  so the fitted model is not the model that generated the data.

Terms whose statistics correlate strongly with the edge count (`gwdsp`,
`kstar2`, and to a lesser degree `kstar3` and `gwesp`) are biased
towards zero with standard errors that are too small. `nodematch` and
`mutual` are barely affected. The `gwdsp` and `kstar` power labels in
the small run are therefore unreliable. This is documented nowhere in
`ergm.multi`; whether it counts as a defect there is a question for its
maintainers, and a minimal reproducible example should come first.
Fixing it in `ergmpow` needs a per-network edge constraint, which has
not been found yet. ergm’s `strat` hint does not do it.

### The simulator’s MCMC length is adequate

The simulator was checked against a long reference. For three
configurations (`kstar2`; `gwdsp` with `nodematch`; `gwesp`), networks
of 40 nodes at density 0.10 were drawn from fresh random starts with
burn-in from 1,000 to 500,000 steps (300 networks each) and compared
with 150 networks at 3,000,000 steps. There was no trend with burn-in in
the mean or the variance, and a 1,000-step burn-in was as good as a
500,000-step one. At ergm’s default thinning interval of 1,024 the
effective sample size was at least 2,000 of 2,000 draws. This covers one
network size and density and only the simulator; the fit’s own MCMC
settings were not tested.

## Version 1: one prediction per term (designed)

The lessons above set the design.

- **Predict one term at a time.** A model with two terms is two passes
  with the roles of focal and other term swapped, sharing weights.
- **Describe terms by what they do, not by a slot.** Each term enters as
  a row holding its effect size and the moments of its statistic, so a
  new term is a new row and not a new output unit. This is also the path
  to zero-shot prediction.
- **Give the network the physics.** The analytic
  $\theta_k/\mathrm{SE}_k$ and the VIF are inputs, so the network only
  has to learn the corrections where the asymptotic theory fails, such
  as unstable fits.
- **Compute the descriptors from the user’s own inputs.** Users give a
  prior, a specification and $n$. The moments, covariances and
  information matrix are computed inside the prediction function by
  simulating from the prior with the specified $\theta$, the same
  generator the fits use. Training uses the same code, or the model
  would see a different input distribution at prediction time.

``` mermaid
flowchart LR
  subgraph In[Inputs for one focal term k]
    A["1. theta_k"]
    B["2. moments of s_k<br>mean, var, skew, kurt"]
    C["3. each other term j:<br>theta_j, moments of s_j,<br>cov and corr with s_k"]
    D["4. prior summary:<br>moments of network statistics,<br>including size and density"]
    E["5. log n, theta_k / SE_k, VIF_k"]
  end
  A & B --> T[Target encoder]
  C --> S["Set encoder<br>shared row MLP + attention pooling"]
  D --> P[Prior encoder]
  T & S & P & E --> H[Concatenate, MLP head, sigmoid]
  H --> O[Power of term k at n]
```

The inputs, in the order of the figure:

1.  The focal term’s effect size, with its parameters and attribute (for
    example the decay of `gwesp`).
2.  The mean, variance, skewness and kurtosis of the focal statistic
    under the specified model.
3.  A set of rows, one per other term, each with that term’s effect size
    and moments **and its covariance and correlation with the focal
    statistic**. Terms in an ERGM are often highly collinear, and these
    entries are what determine how much the other terms inflate the
    standard error. A set encoder (a shared row MLP followed by
    attention pooling) replaces padding: order does not matter and the
    number of terms can vary.
4.  Moments of network statistics under the prior, such as density,
    triangles and degree, together with the size distribution.
5.  $\log n$, the analytic $\theta_k/\mathrm{SE}_k$ and the VIF.

### How it will be validated

- The analytic estimate is the number to beat. A learned model that does
  not improve on it is not worth its cost.
- Hold out whole **terms**, not only configurations, since generalising
  to new terms is the point.
- Keep the fixed-slot model as a reference.

### Extending to new terms

First target: fine-tuning. Simulate training data for the new term and
fine-tune the trained model, with no retraining from scratch and no slot
limit. Longer term: zero-shot, predicting power for a term never seen in
training from its descriptor rows alone. That depends on the descriptors
capturing what makes a term easy or hard to detect, and it needs
held-out terms to validate.

## Open issues

1.  **Fix the per-network edge constraint in the fit**, and regenerate
    the training labels for the edge-sensitive terms. Until then,
    empirical power for `gwdsp` and `kstar` terms should not be trusted.
2.  **Move the analytic estimate into the package** and test it against
    `pow_empirical()` on a case that is cheap for both.
3.  **Vary attribute composition in the training design.** Every
    configuration currently has one binary attribute with probability
    0.5, so the model cannot learn how `nodematch` power depends on
    group balance.
4.  **More configurations.** Thirty is too few. The `full` preset has
    150 and costs roughly 65 hours of fitting.
5.  Check the fit’s own MCMC settings, which the simulator check did not
    cover.
