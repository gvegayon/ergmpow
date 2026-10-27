<!-- Generated using AI (Claude). Not yet reviewed by a human. -->

# Power for the number of nodes

Status: plan and analysis only. Nothing in `R/` changes in this PR.

## Motivation

`ergmpow` answers one design question: **how many networks** of a given kind
are needed to detect an effect. Many studies cannot add networks. They observe
one school, one organisation or one village, and the only thing they control is
**how many people to enrol**. Others have a fixed number of sites and choose how
many people to sample at each. For both, the question is the number of nodes.

The information matrix answers this as well. Today the information of $n$
networks is $n \bar I$, and the required $n$ comes in closed form. If we let the
information depend on the network size, $\bar I(N)$, the same Wald argument
gives the required $N$. Nothing has to be fitted, as now.

The difference is that $n \mapsto n\bar I$ is linear by construction, while
$N \mapsto \bar I(N)$ is not, and its shape depends on the term. That is the
main finding below, and most of the design follows from it.

## The calculation

Take $n$ networks, each with exactly $N$ nodes, drawn from the prior with its
size fixed at $N$. Their total information is $n\,\bar I(N)$, where

$$
\bar I(N) = \mathbb{E}_{\text{prior} \mid \text{size} = N}
  \big[\mathrm{Cov}_\theta\, s(Y)\big]
$$

is what `pow_information()` already estimates when the prior has
`size ~ N`. Let $v_k(N) = [\bar I(N)^{-1}]_{kk}$. In the calibrated mode, the
full inverse already accounts for the edges nuisance. The Wald test for term
$k$ then has power

$$
\mathrm{power}_k(N, n) = \Phi\!\left(|\theta_k| \sqrt{n / v_k(N)} - z_{1-\alpha/2}\right),
$$

and the smallest size that reaches a power $p$ with $n$ networks is

$$
N^*_k = \min\Big\{ N : v_k(N) \le \frac{n\,\theta_k^2}{(z_{1-\alpha/2} + z_p)^2} \Big\}.
$$

`pow_calc()` today solves the same inequality for $n$ at a fixed size
distribution. It has a closed-form answer because $v_k / n$ is explicit in
$n$. Here $v_k(N)$ is only known at the sizes we simulate, so we have to
interpolate between them and invert.

With the same grid, the trade-off between the two is free:
$n^*_k(N) = (z_{1-\alpha/2} + z_p)^2\, v_k(N) / \theta_k^2$ at every size on
the grid. That is the curve a PI with a budget wants to see.

## What the simulation shows

`design/scripts/network-size-scaling.R` estimates $v_k(N)$ for one network of
exactly $N$ nodes, with mean degree 4 and a binary attribute with $p = 0.5$.
If information grew in proportion to $N$, $v_k$ would halve each time $N$
doubles.

**Undirected, `0.5 * nodematch('g') + 0.5 * gwesp(0.5, fixed = TRUE)`.**

| $N$ | nodematch, conditional | gwesp, conditional | nodematch, calibrated | gwesp, calibrated |
|---:|---:|---:|---:|---:|
| 25  | 0.0859 | 0.0387 | 0.0802 | 0.0319 |
| 50  | 0.0343 | 0.0138 | 0.0389 | 0.0138 |
| 100 | 0.0193 | 0.0073 | 0.0199 | 0.0066 |
| 200 | 0.0090 | 0.0043 | 0.0112 | 0.0043 |
| 400 | 0.0053 | 0.0036 | 0.0058 | 0.0030 |

With chains scaled to the size (burn-in $400N$, interval $4N$), conditional
mode:

| $N$ | nodematch | gwesp |
|---:|---:|---:|
| 100 | 0.0180 | 0.0070 |
| 200 | 0.0095 | 0.0051 |
| 400 | 0.0054 | 0.0033 |
| 800 | 0.0027 | 0.0027 |

**Directed, `1 * mutual`.**

| $N$ | conditional | calibrated |
|---:|---:|---:|
| 25  | 0.140 | 0.134 |
| 50  | 0.078 | 0.092 |
| 100 | 0.060 | 0.067 |
| 200 | 0.060 | 0.057 |
| 400 | 0.057 | 0.071 |

Write $v_k(N) \approx c_k N^{-b_k}$, so $b_k$ is the rate at which
information grows with size:

- **nodematch, $b \approx 1$.** A dyad-independent term in a network with a
  fixed mean degree gains information in proportion to the number of edges,
  which is proportional to $N$. Doubling the effect size cuts the required
  $N$ by four.
- **gwesp, $b$ falls from about 1 to about 0.3** over the range. With a fixed
  mean degree and a fixed coefficient, the chance that a given open two-path
  closes falls like $1/N$, so the number of triangles, and the information
  about them, grows more slowly than the network. At $b = 0.45$ (the average
  over 100--800 nodes), halving the effect size multiplies the required $N$ by
  about $2^{2/0.45} \approx 22$.
- **mutual, $b \approx 0$ beyond about 100 nodes.** For the same reason, the
  number of reciprocated ties stays bounded as the network grows. **No number of
  nodes detects a mutuality effect that is not already detectable at about 100
  nodes**; only more networks do. This is the effective-sample-size result of
  Krivitsky and Kolaczyk (2015), and it is not an artefact of the simulation:
  it holds in both modes and with longer chains.

The two modes agree to Monte Carlo error. The calibrated mode with
`edges_logn ~ -1` is built to keep the mean degree constant across sizes, which
is the same regime as the conditional mode.

### Consequences for the design

1. **No parametric shortcut.** Assuming $\bar I(N) \propto N$, which would be
   the analogue of today's $n\bar I$, overstates the power for gwesp by an
   order of magnitude at large $N$, and promises power for mutual that no size
   can deliver. $\bar I(N)$ has to be simulated on a grid of sizes.
2. **No extrapolation beyond the grid.** The growth rate changes within the
   range we looked at. An $N^*$ above the largest simulated size is reported as
   such, not extrapolated.
3. **Report the growth rate.** The local slope $b_k$ at $N^*$ tells the user
   whether more nodes are a realistic lever. A slope near zero at the top of
   the grid becomes an explicit message: this term needs more networks, not
   larger ones.
4. **The size of the effect is defined at a size.** In a dyad-dependent ERGM a
   fixed $\theta$ does not mean the same thing at every $N$ (Shalizi and
   Rinaldo, 2013). The mean degree is held fixed by the prior, and the
   calibrated mode adjusts edges for size, but nothing adjusts mutual or gwesp.
   The documentation has to say that the effect sizes are taken to hold at
   every size on the grid, and that this is an assumption about the
   population, not a property of the model.

## Proposed interface

The design formula and `pow_information()` stay as they are. One new function
estimates the information on a grid of sizes, and `pow_calc()` and
`pow_curve()` accept its result.

```r
prior <- pow_net_prior(
  size           ~ uniform(20, 40),   # ignored: the grid sets the size
  mean_degree    ~ uniform(3, 5),
  node('gender') ~ bernoulli(p = 0.5)
)

grid <- pow_size_information(
  prior ~ 0.5 * nodematch('gender') + 0.5 * gwesp(0.5, fixed = TRUE),
  sizes = c(50, 100, 200, 400, 800)
)

# Smallest network that gives 80% power, for one network and for three.
pow_calc(grid, pow = 0.8, networks = 1)
pow_calc(grid, pow = 0.8, networks = 3)

# Required number of networks at each size on the grid: the trade-off.
pow_calc(grid, pow = 0.8, networks = NULL)

# Power as a function of size, for two networks.
pow_curve(grid, size = seq(50, 800, by = 50), networks = 2)
```

### `pow_size_information(x, sizes, ...)`

- `x` is a design formula, `prior ~ effect sizes`, as for `pow_calc()`.
- For each size $N_g$, it replaces the prior's size distribution with
  `constant(N_g)` and calls `pow_information()`. In the calibrated mode, it
  calibrates the edges coefficient at each size, so that every grid point hits
  the target mean degree. With `edges_logn ~ -1` the calibrated coefficient
  should hardly move across sizes, and the object keeps the calibrations so
  this can be checked.
- It uses the same seed at every size (common random numbers), so the noise in
  $v_k(N)$ is correlated across sizes and the curve is smoother than
  independent estimates would be.
- It scales the MCMC burn-in and interval with $N$ by default. A fixed burn-in
  of 20,000 is ample at 30 nodes and too short at 800.
- With the size fixed, setups differ only in their attributes and mean
  degree, so the default can use fewer setups and more draws per setup than
  `pow_information()` does.
- A size at which simulation fails, or at which calibration finds the model
  collapsing, is recorded and dropped from the grid, not fatal. The print
  method lists those sizes, since a model that degenerates at large $N$ is
  itself worth knowing.
- It returns an object of class `pow_size_information`: the sizes, one
  `pow_information` per size, the prior and the specification.

### `pow_calc()` on a size grid

- New argument `networks`, default 1. It is used only with a size grid. The
  same argument on a `pow_information` object is an error that points to
  `pow_size_information()`.
- Per term, $\log v_k$ is interpolated linearly in $\log N$ between grid
  points. Before interpolating, the sequence is forced to be non-increasing
  (running minimum): more nodes can't lose information, so an increase is Monte
  Carlo noise. The result is solved for $N^*_k$ and rounded up.
- Returned columns: `term`, `theta`, `power`, `networks`, `size` (the
  required $N$, or `Inf`), `size_mcse`, `growth` (the local slope $b_k$),
  `binding` (the term that sets the size), and `in_grid`.
- `size_mcse` comes from the jackknife over setups that `pow_calc()` already
  uses, run at the two grid points around $N^*_k$ and carried through the
  interpolation.
- When $N^*_k$ is above the grid, `size` is `Inf` and `in_grid` is `FALSE`.
  The message says which term failed and gives the slope at the top of the
  grid. A slope near zero gets the "this needs more networks" message.
  Otherwise the user is told to extend the grid.
- With `networks = NULL`, it returns the required number of networks at every
  grid size instead: one row per (term, size), in the same format as
  `pow_calc()` on a `pow_information`.

### `pow_curve()` on a size grid

It takes `size` (a vector, within the grid) and `networks`, and returns power
by term and size from the same interpolation.

### Alternatives considered

- **A `solve_for = c("networks", "size")` argument on `pow_calc()`.** It
  would still need a grid of information estimates and somewhere to keep them,
  so it only hides `pow_size_information()` behind a flag, and recomputes the
  grid on every call.
- **A placeholder in the prior, `size ~ N`.** It reads well, but it puts a
  design variable into an object that describes the population, and every other
  function that takes a prior would have to reject it.
- **Bisection on $N$, simulating at each step.** It is no cheaper than a grid,
  and it is noisier: successive steps compare independent Monte Carlo
  estimates, and the grid also gives the trade-off curve for free.
- **A parametric fit, $v_k = c_k N^{-b_k}$, over the whole grid.** It is
  smoother, but the gwesp results show that $b_k$ changes within the range. A
  local log-log interpolation keeps that change.
- **Scaling the prior's size distribution** (all networks between $0.8N$ and
  $1.2N$, say) rather than fixing it. This is more realistic for multi-site
  studies. It is a natural extension, since only the way the prior is
  overridden changes, but it is left out of the first version.

## Statistical caveats for the documentation

1. **The asymptotics for one network.** With $n = 1$, the Wald test is
   justified only as $N$ grows. That is not guaranteed for dyad-dependent ERGMs,
   whose MLEs need not be consistent in general (Shalizi and Rinaldo, 2013).
   The calculation gives the standard error `ergm` would report at that size.
   That is the quantity applied researchers test with, but the empirical check
   below is what tells us whether the power it implies is real.
2. **What "the effect size" means across sizes.** See point 4 of the
   consequences. A possible extension is a size adjustment for other terms, as
   `edges_logn` does for edges, for example a $\log N$ offset on mutual
   (Krivitsky and Kolaczyk, 2015). That changes the model and belongs in its
   own design, but this plan should not rule it out.
3. **Composition held fixed.** The attribute distributions and the mean degree
   are the same at every size. A study that grows by adding a different kind of
   node is not described by this.
4. **Degeneracy at large $N$.** Conditioning on the edge count protects the
   conditional mode. In the calibrated mode, calibration fails at a size where
   the model collapses, and that size drops out of the grid with a message (see
   above).
5. **Sampling nodes from a larger network.** Enrolling $N$ people from a larger
   population gives an ego-centred or induced-subgraph sample, not a complete
   network of size $N$. This plan assumes the $N$ nodes are the whole network.
   A sampling design is a different model.

## Validation

No new code is needed: `pow_empirical()` already accepts a prior with
`size ~ N` and `n_grid = 1`. (Check first that `pow_fit()` behaves with a
single network.) A slow test, run with `ERGMPOW_RUN_SLOW_TESTS=true` like the
existing calibration checks, will:

- in the conditional mode, with nodematch, take $N \in \{50, 100, 200\}$ and
  $n = 1$, and check that the empirical power from `pow_empirical()` is within
  Monte Carlo error of `pow_curve()` on the size grid;
- do the same with gwesp at sizes where $b$ is clearly below 1, to check the
  sublinear growth and not just the linear case;
- check that mutual's empirical power stops growing with $N$.

The calibrated mode follows once `pow_empirical()` supports it (step 6 of
`design/calibrated-mean-degree.md`).

## Steps

1. **Prototype (this PR).** The scaling study and this plan. Agree on the
   interface and the open questions below.
2. **`R/information.R`.**
   - Add `pow_size_information()` and its print method.
   - Move the jackknife and the $n^*$ formula out of `pow_calc()` into
     internal helpers, so that both the networks and the size calculations use
     them.
   - Add the size branch to `pow_calc()` and `pow_curve()`.
   - Add an internal helper that overrides a prior's size with
     `constant(N)`. `pow_sig()` already includes the size, so cache keys stay
     correct.
3. **MCMC scaling.** Default burn-in and interval as functions of $N$ (or of
   the expected edge count) inside `pow_size_information()`. The defaults of
   `pow_information()` stay as they are.
4. **Tests (`inst/tinytest/test_size.R`), end-to-end through exported
   functions only.** Check that:
   - `pow_calc()` on a grid returns a size, and the size grows with the target
     power;
   - a larger effect needs fewer nodes, and more networks need fewer nodes;
   - a mutual-only directed design returns `Inf` with the "more networks"
     message;
   - `networks = NULL` gives the trade-off table;
   - `networks` on a `pow_information` object is an error.
   The slow validation goes in a separate file, gated as above.
5. **Documentation.**
   - Roxygen for the new function, with the caveats above.
   - Add the new topic to `_pkgdown.yml`.
   - Add a README section, "How many nodes?", and an entry in `NEWS.md`.
   - Update the `DESCRIPTION` Description field, which today says the package
     estimates "the number of networks".
   - `DESCRIPTION` is at 0.1.0, which is not released, so no version bump is
     needed.
6. **Follow-ups, not in the first PR.** Size distributions scaled by the
   design instead of fixed. Size adjustments for terms other than edges. A cost
   model that picks $(n, N)$ to minimise cost subject to power.

## Open questions

1. **The name.** `pow_size_information()`, or `pow_information(..., sizes =)`
   returning a different class? The separate function keeps
   `pow_information()`'s return type stable.
2. **Default grid.** Require `sizes`, or default to a doubling sequence around
   the prior's median size? Requiring it is more honest, since the answer is
   only as good as the range.
3. **One `pow_calc()` or two functions?** Returning `size` from one method
   and `n` from the other is natural to read, but it means the output columns
   depend on the input class.
4. **Calibration across sizes.** Calibrate the edges coefficient at each size
   (proposed), or once over the pooled grid, so that $\theta_e$ is the same
   population parameter everywhere? Calibrating at each size hits the
   user's mean degree exactly. Calibrating once is closer to how the pooled
   model would be fitted.

## References

- Krivitsky PN, Handcock MS, Morris M (2011). Adjusting for network size and
  composition effects in exponential-family random graph models. *Statistical
  Methodology* 8(4), 319--339.
- Krivitsky PN, Kolaczyk ED (2015). On the question of effective sample size in
  network modeling: an asymptotic inquiry. *Statistical Science* 30(2),
  184--198.
- Shalizi CR, Rinaldo A (2013). Consistency under sampling of exponential
  random graph models. *Annals of Statistics* 41(2), 508--535.
