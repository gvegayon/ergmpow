<!-- Generated using AI (Claude). Not yet reviewed by a human. -->

# A surrogate power model, and inverting it for sample size

*Design note. Not implemented — `ergmpow` v1 learns the direct map. This records
the alternative, why it is attractive, and what it would cost.*

## The two framings

`ergmpow` as built learns the map the README specifies:

```
{graph embedding, suff-stat embedding, θ, d, target power p}  →  n*
```

The alternative is to learn the *forward* relationship and invert it at
prediction time:

```
{graph embedding, suff-stat embedding, θ, d, n}  →  power
                                                     ↓
                        n* = argmin_n ( p_target − p̂(n) )²
```

This is the same move as surrogate-based inference generally: rather than
learning the inverse of a noisy, many-to-one relationship from single
observations, learn the forward simulator — which is what the data actually
records — and invert a smooth surrogate. It is the framing behind amortized
simulation-based inference, and the reason it is worth writing down is that the
simulator here *already* produces forward observations. Every design point
yields a set of `(n, p̂)` pairs. The direct map throws most of that structure
away by collapsing each curve to one required-sample-size label per target.

## Why the forward direction is the easier thing to learn

Three reasons, in rough order of importance.

**The label is what was measured.** A replicate either rejects or it does not.
Aggregated over `E` replicates, a design point yields `r` rejections out of `E`
— a binomial observation with known precision. The forward model can be fitted
with exactly that likelihood:

```
loss = − [ r · log π̂  +  (E − r) · log(1 − π̂) ]
```

Nothing is invented and nothing is discarded. Compare the direct map, which must
first invert the empirical curve to manufacture an `n*` label, and then handle
the fact that a large share of design points never cross the target inside the
grid at all. `ergmpow` handles that with interval-censored labels, and it works,
but it is machinery that exists only because the target was inverted.

**Noise is handled correctly by construction.** With `E = 30` replicates the
standard error on a power estimate near 0.8 is about 0.073. Under the binomial
likelihood that imprecision is *in the loss*: a point estimated from few
replicates contributes proportionally less. Under the direct map, that same
noise has already been baked into the label by the time the network sees it, and
the model has no way to know which labels were well determined.

**Budget can shift from replicates to configurations.** Because the forward
model pools information across design points, `E` can be small — even 10–15 —
and the budget spent on more configurations instead. For a fixed number of
fits this is a strictly better trade whenever the surrogate is smooth in the
design, which it should be. The direct map cannot make that trade: it needs each
individual curve estimated well enough to invert.

## The analytic head

The forward direction admits a parameterization that the inverse direction does
not, and this is the part most worth trying.

For a Wald test of `H₀: θ_k = 0` at level α, power is

```
power_k(n) = Φ( |θ_k| · κ_k · √n  −  z_{1−α/2} )
```

where `κ_k` is the per-network information rate for coefficient `k` — how much
the standard error shrinks per network added. Everything about the design, the
size distribution, the density, the other terms in the model, and the network
structure enters *only* through `κ_k`.

So let the transformer predict `log κ_k` — one positive scalar per term — and
let the analytic form supply the rest. Four things follow immediately:

1. **Monotonicity in `n` is structural.** Φ is increasing and `√n` is
   increasing, so no penalty, no constrained head, no post-hoc check.
2. **The inversion is closed form.** No `argmin`, no grid search:
   ```
   n* = ( (z_{1−α/2} + z_power) / (|θ_k| · κ_k) )²
   ```
3. **Extreme data efficiency.** The network predicts one scalar per
   (design, term) instead of a whole surface. Given how few configurations a
   realistic simulation budget buys — 30 for `small`, 150 for `full` — this is
   not a minor consideration.
4. **Uncertainty comes free.** The binomial likelihood gives a posterior over
   `κ_k` directly; a credible interval on `n*` follows from transforming it.

A finite-sample correction keeps the form honest at small `n`, where Wald
asymptotics are weakest:

```
power_k(n) = Φ( |θ_k| · κ_k · √(max(n − n₀_k, ε))  −  z_{1−α/2} )
```

with `n₀_k ≥ 0` learned and regularized toward zero. Still monotone, still
invertible in closed form.

## Where it would break

The analytic head assumes Wald asymptotics, and those are worst exactly where
power questions matter most: few networks, and dyad-dependent terms.

This is not hypothetical. `ergmpow`'s own null calibration measured a rejection
rate of **0.092 at n = 5** against a nominal 0.05 (95% CI [0.047, 0.158]), with
coverage of 0.908 rather than 0.95 — while at n = 15 the same check gave 0.050
and 0.950. The Wald approximation is visibly degrading by five networks. A
surrogate that *assumes* the Wald form would inherit that error as
model misspecification rather than measuring it, and the `n₀_k` offset would end
up absorbing a bias it was not designed for.

The free-form fallback — predict power from `(design, n)` with an MLP and a
monotonicity penalty — avoids the assumption but gives up the closed-form
inversion, the data efficiency, and the structural monotonicity. It is the
middle option, and probably the honest one if the analytic head is found
wanting.

Two smaller caveats. Power is not *exactly* monotone in `n` when the size
distribution is heterogeneous, since adding a network can add a small one;
the surrogate smooths over this, which is likely a feature. And `κ_k` is not
independent across terms in a correlated specification — a per-term scalar
ignores the covariance structure that makes `gwesp` and `kstar2` hard to
separate. A full-information version would predict a Cholesky factor rather
than a vector of scalars, at the cost of an output that grows quadratically in
the number of terms.

## Comparing them

Both framings consume the same simulated corpus, which makes a clean comparison
cheap — the expensive half of the work is already done and cached. What would
settle it:

- **Held-out configurations**, split by configuration, never by row.
- **Realised power at the predicted `n`.** Not MAE on `log n*`, which rewards
  getting easy saturated cases right. Take `n̂`, simulate at it, and measure
  whether power actually lands on target. This is the only metric that answers
  the question the user asked.
- **A closed-form Wald baseline** from a single pilot fit. For dyad-independent
  terms (`edges`, `nodematch`) the analytic answer is very nearly exact, so any
  learned model that cannot match it there has a problem. This baseline exists
  in `ergmpow` as a test helper.
- **Calibration across the power range**, not just at 0.8. A model that is right
  at 0.8 and wrong at 0.95 is not much use for study design, and the direct map
  is more exposed here because the highest targets are where right-censoring
  concentrates.

My expectation: the analytic-head surrogate wins comfortably at the sample sizes
where the Wald approximation holds (n ≳ 15) and needs the `n₀_k` correction to
stay honest below that. The direct map's advantage is that it makes no
distributional assumption at all — it is simply regression onto a censored
label — which is worth something precisely in the small-`n` regime where the
analytic form is shakiest.
