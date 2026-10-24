<!-- Generated using AI (Claude). Not yet reviewed by a human. -->

# Calibrated mean degree: unconditional power without a fixed edge count

Status: first PR implements steps 1-5 and 7. Step 6, the validation path through
`pow_empirical()`, comes in a second PR.

## Motivation

Until now `ergmpow` conditioned every network on its own edge count. The
mean-degree prior sets each network's number of edges, and simulation and the
information matrix both use `constraints = ~edges`. That makes the method robust
to degeneracy. But it means effects are read *given the number of edges*, and
an analyst who fits an ordinary (unconditional) ERGM is not fitting that model.

This adds a second mode that follows the literature on networks of different
sizes (Krivitsky, Handcock and Morris, 2011). Networks are simulated
unconditionally, the edges coefficient is calibrated to a target mean degree, and
the edges coefficient is adjusted for network size by a fixed `edges × log(n)`
coefficient.

The target is the **mean degree, not the density**. When network sizes differ a
lot, density is not comparable across networks, and mean degree is. With the
usual offset of -1 the model also keeps the expected mean degree roughly
constant across sizes, so a single target makes sense.

## The model

Network $i$ has $N_i$ nodes and is drawn from

$$
P(Y_i = y) \propto \exp\{(\theta_e + \beta \log N_i)\,\mathrm{edges}(y) + \theta^\top s(y)\}.
$$

- $\beta$ is the `edges_logn` coefficient. It is fixed and deterministic, -1 by
  convention, and the user can change it.
- $\theta_e$ is the edges coefficient. The user does not give it: it is
  calibrated so that the mean degree, averaged over the prior, equals the target
  $k^*$.
- $\theta$ holds the effect sizes from `pow_spec()`, as before.

No new `ergm` term is needed. Network $i$ is simulated with an `edges`
coefficient of $\theta_e + \beta \log N_i$.

## Decisions

| Question | Decision |
|---|---|
| Replace the conditional mode? | No. Both modes are kept, and the prior picks one. |
| How does the prior select the mode? | The presence of `edges_logn ~ <value>` selects the calibrated mode. Without it, `mean_degree ~ <distribution>` keeps the conditional mode. |
| What is the target? | The mean degree, as a **scalar** (`mean_degree ~ 3`). In calibrated mode a distribution is an error. |
| Where does $\beta$ live? | In the prior, as `edges_logn ~ -1`. Like the other priors it describes the population of networks, but it is fixed rather than random. |
| Density? | Still rejected. |

```r
pow_net_prior(
  size           ~ uniform(20, 80),
  mean_degree    ~ 3,
  edges_logn     ~ -1,
  node('gender') ~ bernoulli(p = 0.5)
)
```

## Steps

1. **Prior (`R/prior.R`).**
   - Accept numeric constants on the right-hand side (`~ 3` means `constant(3)`).
   - Accept `edges_logn`.
   - In calibrated mode, require a scalar `mean_degree`.
   - Store `edges_logn`, which is `NULL` in conditional mode, show the mode in
     `print()`, and include `edges_logn` in the cache signature.
2. **Calibration (exported `pow_calibrate(prior, spec, ...)`).**
   - Draw $J$ setups (size, attributes and starting graph) once, and reuse them,
     with the same random-number state, in every iteration (common random
     numbers).
   - Start from the Bernoulli solution, a root of
     $\frac1J\sum_j (N_j - 1)\,\mathrm{expit}(\theta_e + \beta\log N_j) = k^*$.
   - At each iteration:
     - simulate every setup under the full model, since terms such as `gwesp`
       shift the mean degree;
     - compute $\bar k$;
     - take a capped Newton step
       $\theta_e \leftarrow \theta_e + (k^* - \bar k) / \frac1J\sum_j c\,\mathrm{Var}_j(\mathrm{edges})/N_j$,
       with $c = 2$ for undirected and $c = 1$ for directed networks.
   - Stop when $|\bar k - k^*| / k^* <$ `tol`.
   - Stop with an actionable error when `max_iter` is reached, or when the
     simulated networks collapse towards complete graphs (degeneracy).
3. **Information (`pow_information()`).**
   - In calibrated mode, calibrate first, or accept a `calibration` from
     `pow_calibrate()`.
   - Then simulate fresh setups without the edge constraint, with `edges` as an
     extra statistic.
   - Store the calibration and the realized mean degree.
4. **Power (`pow_calc()`, `pow_curve()`).**
   - $\theta_e$ is a nuisance parameter. The full inverse of the information
     (a Schur complement) already accounts for it.
   - Only the specification's terms are reported.
   - The implied analysis is a pooled ERGM with a shared $\theta_e$, the
     $\beta \log n$ offset, and shared $\theta$.
5. **Specification (`R/spec.R`).** `edges` and `edges_logn` stay rejected, with
   messages that cover both modes.
6. **Validation path (second PR).**
   - Unconditional `pow_sim_networks()` and `pow_fit()`, the fit with a shared
     edges coefficient plus the $\beta \log N_i$ offset.
   - `pow_empirical()` in calibrated mode.
   - A slow test comparing empirical with analytic power.
   - Until then these functions stop with a clear error in calibrated mode.
7. **Tests and documentation.**
   - tinytest integration tests: priors in each mode, errors for a non-scalar
     target, calibration hitting the target with and without `gwesp`, $\beta$
     changing $\theta_e$, and `pow_calc()` reporting no `edges` row.
   - `_pkgdown.yml` entry, NEWS, and roxygen text.
