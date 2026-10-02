<!-- Generated using AI (Claude). Not yet reviewed by a human. -->

# ergmpow 0.0.0.9000

## New features

* **A power model.** `pow_training_data()` runs the simulations of a training
  design, `pow_train()` fits a small network (libtorch) to the resulting power
  curves, `pow_predict()` gives the predicted power of each term at any number
  of networks, and `pow_calc()` returns the smallest number of networks that
  reaches a target power. A trained model is plain R data, so it can be saved
  with `saveRDS()` and used without libtorch. This first version summarises the
  prior with a few numbers; the graph and sufficient-statistic embeddings in
  the README are not implemented yet.
* `data-raw/01-generate-training-data.R` generates empirical-power training data
  for a preset, resuming from the fit cache if interrupted.
* `pow_control()` supplies the default `ergm` control, with `MCMLE.maxit` capped
  at 10 and `parallel = 0`.
* `pow_fit()` has a hard `timeout` (default 120 s): the model is estimated in a
  separate R session, which is killed when the time is up, so one model that will
  not converge cannot stall a run. Fits with implausible coefficients
  (`|estimate| >= 30`) count as not converged. `pow_empirical()` does not fit
  samples that are still degenerate after redrawing.
* `pow_empirical()` takes a `cl` argument: a cluster from
  `parallel::makeCluster()` to run the replicates on, for instance on an HPC
  system. Results do not depend on the number of workers. Without it, replicates
  run in forked processes as before.
* `pow_training_design()` draws terms from one clustering family per
  configuration, with at most one geometrically weighted term (`gwesp` or
  `gwdsp`, never both) or the two stars, and the star and `gwesp`/`gwdsp`
  effect-size ranges are narrowed, because positive values and mixed families
  make fits slow and unreliable even with the edge count fixed.
* `pow_spec()` constructs a model specification from a one-sided formula, e.g.
  `~ 2 * mutual + 1 * nodematch('gender')`. Public entry point for code that
  calls `pow_sim_networks()`, `pow_fit()` or `pow_empirical()` directly.
* **Models condition on density.** `pow_sim_networks()` draws a density for each
  network from the prior, which fixes its number of edges, and simulates an ERGM
  conditional on that edge count (`constraints = ~edges`). The density prior is
  therefore respected exactly, and edge-count degeneracy cannot occur.
  `pow_fit()` fits the matching conditional model through `ergm.multi` and
  returns tidied coefficients with Wald tests against the true values.
* `edges` and the size-adjusted `edges_logn` are not model terms and cannot be
  given an effect size: under the edge-count constraint they are not
  identifiable. `pow_spec()` explains this when asked for one. The term
  dictionary has six slots and version `"2"`.
* The formulas in `pow_net_prior()` can now use arithmetic and `c()`, so
  `normal(-1, 2)`, `uniform(1/10, 1/5)` and `categorical(c(0.5, 0.3, 0.2))` work.
  Previously every one of them failed with "could not find function", which made
  `categorical()` unusable.
* `pow_sim_networks()` and `pow_empirical()` stop with an actionable error when
  the prior and the specification disagree on `directed`, instead of failing
  every fit inside `ergm`.
* `pow_empirical()` estimates empirical power per term over a grid of sample
  sizes, in parallel and backed by a file cache so interrupted runs resume.
* `pow_training_design()` and `pow_preset()` sample the training space.
* `pow_net_prior()` describes the population of networks being sampled from,
  using a formula DSL (`size ~ uniform(20, 100)`, `node('gender') ~ bernoulli(0.5)`).
* `pow_terms()` exposes the fixed dictionary of ERGM terms the model is trained
  over, together with the effect-size ranges used when generating training data.
* Internal machinery for parsing effect-size specifications such as
  `2 * mutual + 1 * nodematch('gender')`, padding them against the dictionary,
  and turning them into `ergm.multi` formulas.
* Initial package scaffolding: `DESCRIPTION`, MIT license, roxygen2-based
  documentation, `pkgdown` configuration, and a `Makefile` wrapping the usual
  `devtools` targets.
* Continuous integration via GitHub Actions: `R-CMD-check` on Ubuntu, macOS and
  Windows, plus a `pkgdown` job that builds the website and deploys it to
  GitHub Pages.
