<!-- Generated using AI (Claude). Not yet reviewed by a human. -->

# ergmpow 0.0.0.9000

## Documentation

* `notes/surrogate-power-model.md` records the surrogate-and-invert alternative
  to the direct mapping: learning `n -> power` and solving
  `n* = argmin_n (p_target - p(n))^2`, the analytic Wald head that makes that
  inversion closed-form and monotone by construction, and where the approach
  would break.

## New features

* `pow_calc()` is the user-facing calculator: given a network prior and a set of
  effect sizes, it reports the number of networks required per term at each
  target power, flags the binding term, and warns when the question falls
  outside the model's training range.
* `pow_save_model()` and `pow_load_model()` persist a trained model.
* `pow_train()` trains the neural power model: a transformer over model-term
  tokens, a DeepSets encoder over the network sample, and a head that emits the
  whole required-sample-size curve as cumulative positive increments, so the
  answer is monotone in target power by construction.
* Interval-censored labels built by inverting the empirical power curve, so that
  configurations already powered at the smallest sample size, or never powered
  at the largest, contribute a one-sided bound instead of an invented number.
* `pow_features()` reduces a sample of networks to a fixed-width matrix of
  structural probe statistics, serving both the graph-embedding and
  sufficient-statistic branches of the architecture.
* `data-raw/01-generate-training-data.R` generates empirical-power training data
  for a preset, resuming from the fit cache if interrupted.
* `pow_control()` supplies the default `ergm` control, with `MCMLE.maxit` capped
  at 10 and `parallel = 0`.
* `pow_calibrate_edges()` brings the realised density of simulated networks back
  onto the density prior, which the other model terms otherwise pull it away from.
* `pow_spec()` constructs a model specification from a one-sided formula, e.g.
  `~ 2 * mutual + 1 * nodematch('gender')`. Public entry point for code that
  calls `pow_sim_networks()`, `pow_fit()` or `pow_empirical()` directly.
* `pow_sim_networks()` simulates a sample of networks from a prior and a set of
  effect sizes, giving each network its own edges coefficient shifted by centred
  log size (the Krivitsky size-adjustment generative model).
* `pow_fit()` fits one multilevel ERGM through `ergm.multi` and returns tidied
  coefficients with Wald tests against the true values.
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
