# ergmpow 0.2.0

* Initial CRAN submission.

## Breaking changes

* **`pow_empirical()` no longer sets a seed by default.** `seed` now defaults
  to `NULL`, in which case no seed is set and the replicates draw from the
  session's random numbers, so `set.seed()` before a sequential call makes it
  reproducible. Passing a `seed` gives the previous behaviour: every task seeds
  itself from it, with the same results sequentially and in parallel. The fit
  cache is used only when `seed` is given, since only then is a result
  determined by its inputs.

* **The fit cache of `pow_empirical()` defaults to the session's temporary
  directory**, a folder in `tempdir()`, instead of a `cache/` folder in the
  working directory. Set `cache_dir`, or the option `ergmpow.cache_dir`, to
  keep the cache across sessions.

* **The regular (unconditional) ERGM is now the default.** `pow_net_prior()`
  gains `conditional = FALSE`. By default the networks are ERGMs with an
  `edges` term whose coefficient is calibrated to the prior's mean degree,
  which must then be a single target (`mean_degree ~ 3`), with the size
  adjustment `edges_logn` defaulting to -1. The previous default, conditioning
  each network on its own edge count with a mean degree drawn from a
  distribution, needs `conditional = TRUE`; a mean-degree distribution without
  it is an error that says so, and `edges_logn` with it is an error too.
  `pow_sim_networks()` and `pow_empirical()` now support the regular ERGM
  (both take a `calibration`, and run `pow_calibrate()` when it is not given),
  and `pow_sim_networks()` records the mode and calibration on the networks.

* **`pow_fit()` fits the regular ERGM with `ergm::ergm()`, using its
  defaults.** The networks are stacked into one block-diagonal network (as
  `ergm.multi` does) with `constraints = ~blockdiag(...)` and the size
  adjustment as an offset. Further arguments in `...` go to `ergm()`, so its
  settings can be overridden (`control = ergm::control.ergm(...)`,
  `eval.loglik = FALSE`, ...). The signature is now
  `pow_fit(nets, spec, alpha, timeout, ..., conditional, edges_logn)`; the
  conditional ERGM keeps the package's own estimator, whose settings are passed
  as `control = pow_control()`. In `pow_empirical()`, `control` likewise moves
  into `...`, which is passed to `pow_fit()`.

* **`constant()` takes a single value, and fixed sizes below five nodes are an
  error.** A vector in `constant()` used to be recycled over the nodes, which
  fixed node attributes only by accident; it is now an error that points to
  `observed()`. `size ~ 4` used to give 5-node networks silently; a fixed or
  observed size below five is now an error, while draws from a size
  distribution are still raised to five (#36).

## Packaging

* The title is now "Power Analysis for Exponential-Family Random Graph
  Models".

* 'ergm' 4.7.5 or later is required, the oldest version the tests pass with.

* Quarto, which builds the vignettes, is declared in `SystemRequirements`.

* On CRAN the tests skip the longest checks (brute-force comparisons, parameter
  recovery, clusters of workers) and use fewer replicates; they run in full
  when `NOT_CRAN` is `"true"`, as with `make test` and in CI. The large
  `pow_grid()` examples are now described in its help page instead of being
  wrapped in `\dontrun{}`.

## New features

* **Observed networks in the prior** (#25, #36). `observed()` gives the known
  values of each network: `size ~ observed(c(25, 40))`,
  `mean_degree ~ observed(...)`, or the edge counts themselves with the new
  `edges ~ observed(c(60, 110))`, and node attributes with one value per node,
  `node('party') ~ observed(party)` for one network or a list of vectors for
  several. A vector of several values, or a list, on the right-hand side means
  `observed()`, so `node('party') ~ party` works. Each network drawn is one of
  the observed networks, with all its values together, so sizes, edge counts
  and attributes stay paired and correlated attributes keep their joint
  distribution; only the ties are simulated. The observed networks are used in
  turn. Sizes are checked against the attributes, and `size` can be left out
  when observed attributes give it. Observed mean degrees and edge counts need
  `conditional = TRUE`. Priors print observed values compactly, e.g.
  `observed(1 network of 8 nodes)`. See "Observed networks" in
  `?pow_net_prior`.

* **`pow_calibrate()` is sturdier.** The values it tries bracket the edges
  coefficient; a Newton step that would leave the bracket goes to its midpoint,
  and draws that collapse to near-complete graphs count as too dense, so the
  search steps back instead of stopping. When it fails, the error reports the
  closest mean degrees it reached. Dense specifications at 50--100 nodes that
  could not be calibrated in 0.1.0 now are.

## Documentation

* `?pow_information` has a section on MCMC settings for large networks: the
  default `burnin` and `interval` are too short for networks of many hundreds
  of nodes, whose standard errors then come out too large, and there is no
  general rule for what is enough, so they should be increased until the
  results stop changing. `?pow_studies` says the same of the large Goodreau
  et al. school (#37).

* The vignettes, README and reference pages describe the regular ERGM as the
  default, and the conditional mode as `conditional = TRUE`. The published
  studies in `pow_studies` keep the conditional mode they were computed with,
  and the scripts in `data-raw/` now ask for it explicitly; their results are
  unchanged.

# ergmpow 0.1.0

## New features

* Published studies are now objects. `pow_study()` describes a published ERGM study as a power analysis: one prior, one specification with the published estimates as effect sizes, and the effects the paper reports. `pow_study_power()` computes the power of each effect at the study's number of networks and the number of networks needed for a target power. Lists of studies (class `pow_study_list`) print, summarize, subset with `[` and combine with `c()`.

* `pow_studies` is a `pow_study_list` of 15 entries from 6 papers, all with hypotheses about ERGM terms. Each entry is one model: a paper with several models, or with the same model fit to several networks, is split into one entry per model (e.g. `lubbers2007_boys` and `lubbers2007_girls`).

* New dataset `pow_studies_power`: the precomputed `pow_study_power()` of every entry of `pow_studies`, with a longer MCMC burn-in for large networks. `vignette("published-studies")` reads it, so it now computes only one example, and opens with a worked power analysis of one published model, by hand and with `pow_study()`.

## Documentation

* `vignette("how-power-is-calculated")`, the README and the help of `pow_information()`, `pow_curve()`, `pow_calc()` and `pow_grid()` now follow the paper describing the method: its notation ($P$ networks, $S$ sampled networks, $m$ simulated networks each, and the population information $\mathcal{N} = \{X, M, D\}$), the exact two-sided power function and the approximation the package reports, why the information equals the covariance of the sufficient statistics and how it relates to the MCMC-MLE Hessian, the calibration of `edges` across the prior, power as a function of network size, and the paper's simulation results (the simulation study is in <https://github.com/gvegayon/ergmpow-simulation-paper>) with its advice on when to check analytic power with `pow_empirical()` (networks of fewer than about 50 nodes, especially when analytic power looks adequate). The edge count of a network is now written $e_i$ throughout, since $m$ is the number of simulated networks.

* Vignette equations render on the pkgdown site and in the installed package. The notation macros of `vignette("how-power-is-calculated")` are now raw LaTeX that pandoc expands at build time, instead of a math block that only some renderers understood, so most equations failed on the site. The installed vignettes use MathML, since quarto's vignette engine loads no math renderer, and the site uses MathJax.

* `vignette("published-studies")` no longer fails to build when a knitr cache exists: the chunk that loads the package is not cached.

## Bug fixes

* `pow_net_prior()` now finds variables where the formula is written, so
  `size ~ uniform(n_min, n_max)` or `node(attr) ~ bernoulli(p)` work in a
  simulation loop or inside a function. Before, every name was looked up only
  among the distributions, and any variable was "not found". Calling functions
  other than the distributions, arithmetic, `c()` and indexing is still an
  error.

## Testing

* Long-running null-calibration and power-growth checks are opt-in via
  `ERGMPOW_RUN_SLOW_TESTS=true` (`make test-slow`) and run in a dedicated CI
  job. Default package checks retain end-to-end empirical-power coverage.

## Breaking changes

* **Power now comes from the information matrix, not from a trained model.**
  `pow_calc()` takes a design formula, `prior ~ effect sizes`, and returns the
  required number of networks for each term in closed form from $\bar I$, the
  information per network. No ERGM is fitted, and a
  calculation takes seconds. The old `pow_calc(model, prior, spec, power)`
  signature is gone. The output has a `binding` flag for the term that sets the
  study's sample size and a jackknife Monte Carlo standard error, `n_mcse`.

* **The machine-learning approach is removed.** `pow_train()`, `pow_predict()`,
  `pow_training_data()`, `pow_training_design()`, `pow_preset()` and
  `pow_torch_available()` are gone, along with the `data-raw/` training script,
  the bundled smoke training data and the dependency on 'torch' (and so on
  libtorch). `pow_terms()` no longer returns the `theta_lo`/`theta_hi`
  training ranges. That implementation is preserved in release v0.0.1.

* **Any `ergm` term with fixed coefficients can be used.** The fixed list of
  six terms, a leftover from the machine-learning model's input vocabulary, is
  gone. `gwdegree(0.5, fixed = TRUE)`, `nodefactor()`, `nodemix()`,
  `absdiff()`, `degree()` and so on now work, terms can use any number of the
  prior's nodal attributes, and `gwesp`/`gwdsp` take any fixed decay. Terms are
  checked by `ergm` against a network drawn from the prior, and errors name
  the term. A curved term (e.g. bare `gwesp` or `gwdegree`) is rejected with
  the fix (`fixed = TRUE`), and networks whose statistics differ (a term taking
  its levels from the data) are rejected with a pointer to `levels = I(...)`.
  A term with several statistics takes one effect size or one per statistic.
* **The prior takes a mean degree, not a density.** `pow_net_prior()` now
  requires `mean_degree ~ ...` in place of `density ~ ...`. Each network gets
  $m = \mathrm{round}(kN/2)$ edges ($kN$ if directed, where $k$ is
  the mean out-degree), subject to rounding and clipping to feasible edge
  counts. The requested mean degree is comparable across sizes, but clipping
  can make the realized distribution depend on size. A density prior meant
  very different things for 10- and 100-node networks in the same sample.
  Passing `density ~ ...` is an
  error that explains the conversion, $k = d(N - 1)$.
  `pow_sim_networks()` returns a `"mean_degree"` attribute alongside
  `"density"`, and a new `gamma(shape, rate)` distribution suits mean-degree
  priors.
* **Parallelism is opt-in and runs on clusters.** There is no `ergmpow.cores`
  option and no default of several cores any more: `pow_empirical()` and
  `pow_grid()` take `ncores`, default `1L` (sequential), which starts a local
  cluster for the call, or a cluster of your own in `cl`. Workers are set up for
  you: they get the calling session's library paths and load `ergmpow`
  (from source, under `devtools::load_all()`), or an error says why they
  could not. Forked processes are no longer used, so this also works on
  Windows.
* Results are labelled by `ergm`'s statistic names in a `term` column (e.g.
  `nodematch.gender`, `gwesp.fixed.0.5`), replacing the `key` column of
  `pow_calc()`, `pow_curve()`, `pow_fit()` and `pow_empirical()`.
* `pow_spec()` loses its `directed` argument: directedness comes from the
  prior. Coefficients are evaluated in the formula's environment.
* `pow_terms()` is no longer a function; `?pow_terms` documents the rules a
  term has to follow.

## New features

* New dataset `pow_studies`: published ERGM studies with null and significant
  results, with the priors, specifications and published estimates needed to
  compute the power of their designs. Built by `data-raw/pow_studies.R`.
* **`pow_grid()` maps power over the number of networks and the network
  size.** It evaluates `pow_curve()` at every size in `net_sizes`, replacing the
  prior's size distribution with that size, and returns the usual `term`, `n`,
  `power` and `se` columns plus `net_size`. `parabar` (a progress bar and a
  background cluster) and `plotly` (an interactive 3D figure) are optional:
  without them the sizes run on forked processes and the figure is skipped.
* **A calibrated, unconditional mode.** Giving the prior a fixed
  `edges_logn ~ -1` and a scalar target `mean_degree ~ 3` drops the edge-count
  constraint. Network $i$ is simulated from an unconditional ERGM whose edges
  coefficient is $\theta_e + \beta \log N_i$, with $\beta$ the `edges_logn`
  coefficient (Krivitsky, Handcock and Morris, 2011) and $\theta_e$ calibrated
  so that the mean degree, averaged over the prior, hits the target. The new
  `pow_calibrate()` does the calibration by the method of moments (Newton steps
  with common random numbers). `pow_information()` calls it, or takes its
  result through `calibration`, and `pow_calc()` and `pow_curve()` treat
  $\theta_e$ as a nuisance parameter. Priors without `edges_logn` behave as
  before. `pow_sim_networks()` and `pow_empirical()` do not support the new
  mode yet. The design is in
  [`design/calibrated-mean-degree.md`](https://github.com/gvegayon/ergmpow/blob/main/design/calibrated-mean-degree.md)
  in the GitHub repository.
* A bare number in a prior formula is a fixed value: `mean_degree ~ 3` means
  `mean_degree ~ constant(3)`.

* `pow_information()` estimates $\bar I$: the covariance of the model's
  statistics under the conditional ERGM, averaged over sampled networks drawn
  from the prior.
* `pow_curve()` gives each term's power at chosen sample sizes, in the same
  shape as `pow_empirical()` so the two can be compared.

## Documentation

* New vignette, "Power behind published ERGM results"
  (`vignette("published-studies")`). From `pow_studies`, the published
  descriptives of highly cited ERGM papers, it computes the power their designs had, for the effects
  that came out null and, as a contrast, for those that came out significant.
* Equations render on the pkgdown site, in both the README and the reference
  pages (KaTeX), and so does the README's flowchart.
* Scott Duxbury is added as an author.
* The package has a hex sticker (`man/figures/logo.png`, shown in the README
  and on the pkgdown site).

# ergmpow 0.0.1

## Bug fixes

* **`pow_fit()` now conditions on each network's own edge count.** It used to fit
  the networks as one combined network through `ergm.multi`, where
  `constraints = ~edges` holds only the *total* edge count, so edges moved
  between networks and the fitted model was not the model that generated the
  data. Estimates for terms tied to the edge count (`kstar2`, `kstar3`, `gwdsp`,
  and to a lesser degree `gwesp`) were biased towards zero with standard errors
  far too small: a `kstar2` effect of -0.081 was estimated as -0.016 with a
  standard error of 0.002. `nodematch` and `mutual` were barely affected.
  **Empirical power computed before this change, and anything trained on it, is
  unreliable for those terms and should be regenerated.** The estimator is a
  Fisher-scoring iteration on moments simulated network by network; see
  `pow_control()`. `ergm.multi` is no longer needed.

## Breaking changes

* `pow_control()` now returns the settings of that estimator (`m`, `burnin`,
  `interval`, `max_iter`, `tol`). It no longer takes `method` or `maxit`, nor
  accepts `ergm` control arguments, and `pow_fit()` and `pow_empirical()` no
  longer take an `ergm` control object. Cached fits made with the old settings
  are not reused.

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
  `pow_fit()` fits the matching conditional model and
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
  and turning them into `ergm` formulas.
* Initial package scaffolding: `DESCRIPTION`, MIT license, roxygen2-based
  documentation, `pkgdown` configuration, and a `Makefile` wrapping the usual
  `devtools` targets.
* Continuous integration via GitHub Actions: `R-CMD-check` on Ubuntu, macOS and
  Windows, plus a `pkgdown` job that builds the website and deploys it to
  GitHub Pages.
