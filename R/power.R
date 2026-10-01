# Generated using AI (Claude). Not yet reviewed by a human.

# Cache -----------------------------------------------------------------------
#
# Fitting a multilevel ERGM takes seconds, and a training run performs tens of
# thousands of them. A file-backed cache keyed on the exact inputs of a single
# fit means an interrupted run resumes for free and a re-run costs nothing.

#' Default cache directory
#' @noRd
pow_cache_dir <- function() {
  getOption("ergmpow.cache_dir", file.path(getwd(), "cache"))
}

#' Stable signature of an object containing closures
#'
#' Priors and `ergm` control objects both hold functions, whose serialisation
#' drags in their enclosing environments and is therefore not stable across
#' sessions. This reduces an object to the parts that actually determine the
#' result: names, and values that are not functions or environments.
#'
#' @param x Any R object.
#' @return A nested list safe to hash.
#' @noRd
pow_sig <- function(x) {
  if (is.function(x) || is.environment(x)) return(NULL)
  if (inherits(x, "pow_dist")) return(list(name = x$name, args = x$args))
  if (inherits(x, "pow_net_prior")) {
    return(list(
      size = pow_sig(x$size), density = pow_sig(x$density),
      nodes = lapply(x$nodes, pow_sig), directed = x$directed
    ))
  }
  if (inherits(x, "pow_spec")) {
    return(list(theta = x$theta[order(names(x$theta))],
                directed = x$directed, attr = x$attr))
  }
  if (is.list(x)) {
    out <- lapply(x, pow_sig)
    out <- out[!vapply(out, is.null, logical(1))]
    # Sort named lists so that element order cannot change the digest; leave
    # unnamed lists alone, where order is meaningful.
    if (!is.null(names(out)) && !anyNA(names(out)) && all(nzchar(names(out)))) {
      out <- out[order(names(out))]
    }
    return(out)
  }
  x
}

#' Path a cache key maps to
#'
#' Keys are fanned out over 256 subdirectories by their first two characters, so
#' that a run producing tens of thousands of entries does not put them all in
#' one directory.
#' @noRd
pow_cache_path <- function(key, dir = pow_cache_dir()) {
  file.path(dir, substr(key, 1L, 2L), paste0(key, ".rds"))
}

#' Read a cached result, or `NULL`
#' @noRd
pow_cache_get <- function(key, dir = pow_cache_dir()) {
  if (is.null(dir)) return(NULL)
  p <- pow_cache_path(key, dir)
  if (!file.exists(p)) return(NULL)
  tryCatch(readRDS(p), error = function(e) NULL)
}

#' Write a result to the cache
#'
#' Written to a temporary file and renamed, so that a run interrupted mid-write
#' cannot leave a truncated file that later reads as a valid cache hit.
#' @noRd
pow_cache_put <- function(key, value, dir = pow_cache_dir()) {
  if (is.null(dir)) return(invisible(FALSE))
  p <- pow_cache_path(key, dir)
  dir.create(dirname(p), recursive = TRUE, showWarnings = FALSE)
  tmp <- paste0(p, ".tmp", Sys.getpid())
  ok <- tryCatch({ saveRDS(value, tmp); file.rename(tmp, p) },
                 error = function(e) FALSE)
  if (!isTRUE(ok)) unlink(tmp)
  invisible(isTRUE(ok))
}

# Empirical power -------------------------------------------------------------

#' Estimate empirical power for one design point
#'
#' Monte Carlo estimate of statistical power, term by term, for a multilevel
#' ERGM fitted to a sample of networks. For each sample size in `n_grid` it
#' repeats `E` times: simulate a sample of that many networks from the
#' specification, fit the model to it, and record whether each coefficient's
#' Wald test detects its true effect. Power at that sample size is the
#' proportion of replicates in which it does.
#'
#' Power is reported **per term**: each coefficient has its own, and they can
#' differ widely within one model. Coverage is reported alongside it as a check
#' on the simulator, not as a measure of power -- coverage sits near
#' \eqn{1-\alpha} whatever the sample size.
#'
#' @section The algorithm:
#'
#' Let \eqn{\theta^*} be the vector of true effect sizes in `spec`, \eqn{n} a
#' sample size from `n_grid` (a number of **networks**, not of nodes), and
#' \eqn{r = 1, \dots, E} the replicate. Each (\eqn{n}, \eqn{r}) pair is an
#' independent task that runs three steps.
#'
#' **1. Simulate.** For each of the \eqn{n} networks draw a size \eqn{N_i}, a
#' density \eqn{d_i} and nodal attributes from `prior`. The density fixes the
#' network's number of edges, \eqn{m_i = \mathrm{round}(d_i D_i)}, with
#' \eqn{D_i} the number of dyads. Network \eqn{i} is then drawn from the ERGM
#' *conditional on that edge count*,
#'
#' \deqn{P(Y_i = y \mid |y| = m_i) \propto \exp\Big\{ \sum_k \theta^*_k\, s_k(y)
#'   \Big\}, \qquad |y| = m_i,}
#'
#' where \eqn{s_k} are the statistics of the terms in `spec`. Sampling is by MCMC
#' over graphs with exactly \eqn{m_i} edges ([ergm::simulate_formula()] with
#' `constraints = ~edges`). Because density cannot move, the density prior is
#' respected network by network, and the edge-count degeneracy that makes
#' unconstrained ERGM sampling fragile cannot occur. A draw whose edges
#' nevertheless pack into a dense core surrounded by isolates carries no
#' information about the parameters that produced it and is redrawn (up to five
#' times). A network that is still degenerate after that is kept, and the sample
#' is fitted anyway; [pow_sim_networks()] warns about this when called directly,
#' but inside `pow_empirical()` the warning is suppressed.
#'
#' **2. Fit.** The pooled model is fitted to the whole sample by maximum
#' likelihood through [ergm.multi::Networks()] and `ergm.multi::N()`, again
#' conditional on each network's edge count (`constraints = ~edges`), giving
#' estimates \eqn{\hat\theta_k} and a variance matrix \eqn{\hat V}. The standard
#' error of coefficient \eqn{k} is
#' \eqn{\widehat{\mathrm{se}}_k = \sqrt{\hat V_{kk}}}. Fitting conditionally is
#' what makes the fit consistent with the simulation; see [pow_fit()], which
#' also explains why MCMLE and not MPLE.
#'
#' **3. Test.** With \eqn{z_{1-\alpha/2}} the standard normal quantile, three
#' indicators are computed for each coefficient:
#'
#' \deqn{\mathrm{reject}_k = \mathbf{1}\big\{ |\hat\theta_k / \widehat{\mathrm{se}}_k| >
#'   z_{1-\alpha/2} \big\} \cdot
#'   \mathbf{1}\big\{ \mathrm{sign}(\hat\theta_k) = \mathrm{sign}(\theta^*_k)
#'   \ \text{or}\ \theta^*_k = 0 \big\}}
#'
#' \deqn{\mathrm{covered}_k = \mathbf{1}\big\{ |\hat\theta_k - \theta^*_k| \le
#'   z_{1-\alpha/2}\, \widehat{\mathrm{se}}_k \big\}}
#'
#' `reject` is the power indicator: the Wald test of
#' \eqn{H_0: \theta_k = 0} rejects *and* the estimate has the correct sign. A
#' coefficient that is "significant in the wrong direction" is not a success.
#' The sign condition is waived when the true value is zero, so a null effect
#' yields the nominal type-I error rate \eqn{\alpha} instead of zero.
#' `covered` is whether the \eqn{1-\alpha} Wald interval contains the true value.
#'
#' @section Aggregation:
#'
#' Let \eqn{C_n} be the set of replicates at sample size \eqn{n} whose fit
#' converged, and \eqn{E_{\mathrm{eff}} = |C_n|}. For each term \eqn{k}:
#'
#' \deqn{\mathrm{power}_k(n) = \frac{1}{E_{\mathrm{eff}}} \sum_{r \in C_n}
#'   \mathrm{reject}_{k,r}, \qquad
#'   \mathrm{coverage}_k(n) = \frac{1}{E_{\mathrm{eff}}} \sum_{r \in C_n}
#'   \mathrm{covered}_{k,r},}
#'
#' and `mean_se` is the average of \eqn{\widehat{\mathrm{se}}_k} over \eqn{C_n}.
#' `rejects` is the unnormalised count \eqn{\sum_r \mathrm{reject}_{k,r}}.
#'
#' These are Monte Carlo estimates, so they carry sampling error. For a power of
#' \eqn{p} the standard error is approximately
#' \eqn{\sqrt{p(1-p)/E_{\mathrm{eff}}}}: with `E = 30` and a true power of 0.8
#' that is about 0.07, so differences of a few percentage points between sample
#' sizes are noise. Raise `E` to tighten them. The same applies to coverage,
#' which should be read against \eqn{1-\alpha} with that error in mind.
#'
#' @section What a failed fit means:
#'
#' A replicate counts as converged when [pow_fit()] says so: `ergm` reports no
#' failure, every standard error is finite and positive, and the estimates are
#' plausible. A replicate also counts as failed if simulation or fitting raises
#' an error, if the fit exceeds `pow_fit()`'s time limit, or if the simulated
#' sample is still degenerate after redrawing, in which case it is not fitted at
#' all, because a collapsed sample says nothing about the parameters and is
#' expensive to fit. Failed replicates are **dropped from the
#' denominator** rather than counted as non-rejections, so the reported power is
#' power *conditional on the model fitting*. When many fits fail, that
#' conditioning can flatter the estimate, which is why the failure proportion is
#' returned as the `"fail_rate"` attribute and should always be inspected. If no
#' fit converges at all the function stops with the first failure message.
#'
#' @section Reproducibility, caching and parallelism:
#'
#' Each task sets its own seed, `seed * 1000003 + n * 1009 + r`, so results do
#' not depend on the order tasks complete in. Tasks run in parallel on
#' `getOption("ergmpow.cores", 5)` cores (capped at the number available, and
#' at two under `R CMD check`); on Windows they run sequentially. When
#' `cache_dir` is not `NULL`, every task's result is stored under a key made of
#' the prior, the specification, \eqn{n}, \eqn{r}, `seed`, `control` and
#' `alpha`, so an interrupted run resumes where it stopped and a repeated call
#' is free. Changing any of those inputs invalidates the entry.
#'
#' @section What the prior controls:
#'
#' All of it is used. The prior supplies the distribution of network sizes, of
#' densities and of nodal attributes. Density enters by fixing each network's
#' edge count, as described in step 1, so the specification contains no `edges`
#' effect size and none can be given: see [pow_terms()].
#'
#' @param prior A `pow_net_prior` object. Its size, density and node-attribute
#'   distributions are all used; see "What the prior controls". Its directedness
#'   must match `spec`.
#' @param spec A model specification, from [pow_spec()]. Its effect sizes are
#'   the true values the power is computed against.
#' @param n_grid Integer vector of sample sizes (numbers of networks).
#' @param E Replicates per sample size. Monte Carlo error in the power
#'   estimates falls with \eqn{\sqrt{E}}.
#' @param alpha Significance level of the Wald tests, and one minus the nominal
#'   coverage.
#' @param cache_dir Directory for the fit cache, or `NULL` to disable caching.
#' @param control An `ergm` control object, passed to `pow_fit()`. The default,
#'   [pow_control()], runs `ergm` serially and caps its MCMLE iterations.
#' @param seed Base seed. Each (sample size, replicate) task derives its own
#'   seed from this, so results are reproducible and independent of the order
#'   tasks happen to complete in under parallel execution.
#' @param verbose Print progress.
#'
#' @return A data frame with one row per (sample size, fitted term), ordered by
#'   term then sample size:
#'   \describe{
#'     \item{`n`}{Sample size: the number of networks per replicate.}
#'     \item{`key`}{Term key (see [pow_terms()]): one per term in `spec`.}
#'     \item{`truth`}{True effect size from `spec`.}
#'     \item{`E_eff`}{Replicates that converged and so enter the averages.}
#'     \item{`rejects`}{Number of those replicates in which the term was
#'       detected, with the correct sign.}
#'     \item{`power`}{`rejects / E_eff`: estimated power. When `truth` is zero
#'       this is the type-I error rate instead.}
#'     \item{`coverage`}{Proportion of replicates whose \eqn{1-\alpha} Wald
#'       interval contains `truth`. Should sit near \eqn{1-\alpha}; it is a
#'       check on the simulator and fitter, not a measure of power.}
#'     \item{`mean_se`}{Mean estimated standard error of the coefficient.}
#'   }
#'   Carries attribute `"fail_rate"`, the proportion of all replicates whose fit
#'   did not converge.
#'
#' @examples
#' \donttest{
#' prior <- pow_net_prior(size ~ uniform(20, 30), density ~ uniform(0.1, 0.15),
#'                        node('gender') ~ bernoulli(p = 0.5))
#' spec  <- pow_spec(~ 0.8 * nodematch('gender'), directed = FALSE)
#' pow_empirical(prior, spec, n_grid = c(5, 10), E = 5, cache_dir = NULL)
#' }
#' @export
pow_empirical <- function(prior, spec, n_grid, E = 30, alpha = 0.05,
                          cache_dir = pow_cache_dir(),
                          control = pow_control(),
                          seed = 1L, verbose = FALSE) {

  stopifnot(inherits(prior, "pow_net_prior"), inherits(spec, "pow_spec"))
  pow_check_directed(prior, spec)
  n_grid <- sort(unique(as.integer(n_grid)))

  tasks <- expand.grid(n = n_grid, rep = seq_len(E))
  ctl_sig <- pow_sig(control)

  run_one <- function(i) {
    n <- tasks$n[i]; r <- tasks$rep[i]
    key <- pow_hash(list(pow_sig(prior), pow_sig(spec), n, r, seed, ctl_sig, alpha))

    hit <- pow_cache_get(key, cache_dir)
    if (!is.null(hit)) return(hit)

    # A seed derived from the task, not from execution order, so that parallel
    # and sequential runs produce identical results.
    set.seed(as.integer(seed) * 1000003L + n * 1009L + r)

    out <- tryCatch({
      nets <- suppressWarnings(pow_sim_networks(prior, spec, n))

      # A degenerate sample carries no information about the parameters that
      # produced it, and fitting one is not merely useless but expensive: a
      # collapsed sample was measured taking 34 seconds to return coefficients
      # of order 1e4. Discard it before it reaches the fitter.
      if (any(attr(nets, "degenerate"))) {
        return(list(n = n, rep = r, converged = FALSE,
                    message = "degenerate simulated sample", fit = NULL,
                    sizes = attr(nets, "sizes"), density = attr(nets, "density")))
      }

      fit <- pow_fit(nets, spec, control = control, alpha = alpha)
      list(n = n, rep = r,
           converged = isTRUE(attr(fit, "converged")),
           message = attr(fit, "message"),
           fit = fit,
           sizes = attr(nets, "sizes"),
           density = attr(nets, "density"))
    }, error = function(e) {
      list(n = n, rep = r, converged = FALSE, message = conditionMessage(e),
           fit = NULL, sizes = NULL, density = NULL)
    })

    pow_cache_put(key, out, cache_dir)
    out
  }

  if (verbose) {
    message("pow_empirical(): ", nrow(tasks), " fits over ",
            length(n_grid), " sample sizes on ", pow_cores(), " cores")
  }
  res <- pow_lapply(seq_len(nrow(tasks)), run_one)

  ok <- vapply(res, function(z) isTRUE(z$converged) && !is.null(z$fit) &&
                 nrow(z$fit) > 0L, logical(1))
  fail_rate <- 1 - mean(ok)
  if (!any(ok)) {
    stop("Every fit failed. First message: ",
         res[[1L]]$message %||% "(none)", call. = FALSE)
  }

  long <- do.call(rbind, lapply(res[ok], function(z) {
    data.frame(n = z$n, key = z$fit$key, se = z$fit$se,
               reject = z$fit$reject, covered = z$fit$covered,
               truth = z$fit$truth, stringsAsFactors = FALSE)
  }))

  out <- do.call(rbind, lapply(split(long, list(long$n, long$key), drop = TRUE),
    function(d) data.frame(
      n = d$n[1L], key = d$key[1L], truth = d$truth[1L],
      E_eff = nrow(d), rejects = sum(d$reject),
      power = mean(d$reject), coverage = mean(d$covered),
      mean_se = mean(d$se), stringsAsFactors = FALSE
    )))
  out <- out[order(out$key, out$n), , drop = FALSE]
  rownames(out) <- NULL
  attr(out, "fail_rate") <- fail_rate
  out
}

# Training design -------------------------------------------------------------

#' Simulation presets
#'
#' Three budgets for generating training data. A preset fixes how many model
#' configurations to sample (`n_configs`, see [pow_training_design()]), how many
#' replicates to run per sample size (`E`, see [pow_empirical()]), and which
#' sample sizes to try (`n_grid`). The number of ERGM fits a preset implies is
#'
#' \deqn{\texttt{n\_configs} \times E \times |\texttt{n\_grid}|.}
#'
#' \tabular{lrrlr}{
#'   preset \tab `n_configs` \tab `E` \tab `n_grid` \tab fits \cr
#'   `smoke` \tab 6 \tab 15 \tab 5, 10, 20, 40 \tab 360 \cr
#'   `small` \tab 30 \tab 30 \tab 5, 10, 15, 20, 30, 50 \tab 5400 \cr
#'   `full` \tab 150 \tab 60 \tab 5, 8, 10, 12, 15, 20, 25, 30, 40, 50, 80, 100
#'     \tab 108000
#' }
#'
#' `smoke` proves the pipeline runs end to end and is not enough to train on;
#' `small` is enough to train a small model and see whether it learns; `full` is
#' the first budget that could yield a usable calculator.
#'
#' @section Cost:
#'
#' Cost is dominated by the fits, and grows with the number of networks. For a
#' dyad-dependent model (`gwesp` plus `nodematch`) on networks of 30 to 60
#' nodes, simulating and fitting one replicate was measured at about 2 seconds
#' for 5 networks, 6 seconds for 20, 8 for 40 and 22 for 80, on one core, so
#' very roughly \eqn{1 + 0.25 n} seconds. Summed over each preset's grid that is
#' on the order of half an hour of single-core time for `smoke`, 8 hours for
#' `small` and 250 hours for `full`; divide by the number of cores
#' (`getOption("ergmpow.cores")`, five by default) for wall-clock time. These
#' are estimates: simpler models are faster, and larger networks and more terms
#' are slower.
#'
#' @param preset One of `"smoke"`, `"small"` or `"full"`.
#' @return A list with `n_configs` (configurations to sample), `E` (replicates
#'   per sample size) and `n_grid` (integer vector of sample sizes, in numbers of
#'   networks).
#' @examples
#' pow_preset("smoke")
#' @export
pow_preset <- function(preset = c("smoke", "small", "full")) {
  preset <- match.arg(preset)
  switch(
    preset,
    # Proves the pipeline runs end to end. Not enough to train on.
    smoke = list(n_configs = 6L,   E = 15L, n_grid = c(5L, 10L, 20L, 40L)),
    # Enough to train a small model and see whether it learns.
    small = list(n_configs = 30L,  E = 30L, n_grid = c(5L, 10L, 15L, 20L, 30L, 50L)),
    # The first budget that could yield a usable calculator.
    full  = list(n_configs = 150L, E = 60L,
                 n_grid = c(5L, 8L, 10L, 12L, 15L, 20L, 25L, 30L, 40L, 50L, 80L, 100L))
  )
}

#' Sample a training design
#'
#' Draws model specifications and network priors spanning the space the model
#' is meant to generalise over. Each configuration masks a random subset of
#' dictionary terms, which is what teaches the network to handle specifications
#' it has not seen rather than memorising a fixed model.
#'
#' @section How configurations are drawn:
#'
#' Each of the preset's `n_configs` configurations is drawn independently:
#'
#' * **Directedness.** Directed with probability 0.4, undirected with 0.6.
#' * **Size prior.** `uniform(lo, hi)` with \eqn{lo} uniform on the integers
#'   15 to 40 and \eqn{hi = lo + w}, \eqn{w} uniform on 10 to 60. Some designs
#'   are therefore nearly homogeneous in size and others span a wide range.
#' * **Density prior.** `uniform(d_lo, d_hi)` with
#'   \eqn{d_{lo} \sim U(0.04, 0.12)} and \eqn{d_{hi} = d_{lo} + v},
#'   \eqn{v \sim U(0.02, 0.12)}. Density is not a model parameter, so this is
#'   how the training data covers sparse and moderately dense networks.
#' * **Attribute prior.** One binary attribute, `gender`, with
#'   \eqn{P(1) = 0.5}.
#' * **Terms.** One clustering family is chosen with equal probability:
#'   `gwesp`/`gwdsp` or `kstar2`/`kstar3`. Mixing the two is avoided because the
#'   statistics overlap so much that fitting such a model is near-collinear, slow
#'   and usually fails; a user would not specify one either. The candidate pool
#'   is that family plus `nodematch` and `mutual`, restricted to the terms valid
#'   for the chosen directedness, with \eqn{K} members. The number of terms
#'   \eqn{k} is uniform on \eqn{1, \dots, \min(3, K)}, and the \eqn{k} terms are
#'   chosen uniformly without replacement. The terms left out are the masked
#'   ones.
#' * **Effect sizes.** For each chosen term, \eqn{\theta_k \sim
#'   U(\theta_k^{lo}, \theta_k^{hi})} over the range for that term in
#'   [pow_terms()]. The ranges include zero, so the training data covers the
#'   low-power region where the answer is "no achievable sample size" as well as
#'   the saturated region. They are not symmetric: star coefficients are almost
#'   entirely negative and `gwesp`/`gwdsp` are capped, because positive values
#'   there make fitting slow and unreliable.
#'
#' The function calls `set.seed(seed)`, so the design is reproducible and the
#' global random number generator is left in the state that follows it.
#'
#' @param preset One of `"smoke"`, `"small"`, `"full"`, or a list in the shape
#'   returned by [pow_preset()].
#' @param seed Random seed.
#'
#' @return A list of configurations, each a list with `id`, `directed`, `prior`
#'   (a `pow_net_prior`) and `spec` (a `pow_spec`), ready to pass to
#'   [pow_empirical()]. Carries attributes `"E"` and `"n_grid"` from the preset.
#'
#' @examples
#' d <- pow_training_design("smoke", seed = 1)
#' length(d)
#' d[[1]]$spec
#' @export
pow_training_design <- function(preset = "smoke", seed = 1L) {

  cfg <- if (is.list(preset)) preset else pow_preset(preset)
  set.seed(seed)

  designs <- lapply(seq_len(cfg$n_configs), function(i) {

    directed <- sample(c(FALSE, TRUE), 1L, prob = c(0.6, 0.4))

    # Network size prior: a lower bound, and a width, so that some designs are
    # homogeneous in size and others span a wide range.
    lo <- sample(15:40, 1L)
    hi <- lo + sample(10:60, 1L)

    # Density prior: a lower bound and a width, as for size.
    d_lo <- runif(1L, 0.04, 0.12)
    d_hi <- d_lo + runif(1L, 0.02, 0.12)

    # Draw terms from ONE clustering family, never both. gwesp/gwdsp and
    # kstar2/kstar3 all measure degree concentration and clustering, and a
    # specification holding terms from both is near-collinear. In a smoke run,
    # the two configurations that mixed them hit the fit time limit in 87% and
    # 90% of replicates, against 0-5% for most of the others. A user would not
    # fit these together either.
    family <- if (runif(1L) < 0.5) c("gwesp", "gwdsp") else c("kstar2", "kstar3")
    plain <- c("nodematch", "mutual")
    pool <- intersect(c(family, plain), pow_valid_keys(directed))
    k <- sample.int(min(3L, length(pool)), 1L)
    theta <- numeric(0)
    for (key in sample(pool, k)) {
      rg <- POW_TERMS_DF[POW_TERMS_DF$key == key, ]
      theta[[key]] <- runif(1L, rg$theta_lo, rg$theta_hi)
    }

    prior <- new_pow_net_prior(
      size     = pow_dist_make("uniform", min = lo, max = hi),
      density  = pow_dist_make("uniform", min = d_lo, max = d_hi),
      nodes    = list(gender = pow_dist_make("bernoulli", p = 0.5)),
      directed = directed
    )

    list(
      id = i,
      directed = directed,
      prior = prior,
      spec = new_pow_spec(theta, directed = directed, attr = "gender")
    )
  })

  attr(designs, "E") <- cfg$E
  attr(designs, "n_grid") <- cfg$n_grid
  designs
}
