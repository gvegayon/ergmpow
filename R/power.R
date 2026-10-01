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
#' **1. Simulate.** Draw network sizes \eqn{N_1, \dots, N_n} and nodal
#' attributes from `prior`. Network \eqn{i} is then drawn from the ERGM
#'
#' \deqn{P(Y_i = y) \propto \exp\Big\{ \sum_k \theta_{ik}\, s_k(y) \Big\},}
#'
#' where \eqn{s_k} are the statistics of the terms in `spec` and
#' \eqn{\theta_{ik} = \theta^*_k} for every term except edges. The edges
#' coefficient is shifted by centred log size, following the size adjustment of
#' Krivitsky, Handcock and Morris (2011):
#'
#' \deqn{\theta_{i}^{\mathrm{edges}} = \theta^*_{\mathrm{edges}} +
#'   \theta^*_{\mathrm{logn}} \big(\log N_i - \overline{\log N}\big).}
#'
#' With no `edges_logn` term in `spec` the shift is zero and every network
#' shares the same edges coefficient; \eqn{\theta^*_{\mathrm{edges}}} is the
#' value at the average-size network. Sampling is by MCMC
#' ([ergm::simulate_formula()]) and is **unconstrained**, so the density you get
#' reflects every term in the model, not the edges coefficient alone. A draw
#' that collapses to a near-empty, near-complete or core-and-isolates graph
#' carries no information about the parameters that produced it and is redrawn
#' (up to five times). A network that is still degenerate after that is kept,
#' and the sample is fitted anyway; [pow_sim_networks()] warns about this when
#' called directly, but inside `pow_empirical()` the warning is suppressed.
#'
#' **2. Fit.** The pooled model is fitted to the whole sample by maximum
#' likelihood through [ergm.multi::Networks()] and `ergm.multi::N()`, giving
#' estimates \eqn{\hat\theta_k} and a variance matrix \eqn{\hat V}. The standard
#' error of coefficient \eqn{k} is
#' \eqn{\widehat{\mathrm{se}}_k = \sqrt{\hat V_{kk}}}. The fitted model always
#' contains an edges term, even when `spec` does not name one, as a nuisance
#' parameter for which no power is meant to be read off. See [pow_fit()] for why
#' MCMLE and not MPLE.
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
#' A replicate counts as converged when `ergm` reports no failure and every
#' standard error is finite and positive; any error during simulation or
#' fitting also marks it as failed. Failed replicates are **dropped from the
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
#' The prior supplies the distribution of network sizes and of nodal attributes.
#' Its density component is **not** consulted here: the baseline density comes
#' from the `edges` (and `edges_logn`) effect size in `spec` together with the
#' other terms, as described in step 1. Choose `edges` accordingly if you want a
#' particular density.
#'
#' @references
#' Krivitsky PN, Handcock MS, Morris M (2011). "Adjusting for Network Size and
#' Composition Effects in Exponential-Family Random Graph Models." *Statistical
#' Methodology* 8(4), 319-339.
#'
#' @param prior A `pow_net_prior` object. Its size and node-attribute
#'   distributions are used; see "What the prior controls".
#' @param spec A model specification, from [pow_spec()]. Its effect sizes are
#'   the true values the power is computed against.
#' @param n_grid Integer vector of sample sizes (numbers of networks).
#' @param E Replicates per sample size. Monte Carlo error in the power
#'   estimates falls with \eqn{\sqrt{E}}.
#' @param alpha Significance level of the Wald tests, and one minus the nominal
#'   coverage.
#' @param cache_dir Directory for the fit cache, or `NULL` to disable caching.
#' @param control An `ergm` control object, passed to `pow_fit()`.
#' @param seed Base seed. Each (sample size, replicate) task derives its own
#'   seed from this, so results are reproducible and independent of the order
#'   tasks happen to complete in under parallel execution.
#' @param verbose Print progress.
#'
#' @return A data frame with one row per (sample size, fitted term), ordered by
#'   term then sample size:
#'   \describe{
#'     \item{`n`}{Sample size: the number of networks per replicate.}
#'     \item{`key`}{Term key (see [pow_terms()]). Includes `edges`, and
#'       `edges_logn` when it is in `spec`.}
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
#' spec  <- pow_spec(~ -2.2 * edges + 0.8 * nodematch('gender'), directed = FALSE)
#' pow_empirical(prior, spec, n_grid = c(5, 10), E = 5, cache_dir = NULL)
#' }
#' @export
pow_empirical <- function(prior, spec, n_grid, E = 30, alpha = 0.05,
                          cache_dir = pow_cache_dir(),
                          control = ergm::control.ergm(parallel = 0),
                          seed = 1L, verbose = FALSE) {

  stopifnot(inherits(prior, "pow_net_prior"), inherits(spec, "pow_spec"))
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
#' Three budgets, measured on five cores. Fitting cost grows roughly as
#' `1 + 0.62 * n` seconds per fit for a dyad-dependent model, so most of the
#' cost sits in the largest sample sizes.
#'
#' @param preset One of `"smoke"`, `"small"` or `"full"`.
#' @return A list with `n_configs`, `E` and `n_grid`.
#' @examples
#' pow_preset("smoke")
#' @export
pow_preset <- function(preset = c("smoke", "small", "full")) {
  preset <- match.arg(preset)
  switch(
    preset,
    # ~15 min: proves the pipeline runs end to end. Not enough to train on.
    smoke = list(n_configs = 6L,   E = 15L, n_grid = c(5L, 10L, 20L, 40L)),
    # ~4.3 h: enough to train a small model and see whether it learns.
    small = list(n_configs = 30L,  E = 30L, n_grid = c(5L, 10L, 15L, 20L, 30L, 50L)),
    # ~32 h: the first budget that could yield a usable calculator.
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
#' `theta_edges` is not sampled from the dictionary's range: it is derived from
#' a density draw as `qlogis(d)`, which is how the density prior enters the
#' generative model. Effect sizes for the remaining terms are drawn uniformly
#' over the ranges in [pow_terms()]; those ranges straddle zero, so the training
#' data covers the low-power region where the answer is "no achievable sample
#' size" as well as the saturated region.
#'
#' @param preset One of `"smoke"`, `"small"`, `"full"`, or a list in the shape
#'   returned by [pow_preset()].
#' @param seed Random seed.
#'
#' @return A list of configurations, each a list with `id`, `prior`, `spec` and
#'   `directed`. Carries attributes `"E"` and `"n_grid"` from the preset.
#'
#' @examples
#' d <- pow_training_design("smoke", seed = 1)
#' length(d)
#' d[[1]]$spec
#' @export
pow_training_design <- function(preset = "smoke", seed = 1L) {

  cfg <- if (is.list(preset)) preset else pow_preset(preset)
  set.seed(seed)

  optional <- setdiff(POW_TERMS_DF$key, c("edges", "edges_logn"))

  designs <- lapply(seq_len(cfg$n_configs), function(i) {

    directed <- sample(c(FALSE, TRUE), 1L, prob = c(0.6, 0.4))

    # Network size prior: a lower bound, and a width, so that some designs are
    # homogeneous in size and others span a wide range.
    lo <- sample(15:40, 1L)
    hi <- lo + sample(10:60, 1L)

    # Density prior -> baseline edges coefficient. theta_edges is derived
    # rather than sampled: this is how the density prior enters the generative
    # model, since plogis(theta_edges) is the tie probability at the
    # average-size network before the other terms act on it.
    d_lo <- runif(1L, 0.04, 0.12)
    d_hi <- d_lo + runif(1L, 0.02, 0.12)
    theta <- c(edges = stats::qlogis((d_lo + d_hi) / 2))

    if (runif(1L) < 0.6) {
      rg <- POW_TERMS_DF[POW_TERMS_DF$key == "edges_logn", ]
      theta[["edges_logn"]] <- runif(1L, rg$theta_lo, rg$theta_hi)
    }

    pool <- intersect(optional, pow_valid_keys(directed))
    k <- sample.int(min(3L, length(pool)), 1L)
    chosen <- sample(pool, k)
    for (key in chosen) {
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
