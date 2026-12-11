# Cache -----------------------------------------------------------------------
#
# Fitting a multilevel ERGM takes seconds, and pow_empirical() performs
# hundreds or thousands of them. A file-backed cache keyed on the exact inputs of a single
# fit means an interrupted run resumes for free and a re-run costs nothing.

#' Default cache directory
#'
#' A folder in the session's temporary directory, so nothing is written
#' elsewhere unless the user asks for it, through `cache_dir` or the
#' `ergmpow.cache_dir` option.
#' @noRd
pow_cache_dir <- function() {
  getOption("ergmpow.cache_dir", file.path(tempdir(), "ergmpow-cache"))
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
  if (inherits(x, "pow_dist")) {
    # `constant` is the name of fixed values in priors from ergmpow 0.1.0.
    nm <- if (identical(x$name, "constant")) "fixed" else x$name
    return(list(name = nm, args = x$args))
  }
  if (inherits(x, "pow_net_prior")) {
    # edges_logn is added only when set, so that conditional-mode priors keep
    # the signature, and the cached fits, they had before it existed.
    return(c(
      list(
        size = pow_sig(x$size), mean_degree = pow_sig(x$mean_degree),
        nodes = lapply(x$nodes, pow_sig), directed = x$directed
      ),
      if (!is.null(x$edges_logn)) list(edges_logn = x$edges_logn)
    ))
  }
  if (inherits(x, "pow_spec")) {
    return(list(terms = x$terms, coef = x$coef))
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
#' **1. Simulate.** Draw a sample of \eqn{n} networks with
#' [pow_sim_networks()]: a size \eqn{N_i} and nodal attributes from `prior` for
#' each, and a network from the ERGM of the prior's mode. By default that is the
#' regular ERGM,
#'
#' \deqn{P(Y_i = y) \propto \exp\Big\{(\theta_e + \beta \log N_i)\,
#'   \mathrm{edges}(y) + \sum_k \theta^*_k\, s_k(y) \Big\},}
#'
#' where \eqn{s_k} are the statistics of the terms in `spec`, \eqn{\beta} the
#' prior's `edges_logn` and \eqn{\theta_e} the edges coefficient calibrated to
#' its target mean degree (see [pow_calibrate()]; the calibration is run once,
#' before any task). With `conditional = TRUE` in the prior, network \eqn{i}
#' instead gets a mean degree \eqn{k_i} from the prior, and so
#' \eqn{e_i = \mathrm{round}(k_i N_i / 2)} edges (\eqn{\mathrm{round}(k_i N_i)}
#' if directed), and is drawn *conditional on that edge count*,
#' \eqn{P(Y_i = y \mid |y| = e_i) \propto \exp\{\sum_k \theta^*_k s_k(y)\}}.
#' A degenerate draw (see [pow_sim_networks()]) carries no information about the
#' parameters that produced it and is redrawn (up to five times). A network
#' that is still degenerate after that is kept, but the sample is not fitted
#' (see "What a failed fit means").
#'
#' **2. Fit.** The pooled model of the same mode is fitted to the whole sample
#' with [pow_fit()]: by [ergm::ergm()] for the regular ERGM, with the arguments
#' in `...`, or conditional on each network's edge count for the conditional
#' one. This gives estimates \eqn{\hat\theta_k} and a variance matrix
#' \eqn{\hat V}; the standard error of coefficient \eqn{k} is
#' \eqn{\widehat{\mathrm{se}}_k = \sqrt{\hat V_{kk}}}.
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
#' When `seed` is given, each task sets its own seed,
#' `seed * 1000003 + n * 1009 + r`, so results do not depend on the order tasks
#' complete in, or on how many workers there are: the same call gives the same
#' answer on a laptop and on a cluster. This calls [set.seed()], so it also
#' changes the random number stream of the session the tasks run in (yours,
#' when they run sequentially). With `seed = NULL`, the default, no seed is set:
#' the tasks draw from the session's (or each worker's) random number stream as
#' it is, and a call that runs sequentially can be made reproducible by calling
#' [set.seed()] before it.
#'
#' The \eqn{|\texttt{n\_grid}| \times E} tasks are independent. By default they
#' run one after the other. With `ncores` above one, a cluster of that many local
#' workers is started for the call and stopped afterwards. To use more machines,
#' or any parallel backend, pass your own cluster in `cl`. Either way tasks are
#' handed out one at a time to whichever worker is free, so slow fits do not
#' hold up the rest. Each worker needs \pkg{ergmpow} and its dependencies
#' (\pkg{ergm}, \pkg{callr}) installed, and gets the calling session's library
#' paths and \pkg{ergmpow} loaded for you, or an error saying it could not.
#' `cache_dir` must be on a file system every worker can see if you want the
#' cache to be shared.
#'
#' When `cache_dir` is not `NULL` and `seed` is given, every task's result is
#' stored under a key made of the prior, the specification, \eqn{n}, \eqn{r},
#' `seed`, the calibration, the arguments in `...`, `alpha` and `timeout`, so an
#' interrupted run resumes where it stopped and a repeated call is free.
#' Changing any of those inputs invalidates the entry. Without a seed a task's
#' result is not determined by its inputs, so the cache is not used. By default
#' the cache lives in a folder of the session's temporary directory, and so
#' lasts until the R session ends; to keep it across sessions, set `cache_dir`,
#' or the option `ergmpow.cache_dir`, to a folder of your choice.
#'
#' Each fit also runs under a time limit in its own R session (see
#' [pow_fit()]), so a single model that will not converge cannot stall a worker.
#'
#' @section What the prior controls:
#'
#' All of it is used. The prior supplies the distribution of network sizes, the
#' mean degree and the distribution of nodal attributes. The mean degree is the
#' target the edges coefficient is calibrated to in the regular ERGM, or fixes
#' each network's edge count in the conditional one, as described in step 1, so
#' the specification contains no `edges` effect size and none can be given:
#' see [pow_terms].
#'
#' @param prior A `pow_net_prior` object. Its size, mean-degree and node-attribute
#'   distributions are all used; see "What the prior controls". Its directedness
#'   and nodal attributes decide which terms of `spec` are valid.
#' @param spec A model specification, from [pow_spec()]. Its effect sizes are
#'   the true values the power is computed against.
#' @param n_grid Integer vector of sample sizes (numbers of networks).
#' @param E Replicates per sample size. Monte Carlo error in the power
#'   estimates falls with \eqn{\sqrt{E}}.
#' @param alpha Significance level of the Wald tests, and one minus the nominal
#'   coverage.
#' @param cache_dir Directory for the fit cache, or `NULL` to disable caching.
#'   Defaults to the option `ergmpow.cache_dir` or, when it is unset, to a
#'   folder in [tempdir()]. Used only when `seed` is given.
#' @param timeout Seconds allowed for fitting one model, passed to `pow_fit()`,
#'   which kills the fit's R session at that point. A fit that times out counts
#'   as failed. `Inf` disables the limit.
#' @param cl Optional cluster made with [parallel::makeCluster()], to run the
#'   replicates on, for instance on an HPC system. Overrides `ncores`. See
#'   "Reproducibility, caching and parallelism".
#' @param seed Base seed, or `NULL` (the default) to set none. When given, each
#'   (sample size, replicate) task derives its own seed from it and calls
#'   [set.seed()] with it, so results are reproducible and independent of the
#'   order tasks happen to complete in under parallel execution. See
#'   "Reproducibility, caching and parallelism".
#' @param verbose Print progress.
#' @param ncores Number of local workers to run the replicates on when `cl` is
#'   `NULL`. The default, `1L`, runs them sequentially.
#' @param calibration For the regular ERGM, the result of [pow_calibrate()] for
#'   the same prior and `spec`. When `NULL`, the calibration is run with its
#'   default settings, from `seed` when it is given (without disturbing the
#'   session's random numbers), so repeated calls agree.
#' @param ... Passed to [pow_fit()], and from there to [ergm::ergm()] for the
#'   regular ERGM (for instance `control = ergm::control.ergm(...)` or
#'   `eval.loglik = FALSE`), or `control = pow_control()` for the conditional
#'   ERGM.
#'
#' @return A data frame with one row per (sample size, fitted term), ordered by
#'   term then sample size:
#'   \describe{
#'     \item{`n`}{Sample size: the number of networks per replicate.}
#'     \item{`term`}{The statistic, named as `ergm` names it (see
#'       [pow_terms]): one per statistic of the terms in `spec`.}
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
#' prior <- pow_net_prior(size ~ uniform(20, 30), mean_degree ~ 3,
#'                        node('gender') ~ bernoulli(p = 0.5))
#' spec  <- pow_spec(~ 0.8 * nodematch('gender'))
#' pow_empirical(prior, spec, n_grid = c(5, 10), E = 5, seed = 1)
#' }
#' @export
pow_empirical <- function(
    prior,
    spec,
    n_grid,
    E           = 30,
    alpha       = 0.05,
    cache_dir   = pow_cache_dir(),
    timeout     = 120,
    cl          = NULL,
    seed        = NULL,
    verbose     = FALSE,
    ncores      = 1L,
    calibration = NULL,
    ...
) {

  stopifnot(inherits(prior, "pow_net_prior"), inherits(spec, "pow_spec"))
  dots <- list(...)
  # Check the terms against the prior once, up front: inside the tasks every
  # error is caught and recorded as a failed fit, which would hide a term the
  # user has to fix behind "Every fit failed".
  pow_resolve_prior(prior, spec)
  if (!is.null(cl) && !inherits(cl, "cluster")) {
    stop("`cl` must be a cluster made with parallel::makeCluster(), or NULL.",
         call. = FALSE)
  }
  stopifnot(is.numeric(ncores), length(ncores) == 1L, ncores >= 1)
  ncores <- as.integer(ncores)
  if (!is.null(seed)) {
    stopifnot(is.numeric(seed), length(seed) == 1L, !is.na(seed))
  } else {
    # Without a seed a task's result is not a function of its inputs.
    cache_dir <- NULL
  }
  n_grid <- sort(unique(as.integer(n_grid)))

  # One calibration for every task, from `seed` when given (without disturbing
  # the caller's random numbers), so that repeated calls agree and hit the cache.
  if (pow_is_calibrated(prior)) {
    if (is.null(calibration)) {
      calibration <- if (is.null(seed)) {
        pow_calibrate(prior, spec)
      } else {
        pow_with_seed(seed, pow_calibrate(prior, spec))
      }
    }
    calibration <- pow_check_calibration(calibration, prior, spec)
  } else if (!is.null(calibration)) {
    stop("`calibration` applies only to the regular ERGM; this prior ",
         "conditions on each network's edge count.", call. = FALSE)
  }

  tasks <- expand.grid(n = n_grid, rep = seq_len(E))
  fit_sig <- list(pow_sig(dots), calibration$edges)
  # The caller's generator, shipped to wherever a task runs: a fresh worker
  # starts from its own default, and the same seed means different draws under a
  # different generator.
  rng_kind <- RNGkind()

  run_one <- function(i) {
    n <- tasks$n[i]; r <- tasks$rep[i]
    key <- pow_hash(list(pow_sig(prior), pow_sig(spec), n, r, seed, fit_sig, alpha, timeout))

    hit <- pow_cache_get(key, cache_dir)
    if (!is.null(hit)) return(hit)

    # A seed derived from the task, not from execution order, so that parallel
    # and sequential runs produce identical results. Only when asked for one.
    if (!is.null(seed)) {
      set.seed(
        as.integer(seed) * 1000003L + n * 1009L + r,
        kind        = rng_kind[1L],
        normal.kind = rng_kind[2L],
        sample.kind = rng_kind[3L]
      )
    }

    out <- tryCatch({
      nets <- suppressWarnings(pow_sim_networks(prior, spec, n,
                                                calibration = calibration))

      # A degenerate sample carries no information about the parameters that
      # produced it, and fitting one is not merely useless but expensive: a
      # collapsed sample was measured taking 34 seconds to return coefficients
      # of order 1e4. Discard it before it reaches the fitter.
      # (This is the value of the branch, not a return(): leaving run_one here
      # would skip the cache write below, and a resumed run would redo the work.)
      if (any(attr(nets, "degenerate"))) {
        list(n = n, rep = r, converged = FALSE,
             message = "degenerate simulated sample", fit = NULL,
             sizes = attr(nets, "sizes"), mean_degree = attr(nets, "mean_degree"),
             density = attr(nets, "density"))
      } else {
        fit <- do.call(pow_fit, c(list(nets, spec, alpha = alpha,
                                       timeout = timeout), dots))
        list(n = n, rep = r,
             converged = isTRUE(attr(fit, "converged")),
             message = attr(fit, "message"),
             fit = fit,
             sizes = attr(nets, "sizes"),
             mean_degree = attr(nets, "mean_degree"),
             density = attr(nets, "density"))
      }
    }, error = function(e) {
      list(n = n, rep = r, converged = FALSE, message = conditionMessage(e),
           fit = NULL, sizes = NULL, mean_degree = NULL, density = NULL)
    })

    pow_cache_put(key, out, cache_dir)
    out
  }

  if (verbose) {
    message("pow_empirical(): ", nrow(tasks), " fits over ",
            length(n_grid), " sample sizes on ",
            if (is.null(cl)) ncores else length(cl),
            if (is.null(cl)) " local workers" else " cluster workers")
  }
  res <- pow_lapply(seq_len(nrow(tasks)), run_one, cl = cl, ncores = ncores)

  ok <- vapply(res, function(z) isTRUE(z$converged) && !is.null(z$fit) &&
                 nrow(z$fit) > 0L, logical(1))
  fail_rate <- 1 - mean(ok)
  if (!any(ok)) {
    stop("Every fit failed. First message: ",
         res[[1L]]$message %||% "(none)", call. = FALSE)
  }

  long <- do.call(rbind, lapply(res[ok], function(z) {
    data.frame(n = z$n, term = z$fit$term, se = z$fit$se,
               reject = z$fit$reject, covered = z$fit$covered,
               truth = z$fit$truth, stringsAsFactors = FALSE)
  }))

  out <- do.call(rbind, lapply(split(long, list(long$n, long$term), drop = TRUE),
    function(d) data.frame(
      n = d$n[1L], term = d$term[1L], truth = d$truth[1L],
      E_eff = nrow(d), rejects = sum(d$reject),
      power = mean(d$reject), coverage = mean(d$covered),
      mean_se = mean(d$se), stringsAsFactors = FALSE
    )))
  out <- out[order(match(out$term, unique(long$term)), out$n), , drop = FALSE]
  rownames(out) <- NULL
  attr(out, "fail_rate") <- fail_rate
  out
}
