# Generated using AI (Claude). Not yet reviewed by a human.

# Network generation ----------------------------------------------------------

#' Draw a random graph with an exact edge count
#'
#' The starting point for conditional simulation: a uniform random graph on
#' `size` nodes with exactly `m` edges. Because `ergm`'s `~edges` constraint
#' preserves the edge count of whatever it is given, fixing it here fixes it for
#' the whole simulation.
#'
#' @param size Number of nodes.
#' @param m Number of edges.
#' @param directed Logical.
#' @param attrs Named list of vertex attributes, each of length `size`.
#' @return A `network` object.
#' @noRd
pow_random_graph <- function(size, m, directed = FALSE, attrs = list()) {

  pairs <- if (directed) {
    g <- expand.grid(tail = seq_len(size), head = seq_len(size))
    as.matrix(g[g$tail != g$head, , drop = FALSE])
  } else {
    t(utils::combn(size, 2))
  }

  # Keep at least one edge and at least one non-edge: an empty or complete graph
  # carries no information and makes every ERGM term degenerate.
  m <- max(1L, min(nrow(pairs) - 1L, as.integer(round(m))))
  sel <- sample.int(nrow(pairs), m)

  net <- network::network.initialize(size, directed = directed)
  net <- network::add.edges(net,
                            tail = as.list(pairs[sel, 1]),
                            head = as.list(pairs[sel, 2]))
  for (nm in names(attrs)) {
    net <- network::set.vertex.attribute(net, nm, attrs[[nm]])
  }
  net
}

#' Is a simulated network structurally degenerate?
#'
#' Fixing the edge count rules out the usual ERGM failure, a collapse onto an
#' empty or complete graph. What can still happen, for strongly clustered or
#' star-heavy specifications, is that all the edges pack into a dense core
#' surrounded by isolates. Such a draw carries almost no information about the
#' parameters that produced it, so it is redrawn.
#'
#' @param net A `network` object.
#' @return `TRUE` when the network should be rejected.
#' @noRd
pow_is_degenerate <- function(net) {
  n <- network::network.size(net)
  if (n < 5L) return(TRUE)

  el <- network::as.edgelist(net)
  if (nrow(el) == 0L) return(TRUE)

  # Most of the graph isolated, or all edges packed into a handful of nodes.
  length(unique(as.vector(el))) / n < 0.1
}

#' Simulate a sample of networks from a prior and a specification
#'
#' Draws, for each network, a size, a density and nodal attributes from `prior`,
#' and then simulates an ERGM *conditional on the number of edges* that density
#' implies.
#'
#' @section Conditioning on density:
#'
#' Network \eqn{i} has \eqn{N_i} nodes and \eqn{m_i = \mathrm{round}(d_i D_i)}
#' edges, where \eqn{d_i} is its density draw and \eqn{D_i} its number of
#' dyads (\eqn{N_i(N_i-1)/2}, or \eqn{N_i(N_i-1)} if directed). It is then drawn
#' from
#'
#' \deqn{P(Y_i = y \mid |y| = m_i) \propto
#'   \exp\Big\{ \sum_k \theta_k\, s_k(y) \Big\}, \qquad |y| = m_i,}
#'
#' by MCMC over graphs with exactly \eqn{m_i} edges (`constraints = ~edges`).
#' Consequences:
#'
#' * The density prior is respected exactly, network by network, up to rounding
#'   to a whole number of edges.
#' * The edges statistic is constant, so neither `edges` nor a size adjustment is
#'   a parameter. Effect sizes are those of the *remaining* terms, interpreted
#'   given the density.
#' * Density-driven degeneracy cannot occur, because density cannot move.
#'
#' The model must be **fitted conditionally as well** (see [pow_fit()]). Fitting
#' unconditionally to conditionally simulated networks estimates a different
#' model and biases the remaining coefficients.
#'
#' @section Procedure:
#'
#' For each network \eqn{i = 1, \dots, n}:
#'
#' 1. Take its size \eqn{N_i} from `sizes`, or draw it from the prior.
#' 2. Draw its density \eqn{d_i} from the prior and compute
#'    \eqn{m_i = \mathrm{round}(d_i D_i)}, kept between 1 and \eqn{D_i - 1}.
#' 3. Draw nodal attributes from the prior, and a starting graph with exactly
#'    \eqn{m_i} edges placed uniformly at random.
#' 4. Run the MCMC, which swaps ties between dyads and so never changes the edge
#'    count, for `burnin` steps and keep the final graph.
#' 5. Reject the graph if it is degenerate and go back to step 3 (new attributes,
#'    new starting graph), up to `max_tries` times. A graph is degenerate when it
#'    has fewer than five nodes, no ties, or ties touching under a tenth of its
#'    nodes, that is, a dense core surrounded by isolates.
#'
#' Networks are independent of one another. The function uses R's random
#' number generator throughout, so `set.seed()` makes a sample reproducible.
#'
#' @param prior A `pow_net_prior` object, from [pow_net_prior()]. Its size,
#'   density and nodal-attribute distributions are all used, and its
#'   directedness must match `spec`.
#' @param spec A model specification, from [pow_spec()].
#' @param n_networks Number of networks to simulate.
#' @param sizes Optional integer vector of network sizes. When supplied it
#'   overrides the prior's size distribution, which is how a design point holds
#'   sizes fixed across replicates.
#' @param burnin MCMC burn-in for each network.
#' @param max_tries Redraws allowed per network before a degenerate draw is
#'   accepted with a warning.
#'
#' @return A list of `network` objects, with attributes `"density"` (the density
#'   of each network, which matches its draw from the prior up to rounding),
#'   `"sizes"`, and `"degenerate"` (logical, whether each network was still
#'   degenerate when accepted).
#'
#' @examples
#' \donttest{
#' prior <- pow_net_prior(
#'   size           ~ uniform(20, 40),
#'   density        ~ uniform(0.08, 0.15),
#'   node('gender') ~ bernoulli(p = 0.5)
#' )
#' spec <- pow_spec(~ 0.8 * nodematch('gender'), directed = FALSE)
#' nets <- pow_sim_networks(prior, spec, n_networks = 3)
#' vapply(nets, network::network.size, numeric(1))
#' }
#' @export
pow_sim_networks <- function(prior, spec, n_networks, sizes = NULL,
                             burnin = 20000, max_tries = 5L) {

  stopifnot(inherits(prior, "pow_net_prior"), inherits(spec, "pow_spec"))
  pow_check_directed(prior, spec)

  if (is.null(sizes)) sizes <- pow_draw_sizes(prior, n_networks)
  sizes <- as.integer(sizes)
  stopifnot(length(sizes) == n_networks)

  dens <- pow_draw_density(prior, n_networks)
  sim <- pow_sim_formula(spec)
  directed <- prior$directed

  nets <- vector("list", n_networks)
  degen <- logical(n_networks)

  for (i in seq_len(n_networks)) {
    size <- sizes[i]
    ndyads <- if (directed) size * (size - 1) else size * (size - 1) / 2

    ok <- FALSE
    for (attempt in seq_len(max_tries)) {
      # The starting graph fixes the edge count, and `constraints = ~edges`
      # preserves it for the whole simulation.
      base <- pow_random_graph(size, round(dens[i] * ndyads), directed = directed,
                               attrs = pow_draw_attrs(prior, size))

      env <- new.env(parent = baseenv())
      env$base <- base
      frm <- as.formula(
        paste("base", paste(deparse(sim$formula), collapse = "")), env = env
      )

      net <- suppressMessages(suppressWarnings(
        ergm::simulate_formula(
          frm, coef = sim$coef, nsim = 1L, constraints = ~edges,
          control = ergm::control.simulate.formula(MCMC.burnin = burnin),
          output = "network"
        )
      ))

      if (!pow_is_degenerate(net)) { ok <- TRUE; break }
    }
    degen[i] <- !ok
    nets[[i]] <- net
  }

  if (any(degen)) {
    warning(sum(degen), " of ", n_networks, " networks remained degenerate ",
            "after ", max_tries, " attempts.", call. = FALSE)
  }

  attr(nets, "density") <- vapply(nets, network::network.density, numeric(1))
  attr(nets, "sizes") <- sizes
  attr(nets, "degenerate") <- degen
  nets
}

#' Check that a prior and a specification agree on directedness
#'
#' Networks are generated from the prior but terms are validated and fitted
#' against the specification, so a mismatch (e.g. an undirected prior, the
#' default, with a `mutual` term) would otherwise only surface deep inside
#' `ergm`, as a failure of every fit.
#'
#' @param prior A `pow_net_prior`.
#' @param spec A `pow_spec`.
#' @return `NULL`, invisibly; errors on a mismatch.
#' @noRd
pow_check_directed <- function(prior, spec) {
  if (!identical(isTRUE(prior$directed), isTRUE(spec$directed))) {
    stop("The prior describes ",
         if (isTRUE(prior$directed)) "directed" else "undirected",
         " networks but the specification is ",
         if (isTRUE(spec$directed)) "directed" else "undirected",
         ". Set `directed = ", isTRUE(spec$directed),
         "` in pow_net_prior() or `directed = ", isTRUE(prior$directed),
         "` in pow_spec() so they match.", call. = FALSE)
  }
  invisible(NULL)
}

# Fitting ---------------------------------------------------------------------

#' Map ergm.multi coefficient names back onto dictionary keys
#'
#' `ergm.multi` labels coefficients as `N(<lm>)~<term>`, e.g.
#' `N(1)~gwesp.fixed.0.5` or `N(1)~nodematch.gender`.
#'
#' @param nms Character vector of coefficient names.
#' @return Character vector of dictionary keys; `NA` for anything unrecognised.
#' @noRd
pow_map_coef_names <- function(nms) {
  vapply(nms, function(x) {
    body <- sub("^N\\(1\\)~", "", x)
    if (identical(body, "mutual")) return("mutual")
    if (identical(body, "kstar2")) return("kstar2")
    if (identical(body, "kstar3")) return("kstar3")
    if (startsWith(body, "gwesp")) return("gwesp")
    if (startsWith(body, "gwdsp")) return("gwdsp")
    if (startsWith(body, "nodematch")) return("nodematch")
    NA_character_
  }, character(1), USE.NAMES = FALSE)
}

#' Default `ergm` control for power simulation
#'
#' Two estimation methods are available. The default, **stochastic
#' approximation**, is what [pow_fit()] uses unless told otherwise; `"MCMLE"`
#' is the alternative.
#'
#' Stochastic approximation (Robbins-Monro, in the form Snijders (2002) gave for
#' ERGMs) never evaluates the likelihood. It moves the parameter towards the
#' point at which the *simulated* statistics match the observed ones,
#'
#' \deqn{\theta^{(t+1)} = \theta^{(t)} - a_t\, D^{-1}\big(\bar s^{(t)} - s_{\mathrm{obs}}\big),}
#'
#' where \eqn{\bar s^{(t)}} is the mean statistic of networks simulated at
#' \eqn{\theta^{(t)}}, \eqn{s_{\mathrm{obs}}} is the observed statistic, \eqn{D}
#' is an estimate of how the expected statistics respond to \eqn{\theta}, and
#' the gain \eqn{a_t} shrinks as the iteration proceeds. A final phase simulates
#' at the estimate to obtain its standard errors. The method is the same
#' whether the model is conditional on the edge count or not.
#'
#' It is the default because it copes with exactly the models that are hard for
#' MCMLE, those with geometrically weighted terms. On specifications with
#' `gwesp` and `gwdsp` together or a positive `kstar2`, where MCMLE reached the
#' 120 second limit in half of the fits tried, stochastic approximation
#' converged in all of them, in about 9 seconds on average against 72, and
#' recovered the effect sizes to within a few hundredths. On easy models it is
#' slower (about 5 seconds against 2) and gives the same estimates and standard
#' errors to two decimal places. It cannot rescue a specification that cannot be
#' estimated: on `gwesp` = 0.77 with a positive `kstar2` it converged to
#' absurd values, which is why [pow_terms()] keeps those effect sizes small.
#'
#' `parallel = 0` in both cases, because the replicate loop already saturates
#' the cores and nested parallelism would only thrash.
#'
#' @section Heavier settings:
#'
#' The defaults of `ergm` are used for the stochastic approximation tuning
#' parameters. Larger values buy a more precise estimate on large networks at a
#' large cost on small ones: `SA.samplesize = 1024 * 8`, `SA.burnin = 1024 * 64`,
#' `SA.interval = 1024 * 8` and `SA.phase3_n = 1024 * 4` took about 100 seconds
#' on a ten-network sample for which the defaults took 5, with estimates equal to
#' two decimals. They can be passed through `...`.
#'
#' Do not set `MCMC.return.stats = FALSE` here. It saves memory but removes the
#' sample from which the standard errors are computed, and every fit then fails
#' with non-finite standard errors.
#'
#' @param method `"Stochastic-Approximation"` (the default) or `"MCMLE"`.
#' @param maxit Maximum MCMLE iterations. Only used when `method = "MCMLE"`. It
#'   is cut to 10 from the default 60: when MCMLE has not converged after a
#'   handful of iterations it rarely does with more, so the cap bounds the cost
#'   of the fits that were never going to succeed.
#' @param ... Further arguments to [ergm::control.ergm()], for example the
#'   `SA.*` tuning parameters.
#' @return An `ergm` control object.
#'
#' @references
#' Snijders TAB (2002). "Markov Chain Monte Carlo Estimation of Exponential
#' Random Graph Models." *Journal of Social Structure* 3(2).
#'
#' @export
#' @examples
#' str(pow_control(), max.level = 0)
#' str(pow_control("MCMLE"), max.level = 0)
pow_control <- function(method = c("Stochastic-Approximation", "MCMLE"),
                        maxit = 10L, ...) {
  method <- match.arg(method)
  if (method == "MCMLE") {
    ergm::control.ergm(parallel = 0, MCMLE.maxit = maxit, ...)
  } else {
    ergm::control.ergm(parallel = 0, main.method = "Stochastic-Approximation", ...)
  }
}

#' Estimate one conditional multilevel ERGM
#'
#' The part of [pow_fit()] that runs `ergm`. It is kept free of any reference to
#' this package's internals, using only `::` calls, so that it can be sent to a
#' fresh R session that has `ergm` and `ergm.multi` but not `ergmpow` itself.
#'
#' @param nets A list of `network` objects.
#' @param frm_txt The model formula as text, with the left-hand side `NN`.
#' @param control An `ergm` control object.
#' @param seed Seed set before fitting. A fresh R session otherwise starts from a
#'   random seed, so the fit would not follow from the seed of the task that
#'   asked for it.
#' @param rng_kind The caller's `RNGkind()`, as the three-element character
#'   vector it returns. A fresh session starts with the default generator, which
#'   would turn the same seed into different draws.
#' @return A list with `coef`, `vcov` and `failure`.
#' @noRd
pow_ergm_worker <- function(nets, frm_txt, control, seed, rng_kind) {
  set.seed(seed, kind = rng_kind[1L], normal.kind = rng_kind[2L],
           sample.kind = rng_kind[3L])
  env <- new.env(parent = baseenv())
  env$NN <- ergm.multi::Networks(nets)
  frm <- stats::as.formula(frm_txt, env = env)
  fit <- suppressMessages(suppressWarnings(
    ergm::ergm(frm, constraints = ~edges, control = control)
  ))
  list(coef = stats::coef(fit),
       vcov = tryCatch(stats::vcov(fit), error = function(e) NULL),
       failure = isTRUE(fit$failure))
}

#' Fit one multilevel ERGM
#'
#' Fits the pooled model implied by `spec` across a list of networks, using
#' [ergm.multi::Networks()] to combine them and `N()` to evaluate terms on each,
#' and tests each coefficient against the value the data were generated from.
#'
#' @section The model:
#'
#' The networks \eqn{y_1, \dots, y_n} are treated as independent draws sharing
#' one parameter vector \eqn{\theta}. Network \eqn{i} has \eqn{m_i} edges, and
#' the model is conditional on that count:
#'
#' \deqn{P(Y_i = y \mid |y| = m_i) = \frac{\exp\{\theta^\top s(y)\}}{\kappa_i(\theta)},
#'   \qquad \kappa_i(\theta) = \sum_{y' : |y'| = m_i} \exp\{\theta^\top s(y')\},}
#'
#' so the log-likelihood is
#'
#' \deqn{\ell(\theta) = \sum_{i=1}^{n} \Big[\theta^\top s(y_i) - \log \kappa_i(\theta)\Big].}
#'
#' The normalising constants \eqn{\kappa_i} cannot be computed, so
#' \eqn{\hat\theta}, the value at which the simulated statistics match the
#' observed ones (the maximiser of \eqn{\ell}), is found by simulation: by
#' stochastic approximation by default, or by Monte Carlo maximum likelihood
#' (MCMLE) on request (see "The estimation method"). The variance of the estimate
#' is approximated by the inverse
#' of the information matrix,
#' \eqn{\hat V \approx \big[\sum_i \mathrm{Var}_{\hat\theta}\{s(Y_i) \mid m_i\}\big]^{-1}},
#' again estimated by simulation, and the standard error of coefficient \eqn{k}
#' is \eqn{\widehat{\mathrm{se}}_k = \sqrt{\hat V_{kk}}}.
#'
#' The model is fitted **conditional on each network's edge count**
#' (`constraints = ~edges`), matching how [pow_sim_networks()] generates the
#' data. There is therefore no `edges` coefficient: the edges statistic is
#' constant under the constraint and density is not a parameter. Only the
#' terms in `spec` are estimated. `ergm` warns that the number of observed
#' dyads is ill-defined under this constraint; that affects only
#' likelihood-based model comparison (AIC, BIC), not the Wald tests used here,
#' so the warning is suppressed.
#'
#' @section The tests:
#'
#' Two indicators are computed per coefficient from \eqn{\hat\theta_k},
#' \eqn{\widehat{\mathrm{se}}_k}, the true value \eqn{\theta^*_k} in `spec`, and
#' \eqn{z = z_{1-\alpha/2}}, the standard normal quantile:
#'
#' \deqn{\mathrm{reject}_k = \mathbf{1}\big\{|\hat\theta_k / \widehat{\mathrm{se}}_k| > z\big\}
#'   \cdot \mathbf{1}\big\{\mathrm{sign}(\hat\theta_k) = \mathrm{sign}(\theta^*_k)
#'   \ \text{or}\ \theta^*_k = 0\big\}}
#'
#' \deqn{\mathrm{covered}_k = \mathbf{1}\big\{|\hat\theta_k - \theta^*_k| \le z\,\widehat{\mathrm{se}}_k\big\}}
#'
#' `reject` is the power indicator: the Wald test of \eqn{H_0: \theta_k = 0}
#' rejects *and* the estimate has the right sign, because "significant in the
#' wrong direction" is not a success. The sign condition is dropped when the
#' true value is zero, so a null effect yields the nominal type-I error rate
#' \eqn{\alpha} rather than zero, which is what makes null calibration testable.
#' `covered` says whether the \eqn{1 - \alpha} Wald interval contains the truth.
#' Coverage is not power: it sits near \eqn{1 - \alpha} whatever the sample
#' size, and is returned as a check on the simulator and the fit.
#'
#' @section Convergence:
#'
#' A fit counts as converged when `ergm` reports no failure, every standard
#' error is finite and positive, and every estimate is plausible, meaning
#' finite and below 30 in absolute value (a collapsed sample can return
#' coefficients of order \eqn{10^4}). Otherwise the result is still returned,
#' flagged as not converged, with the reason in `"message"`.
#'
#' A fit that cannot be completed at all (an error inside `ergm`, no
#' coefficients that match a term, or more than `timeout` seconds) returns a
#' zero-row result flagged as not converged, never an error, so that callers
#' such as [pow_empirical()] can skip it and move on.
#'
#' @section The estimation method:
#'
#' The default control, [pow_control()], estimates by stochastic approximation,
#' which converges on the models with geometrically weighted terms that MCMLE
#' often cannot finish; `pow_control("MCMLE")` gives Monte Carlo maximum
#' likelihood instead. See [pow_control()] for the method, the evidence, and the
#' settings.
#'
#' Maximum pseudolikelihood (MPLE) is deliberately *not* used despite being
#' roughly a hundred times faster. Its point estimates are close, but its
#' standard errors for dyad-dependent terms are far too small -- measured at
#' roughly half the MCMLE value for `gwesp` -- which would inflate every power
#' estimate that depends on them.
#'
#' @section The control object:
#'
#' The `ergm` control object is a parameter so the fitting procedure can be
#' swapped without touching the rest of the pipeline; it also forms part of the
#' cache key in [pow_empirical()], so changing it invalidates cached fits rather
#' than silently reusing them. It defaults to [pow_control()].
#'
#' @param nets A list of `network` objects, for instance from
#'   [pow_sim_networks()].
#' @param spec A model specification, from [pow_spec()]. Its effect sizes are
#'   the true values the estimates are tested against.
#' @param control An `ergm` control object; see [pow_control()].
#' @param alpha Significance level for the Wald tests.
#' @param timeout Wall-clock seconds after which a fit is abandoned. MCMLE on a
#'   badly-conditioned specification can grind for minutes and still not
#'   converge; such a fit is discarded anyway, so there is no reason to pay for
#'   it. A finite `timeout` runs the estimation in a separate R session (via
#'   \pkg{callr}) while this session waits, and kills that session when the time
#'   is up, so the limit holds however `ergm` behaves. The cost is the start-up
#'   of a fresh session, about a second per fit. `Inf` estimates in this session
#'   instead, with no limit. A fit abandoned this way is reported as not
#'   converged.
#'
#' @return A data frame with one row per estimated coefficient:
#'   \describe{
#'     \item{`key`}{Term key, see [pow_terms()].}
#'     \item{`estimate`}{\eqn{\hat\theta_k}.}
#'     \item{`se`}{\eqn{\widehat{\mathrm{se}}_k}.}
#'     \item{`truth`}{The true value \eqn{\theta^*_k} from `spec`.}
#'     \item{`reject`}{Whether the test detected the effect with the correct
#'       sign (the power indicator).}
#'     \item{`covered`}{Whether the \eqn{1 - \alpha} interval contains `truth`.}
#'   }
#'   Carries attributes `"converged"` (logical) and `"message"` (character, `NA`
#'   on success). On failure, a zero-row data frame with `converged = FALSE` and
#'   the reason in `"message"`.
#'
#' @examples
#' \donttest{
#' prior <- pow_net_prior(size ~ uniform(20, 30), density ~ uniform(0.1, 0.15),
#'                        node('gender') ~ bernoulli(p = 0.5))
#' spec  <- pow_spec(~ 0.8 * nodematch('gender'), directed = FALSE)
#' nets  <- pow_sim_networks(prior, spec, n_networks = 5)
#' pow_fit(nets, spec)
#' }
#' @export
pow_fit <- function(nets, spec, control = pow_control(), alpha = 0.05,
                    timeout = 120) {

  stopifnot(inherits(spec, "pow_spec"), is.list(nets), length(nets) >= 1L)

  empty <- function(msg) {
    out <- data.frame(key = character(0), estimate = numeric(0), se = numeric(0),
                      truth = numeric(0), reject = logical(0), covered = logical(0),
                      stringsAsFactors = FALSE)
    attr(out, "converged") <- FALSE
    attr(out, "message") <- msg
    out
  }

  frm_txt <- paste0("NN ", paste(deparse(pow_spec_formula(spec)), collapse = ""))
  # Drawn here, from the caller's stream, so that a fit is reproducible from the
  # seed of the task that asked for it whichever session ends up running it.
  seed <- sample.int(.Machine$integer.max, 1L)
  rng_kind <- RNGkind()

  # MCMLE on a badly-conditioned specification can grind for minutes and still
  # not converge. Such a fit is discarded anyway, so there is no reason to pay
  # for it. The only reliable way to stop one is from outside: the model is
  # estimated in a separate R session while this one waits, and the session is
  # killed when the time is up. An in-process limit is delivered as an R
  # interrupt, which ergm can catch itself and carry on past.
  fit <- tryCatch({
    if (is.finite(timeout) && timeout > 0) {
      worker <- pow_ergm_worker
      environment(worker) <- globalenv()   # the child has no ergmpow to load
      callr::r(worker, list(nets, frm_txt, control, seed, rng_kind), timeout = timeout,
               stdout = NULL, stderr = NULL)
    } else {
      pow_ergm_worker(nets, frm_txt, control, seed, rng_kind)
    }
  }, callr_timeout_error = function(e) {
    structure(list(message = sprintf("fit exceeded the %g second time limit", timeout)),
              class = "pow_fit_failed")
  }, error = function(e) {
    structure(list(message = conditionMessage(e)), class = "pow_fit_failed")
  })

  if (inherits(fit, "pow_fit_failed")) return(empty(fit$message))

  est <- fit$coef
  vc <- fit$vcov
  if (is.null(vc) || any(!is.finite(diag(vc)))) {
    return(empty("non-finite standard errors"))
  }
  se <- sqrt(diag(vc))

  keys <- pow_map_coef_names(names(est))
  keep <- !is.na(keys)
  if (!any(keep)) return(empty("no coefficients could be mapped to term keys"))

  out <- data.frame(
    key = keys[keep],
    estimate = unname(est[keep]),
    se = unname(se[keep]),
    stringsAsFactors = FALSE
  )
  out <- pow_wald(out, spec, alpha = alpha)

  conv <- !isTRUE(fit$failure)
  finite_se <- all(is.finite(out$se)) && all(out$se > 0)

  # Degeneracy that slipped past the simulator shows up here as coefficients
  # far outside any plausible range (values of order 1e4 were seen under the
  # earlier unconditional model). Treating such a fit as converged would feed
  # nonsense into the training data, so a guard stays even though conditioning
  # on the edge count makes this much rarer.
  plausible <- all(is.finite(out$estimate)) && max(abs(out$estimate)) < 30

  attr(out, "converged") <- isTRUE(conv) && finite_se && plausible
  attr(out, "message") <- if (!plausible) "implausible coefficients" else NA_character_
  out
}

#' Wald tests against the true parameter values
#'
#' Two quantities are computed per coefficient.
#'
#' `reject` is the power indicator: the Wald test rejects \eqn{H_0: \theta = 0}
#' *and* the estimate has the right sign. Requiring the sign to match rules out
#' "significant in the wrong direction", which is not a success. The sign
#' condition is dropped when the true value is zero, so that a null
#' specification yields the nominal type-I error rate rather than zero -- this
#' is what makes null calibration testable.
#'
#' `covered` is the confidence-interval coverage indicator. Note that coverage
#' is *not* power: it sits near \eqn{1 - \alpha} regardless of sample size and
#' carries no information about it. It is computed as a correctness check on the
#' simulator, and should come out near 0.95.
#'
#' @param tidy Data frame with `key`, `estimate` and `se`.
#' @param spec A model specification supplying the true values.
#' @param alpha Significance level.
#' @return `tidy` with `truth`, `reject` and `covered` added.
#' @noRd
pow_wald <- function(tidy, spec, alpha = 0.05) {
  zcrit <- qnorm(1 - alpha / 2)
  truth <- vapply(tidy$key, function(k) {
    if (k %in% names(spec$theta)) as.numeric(spec$theta[[k]]) else NA_real_
  }, numeric(1), USE.NAMES = FALSE)

  signif <- abs(tidy$estimate / tidy$se) > zcrit
  right_sign <- truth == 0 | sign(tidy$estimate) == sign(truth)

  tidy$truth <- truth
  tidy$reject <- signif & right_sign
  tidy$covered <- abs(tidy$estimate - truth) <= zcrit * tidy$se
  tidy
}
