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

#' Refuse a calibrated-mode prior where only the conditional mode exists yet
#' @noRd
pow_stop_calibrated <- function(prior, fun) {
  if (pow_is_calibrated(prior)) {
    stop(fun, " does not support priors with `edges_logn` yet: it simulates ",
         "networks conditional on their edge count. Use pow_calc() or ",
         "pow_curve() for the calibrated mode, or drop `edges_logn`.",
         call. = FALSE)
  }
}

#' Simulate a sample of networks from a prior and a specification
#'
#' Draws, for each network, a size, a mean degree and nodal attributes from
#' `prior`, and then simulates an ERGM *conditional on the number of edges* that
#' mean degree implies.
#'
#' @section Conditioning on the edge count:
#'
#' Network \eqn{i} has \eqn{N_i} nodes and \eqn{e_i = \mathrm{round}(k_i N_i / 2)}
#' edges (\eqn{\mathrm{round}(k_i N_i)} if directed), where \eqn{k_i} is its
#' mean-degree draw. It is then drawn from
#'
#' \deqn{P(Y_i = y \mid |y| = e_i) \propto
#'   \exp\Big\{ \sum_k \theta_k\, s_k(y) \Big\}, \qquad |y| = e_i,}
#'
#' by MCMC over graphs with exactly \eqn{e_i} edges (`constraints = ~edges`).
#' Consequences:
#'
#' * The mean-degree prior is respected subject to rounding to a whole number
#'   of edges and clipping to feasible edge counts. Clipping can make the
#'   realized mean-degree distribution depend on network size.
#' * The edges statistic is constant, so neither `edges` nor a size adjustment is
#'   a parameter. Effect sizes are those of the *remaining* terms, interpreted
#'   given the number of edges.
#' * Edge-count degeneracy cannot occur, because the edge count cannot move.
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
#' 2. Draw its mean degree \eqn{k_i} from the prior and compute \eqn{e_i},
#'    kept between 1 and \eqn{D_i - 1}, with \eqn{D_i} the number of dyads.
#' 3. Draw nodal attributes from the prior, and a starting graph with exactly
#'    \eqn{e_i} edges placed uniformly at random.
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
#' Priors in the calibrated mode (with `edges_logn`, see [pow_net_prior()]) are
#' not supported yet, and give an error.
#'
#' @param prior A `pow_net_prior` object, from [pow_net_prior()]. Its size,
#'   mean-degree and nodal-attribute distributions are all used, and its
#'   directedness decides which terms of `spec` are valid.
#' @param spec A model specification, from [pow_spec()].
#' @param n_networks Number of networks to simulate.
#' @param sizes Optional integer vector of network sizes. When supplied it
#'   overrides the prior's size distribution, which is how a design point holds
#'   sizes fixed across replicates.
#' @param burnin MCMC burn-in for each network.
#' @param max_tries Redraws allowed per network before a degenerate draw is
#'   accepted with a warning.
#'
#' @return A list of `network` objects, with attributes `"mean_degree"` (the
#'   realized mean degree of each network, out-degree if directed, after
#'   rounding and clipping), `"density"`, `"sizes"`, and `"degenerate"` (logical, whether each network was still
#'   degenerate when accepted).
#'
#' @examples
#' \donttest{
#' prior <- pow_net_prior(
#'   size           ~ uniform(20, 40),
#'   mean_degree    ~ uniform(3, 5),
#'   node('gender') ~ bernoulli(p = 0.5)
#' )
#' spec <- pow_spec(~ 0.8 * nodematch('gender'))
#' nets <- pow_sim_networks(prior, spec, n_networks = 3)
#' vapply(nets, network::network.size, numeric(1))
#' }
#' @export
pow_sim_networks <- function(prior, spec, n_networks, sizes = NULL,
                             burnin = 20000, max_tries = 5L) {

  stopifnot(inherits(prior, "pow_net_prior"), inherits(spec, "pow_spec"))
  pow_stop_calibrated(prior, "pow_sim_networks()")

  if (is.null(sizes)) sizes <- pow_draw_sizes(prior, n_networks)
  sizes <- as.integer(sizes)
  stopifnot(length(sizes) == n_networks)

  edges <- pow_draw_edges(prior, sizes)
  directed <- prior$directed

  nets <- vector("list", n_networks)
  degen <- logical(n_networks)
  stat_names <- NULL

  for (i in seq_len(n_networks)) {
    size <- sizes[i]

    ok <- FALSE
    for (attempt in seq_len(max_tries)) {
      # The starting graph fixes the edge count, and `constraints = ~edges`
      # preserves it for the whole simulation.
      base <- pow_random_graph(size, edges[i], directed = directed,
                               attrs = pow_draw_attrs(prior, size))
      theta <- pow_resolve_spec(spec, base)
      if (is.null(stat_names)) stat_names <- names(theta)
      if (!identical(names(theta), stat_names)) pow_stop_levels(stat_names, names(theta))

      net <- suppressMessages(suppressWarnings(
        ergm::simulate_formula(
          pow_net_formula(spec, base), coef = unname(theta), nsim = 1L,
          constraints = ~edges,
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

  m <- vapply(nets, network::network.edgecount, numeric(1))
  attr(nets, "mean_degree") <- (if (directed) 1 else 2) * m / sizes
  attr(nets, "density") <- vapply(nets, network::network.density, numeric(1))
  attr(nets, "sizes") <- sizes
  attr(nets, "degenerate") <- degen
  nets
}

# Fitting ---------------------------------------------------------------------

#' Settings for the conditional estimator
#'
#' [pow_fit()] estimates the model by simulation, using the iteration described
#' here. The settings control its cost and its precision.
#'
#' @section The iteration:
#'
#' Write \eqn{s(y)} for the vector of statistics of the model's terms and
#' \eqn{s_i} for the observed statistics of network \eqn{i}. Conditional on its
#' edge count, network \eqn{i} has the distribution given in [pow_fit()], and the
#' score of the log-likelihood at \eqn{\theta} is
#'
#' \deqn{U(\theta) = \sum_{i=1}^{n} \big[s_i - E_\theta\{s(Y_i) \mid e_i\}\big],}
#'
#' with derivative \eqn{-I(\theta)}, where
#' \eqn{I(\theta) = \sum_i \mathrm{Cov}_\theta\{s(Y_i) \mid e_i\}}. Neither
#' expectation can be computed, so each iteration estimates them by simulation:
#' for every network, `m` networks are drawn at the current \eqn{\theta} by MCMC
#' with that network's own edge count fixed (`constraints = ~edges`), starting
#' from the observed network, after `burnin` steps and `interval` steps between
#' draws. The sample mean and covariance stand in for the expectation and for
#' \eqn{I}, and the parameter moves by a Fisher-scoring step,
#'
#' \deqn{\theta^{(t+1)} = \theta^{(t)} + \hat I^{-1}\, \hat U,}
#'
#' with each coordinate of the step limited to three standard errors, taken from
#' \eqn{\hat I^{-1}}, so that a noisy early iteration cannot throw the estimate
#' far away. Iteration starts at \eqn{\theta = 0} and stops after two
#' consecutive steps smaller than `tol` standard errors in every coordinate, or
#' after `max_iter` iterations, which is reported as not converged. The estimate
#' is the mean of four further iterates taken once it has settled, so that the
#' path from the starting value does not pull it towards zero. A final pass with four times as many
#' draws per network is made at the estimate, and its covariance gives the
#' variance matrix \eqn{\hat V = \hat I^{-1}} and the standard errors.
#'
#' @section Why not `ergm.multi`:
#'
#' The conditional model fixes the edge count of *each* network. `ergm.multi`
#' fits the networks as one combined block-diagonal network, and
#' `constraints = ~edges` fixes the edge count of that combined network, so edges
#' move between networks during sampling: in a test with 150 networks the edge
#' count changed in 149 of them, by up to 105 edges. The fitted model then is not
#' the model that generated the data. The effect was large for terms whose
#' statistics are strongly related to the edge count: for a `kstar2` effect of
#' -0.081 the combined fit returned -0.016 with a standard error of 0.002, and
#' the score at that value was 17 standard deviations from zero. This estimator
#' simulates each network separately, so the constraint is the right one. On the
#' same specification, with 30 networks, four fits gave -0.079, -0.075, -0.090 and
#' -0.079, with standard errors near 0.009.
#'
#' @section Cost:
#'
#' Cost is proportional to the number of networks and the number of iterations.
#' Each iteration makes one call to the simulator per network, and a call has a
#' fixed cost of about 10 milliseconds before any sampling, so the MCMC steps
#' (`burnin + m * interval` per call) are a small part of it. That is why `m` is
#' large and `interval` short: more draws per call reduce the noise in each step,
#' and so the number of iterations needed, at little cost. With the defaults a fit
#' of 30 networks took a median of about 7 seconds, and the accuracy did not
#' depend on the settings: four combinations from `m = 12`, `burnin = 3000`,
#' `interval = 500` to the defaults gave the same bias, spread and interval
#' coverage on 60 simulated data sets. A few fits take far longer, which is what
#' the `timeout` of [pow_fit()] is for.
#'
#' @param m Networks drawn per observed network per iteration.
#' @param burnin MCMC steps before the first draw of each network.
#' @param interval MCMC steps between draws.
#' @param max_iter Maximum number of iterations.
#' @param tol Step size, in standard errors, below which the iteration has
#'   settled.
#' @return An object of class `pow_control`, a list of the settings. It forms
#'   part of the cache key in [pow_empirical()], so changing any setting
#'   invalidates cached fits instead of silently reusing them.
#'
#' @export
#' @examples
#' pow_control()
#' pow_control(m = 20L, max_iter = 60L)
pow_control <- function(m = 60L, burnin = 500L, interval = 100L,
                        max_iter = 30L, tol = 0.75) {
  stopifnot(is.numeric(m), m >= 3, is.numeric(burnin), burnin >= 0,
            is.numeric(interval), interval >= 1, is.numeric(max_iter),
            max_iter >= 1, is.numeric(tol), tol > 0)
  structure(list(m = as.integer(m), burnin = as.integer(burnin),
                 interval = as.integer(interval), max_iter = as.integer(max_iter),
                 tol = tol), class = "pow_control")
}

#' @export
print.pow_control <- function(x, ...) {
  cat("ergmpow estimator settings: m = ", x$m, ", burnin = ", x$burnin,
      ", interval = ", x$interval, ", max_iter = ", x$max_iter,
      ", tol = ", x$tol, "\n", sep = "")
  invisible(x)
}

#' Estimate the conditional model by simulation
#'
#' The part of [pow_fit()] that does the work (see [pow_control()] for the
#' iteration). It is kept free of any reference to this package's internals,
#' using only `::` calls, so that it can be sent to a fresh R session that has
#' `ergm` but not `ergmpow` itself.
#'
#' @param nets A list of `network` objects.
#' @param rhs_txt The right-hand side of the model formula as text, for
#'   example `kstar(2) + nodematch("gender")`.
#' @param control A `pow_control` object.
#' @param seed Seed set before fitting. A fresh R session otherwise starts from a
#'   random seed, so the fit would not follow from the seed of the task that
#'   asked for it.
#' @param rng_kind The caller's `RNGkind()`, as the three-element character
#'   vector it returns. A fresh session starts with the default generator, which
#'   would turn the same seed into different draws.
#' @return A list with `coef`, `vcov` and `failure`.
#' @noRd
pow_cmle_worker <- function(nets, rhs_txt, control, seed, rng_kind) {
  set.seed(seed, kind = rng_kind[1L], normal.kind = rng_kind[2L],
           sample.kind = rng_kind[3L])

  frms <- lapply(nets, function(net) {
    env <- new.env(parent = baseenv())
    env$net <- net
    stats::as.formula(paste("net ~", rhs_txt), env = env)
  })
  obs <- lapply(frms, function(f) ergm::summary_formula(f))
  nms <- names(obs[[1L]])
  k <- length(nms)
  s_obs <- Reduce(`+`, lapply(obs, as.numeric))

  # Expected statistics and their covariance at `theta`, summed over networks.
  moments <- function(theta, m) {
    e <- numeric(k)
    info <- matrix(0, k, k)
    for (f in frms) {
      st <- suppressMessages(suppressWarnings(ergm::simulate_formula(
        f, coef = theta, nsim = m, constraints = ~edges, output = "stats",
        control = ergm::control.simulate.formula(
          MCMC.burnin = control$burnin, MCMC.interval = control$interval))))
      st <- as.matrix(st)[, nms, drop = FALSE]
      e <- e + colMeans(st)
      info <- info + stats::cov(st)
    }
    list(e = e, info = info)
  }

  inv <- function(a) tryCatch(solve(a), error = function(e) NULL)

  step_once <- function(theta, m) {
    mo <- moments(theta, m)
    vc <- inv(mo$info)
    if (is.null(vc) || any(!is.finite(vc))) return(NULL)
    se <- sqrt(pmax(diag(vc), 0))
    step <- as.numeric(vc %*% (s_obs - mo$e))
    step <- sign(step) * pmin(abs(step), 3 * se)
    list(theta = theta + step, z = abs(step) / se)
  }

  theta <- numeric(k)
  calm <- 0L
  for (it in seq_len(control$max_iter)) {
    nx <- step_once(theta, control$m)
    if (is.null(nx)) {
      return(list(coef = stats::setNames(theta, nms), vcov = NULL, failure = TRUE))
    }
    theta <- nx$theta
    calm <- if (all(nx$z < control$tol)) calm + 1L else 0L
    if (calm >= 2L) break
  }
  converged <- calm >= 2L

  # Average the iterates taken once the iteration has settled, not the path that
  # led there: those early iterates still carry the pull of the starting value.
  post <- list()
  for (j in seq_len(4L)) {
    nx <- step_once(theta, control$m)
    if (is.null(nx)) break
    theta <- nx$theta
    post[[j]] <- theta
  }
  if (length(post)) theta <- colMeans(do.call(rbind, post))
  final <- moments(theta, 4L * control$m)
  vc <- inv(final$info)
  if (!is.null(vc)) dimnames(vc) <- list(nms, nms)
  list(coef = stats::setNames(theta, nms), vcov = vc, failure = !converged)
}

#' Fit one multilevel ERGM
#'
#' Fits the pooled model implied by `spec` across a list of networks, each
#' conditional on its own edge count, and tests each coefficient against the
#' value the data were generated from.
#'
#' @section The model:
#'
#' The networks \eqn{y_1, \dots, y_n} are treated as independent draws sharing
#' one parameter vector \eqn{\theta}. Network \eqn{i} has \eqn{e_i} edges, and
#' the model is conditional on that count:
#'
#' \deqn{P(Y_i = y \mid |y| = e_i) = \frac{\exp\{\theta^\top s(y)\}}{\kappa_i(\theta)},
#'   \qquad \kappa_i(\theta) = \sum_{y' : |y'| = e_i} \exp\{\theta^\top s(y')\},}
#'
#' so the log-likelihood is
#'
#' \deqn{\ell(\theta) = \sum_{i=1}^{n} \Big[\theta^\top s(y_i) - \log \kappa_i(\theta)\Big].}
#'
#' The normalising constants \eqn{\kappa_i} cannot be computed, so
#' \eqn{\hat\theta}, the value at which the simulated statistics match the
#' observed ones (the maximiser of \eqn{\ell}), is found by simulation: by
#' Fisher scoring on simulated moments (see "The estimation method"). The
#' variance of the estimate is approximated by the inverse
#' of the information matrix,
#' \eqn{\hat V \approx \big[\sum_i \mathrm{Var}_{\hat\theta}\{s(Y_i) \mid e_i\}\big]^{-1}},
#' again estimated by simulation, and the standard error of coefficient \eqn{k}
#' is \eqn{\widehat{\mathrm{se}}_k = \sqrt{\hat V_{kk}}}.
#'
#' The model is fitted **conditional on each network's edge count**
#' (`constraints = ~edges`), matching how [pow_sim_networks()] generates the
#' data. There is therefore no `edges` coefficient: the edges statistic is
#' constant under the constraint and the edge count is not a parameter. Only the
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
#' A fit that cannot be completed at all (a term `ergm` rejects for these
#' networks, networks whose statistics differ, an error inside `ergm`, or more
#' than `timeout` seconds) returns a
#' zero-row result flagged as not converged, never an error, so that callers
#' such as [pow_empirical()] can skip it and move on.
#'
#' @section The estimation method:
#'
#' The model is estimated by an iteration that simulates each network separately
#' with its own edge count fixed; see [pow_control()] for the method and for why
#' the combined fit offered by `ergm.multi` is not used. Maximum pseudolikelihood
#' (MPLE) is also deliberately *not* used despite being much faster: its point
#' estimates are close, but its standard errors for dyad-dependent terms are far
#' too small, which would inflate every power estimate that depends on them.
#'
#' @param nets A list of `network` objects, for instance from
#'   [pow_sim_networks()].
#' @param spec A model specification, from [pow_spec()]. Its effect sizes are
#'   the true values the estimates are tested against.
#' @param control Estimator settings, from [pow_control()].
#' @param alpha Significance level for the Wald tests.
#' @param timeout Wall-clock seconds after which a fit is abandoned. Estimation on
#'   a badly-conditioned specification can grind for minutes and still not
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
#'     \item{`term`}{The statistic, named as `ergm` names it (see [pow_terms]).}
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
#' prior <- pow_net_prior(size ~ uniform(20, 30), mean_degree ~ uniform(3, 4),
#'                        node('gender') ~ bernoulli(p = 0.5))
#' spec  <- pow_spec(~ 0.8 * nodematch('gender'))
#' nets  <- pow_sim_networks(prior, spec, n_networks = 5)
#' pow_fit(nets, spec)
#' }
#' @export
pow_fit <- function(nets, spec, control = pow_control(), alpha = 0.05,
                    timeout = 120) {

  stopifnot(inherits(spec, "pow_spec"), is.list(nets), length(nets) >= 1L)

  empty <- function(msg) {
    out <- data.frame(term = character(0), estimate = numeric(0), se = numeric(0),
                      truth = numeric(0), reject = logical(0), covered = logical(0),
                      stringsAsFactors = FALSE)
    attr(out, "converged") <- FALSE
    attr(out, "message") <- msg
    out
  }

  stopifnot(inherits(control, "pow_control"))
  theta <- tryCatch(pow_resolve_nets(spec, nets),
                    error = function(e) structure(conditionMessage(e), class = "pow_fit_failed"))
  if (inherits(theta, "pow_fit_failed")) return(empty(unclass(theta)))
  rhs_txt <- paste(spec$terms, collapse = " + ")
  # Drawn here, from the caller's stream, so that a fit is reproducible from the
  # seed of the task that asked for it whichever session ends up running it.
  seed <- sample.int(.Machine$integer.max, 1L)
  rng_kind <- RNGkind()

  # Estimation on a badly-conditioned specification can grind for minutes and still
  # not converge. Such a fit is discarded anyway, so there is no reason to pay
  # for it. The only reliable way to stop one is from outside: the model is
  # estimated in a separate R session while this one waits, and the session is
  # killed when the time is up. An in-process limit is delivered as an R
  # interrupt, which ergm can catch itself and carry on past.
  fit <- tryCatch({
    if (is.finite(timeout) && timeout > 0) {
      worker <- pow_cmle_worker
      environment(worker) <- globalenv()   # the child has no ergmpow to load
      callr::r(worker, list(nets, rhs_txt, control, seed, rng_kind), timeout = timeout,
               stdout = NULL, stderr = NULL)
    } else {
      pow_cmle_worker(nets, rhs_txt, control, seed, rng_kind)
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

  out <- data.frame(
    term = names(est),
    estimate = unname(est),
    se = unname(se),
    stringsAsFactors = FALSE
  )
  out <- pow_wald(out, theta, alpha = alpha)

  conv <- !isTRUE(fit$failure)
  finite_se <- all(is.finite(out$se)) && all(out$se > 0)

  # Degeneracy that slipped past the simulator shows up here as coefficients
  # far outside any plausible range (values of order 1e4 were seen under the
  # earlier unconditional model). Treating such a fit as converged would feed
  # nonsense into the power estimates, so a guard stays even though conditioning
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
#' @param tidy Data frame with `term`, `estimate` and `se`.
#' @param theta True values, named by statistic, from pow_resolve_spec().
#' @param alpha Significance level.
#' @return `tidy` with `truth`, `reject` and `covered` added.
#' @noRd
pow_wald <- function(tidy, theta, alpha = 0.05) {
  zcrit <- qnorm(1 - alpha / 2)
  truth <- unname(theta[tidy$term])

  signif <- abs(tidy$estimate / tidy$se) > zcrit
  right_sign <- truth == 0 | sign(tidy$estimate) == sign(truth)

  tidy$truth <- truth
  tidy$reject <- signif & right_sign
  tidy$covered <- abs(tidy$estimate - truth) <= zcrit * tidy$se
  tidy
}
