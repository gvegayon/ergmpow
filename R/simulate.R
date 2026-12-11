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
#' Draws, for each network, a size and nodal attributes from `prior`, and then
#' simulates an ERGM from the specification. Which ERGM depends on the prior's
#' mode (see [pow_net_prior()]): by default a regular ERGM with an edges term,
#' whose coefficient is calibrated to the prior's target mean degree; with
#' `conditional = TRUE`, an ERGM *conditional on the number of edges* each
#' network's mean-degree draw implies.
#'
#' @section The regular ERGM (default):
#'
#' Network \eqn{i}, with \eqn{N_i} nodes, is drawn from
#'
#' \deqn{P(Y_i = y) \propto \exp\Big\{(\theta_e + \beta \log N_i)\,
#'   \mathrm{edges}(y) + \sum_k \theta_k\, s_k(y) \Big\},}
#'
#' where \eqn{\beta} is the prior's `edges_logn` and \eqn{\theta_e} the edges
#' coefficient from `calibration` (see [pow_calibrate()]), chosen so that the
#' mean degree averaged over the prior equals its target. The edge count of
#' each network is random. The model is fitted the same way, with an edges
#' term, by [pow_fit()].
#'
#' @section The conditional ERGM:
#'
#' Network \eqn{i} has \eqn{N_i} nodes and \eqn{m_i = \mathrm{round}(k_i N_i / 2)}
#' edges (\eqn{\mathrm{round}(k_i N_i)} if directed), where \eqn{k_i} is its
#' mean-degree draw. It is then drawn from
#'
#' \deqn{P(Y_i = y \mid |y| = m_i) \propto
#'   \exp\Big\{ \sum_k \theta_k\, s_k(y) \Big\}, \qquad |y| = m_i,}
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
#' The model must be **fitted conditionally as well**, which [pow_fit()] does
#' for networks from a conditional prior. Fitting unconditionally to
#' conditionally simulated networks estimates a different model and biases the
#' remaining coefficients.
#'
#' @section Procedure:
#'
#' For each network \eqn{i = 1, \dots, n}:
#'
#' 1. Take its size \eqn{N_i} from `sizes`, or draw it from the prior.
#' 2. Draw nodal attributes from the prior, and a starting graph whose edges are
#'    placed uniformly at random: about \eqn{k^* N_i / 2} of them for the
#'    regular ERGM, or exactly \eqn{e_i}, from a mean-degree draw, kept between 1
#'    and \eqn{D_i - 1} (\eqn{D_i} the number of dyads), for the conditional one.
#' 3. Run the MCMC for `burnin` steps and keep the final graph. In the
#'    conditional ERGM the MCMC swaps ties between dyads and so never changes the
#'    edge count.
#' 4. Reject the graph if it is degenerate and go back to step 2 (new attributes,
#'    new starting graph), up to `max_tries` times. A graph is degenerate when it
#'    has fewer than five nodes, no ties, or ties touching under a tenth of its
#'    nodes (a dense core surrounded by isolates), or, in the regular ERGM, when
#'    it is at least half complete although the target is sparser (the model
#'    collapsed).
#'
#' Networks are independent of one another. The function uses R's random
#' number generator throughout, so `set.seed()` makes a sample reproducible.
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
#' @param calibration For the regular ERGM, the result of [pow_calibrate()] for
#'   the same prior and `spec`. When `NULL`, the calibration is run with its
#'   default settings, which takes a while: pass it when simulating several
#'   samples. Not used in the conditional mode.
#'
#' @return A list of `network` objects, with attributes `"mean_degree"` (the
#'   realized mean degree of each network, out-degree if directed), `"density"`,
#'   `"sizes"`, `"degenerate"` (logical, whether each network was still
#'   degenerate when accepted), `"conditional"` (logical, the prior's mode) and,
#'   for the regular ERGM, `"calibration"`. [pow_fit()] reads the last two to fit
#'   the model the networks came from.
#'
#' @examples
#' \donttest{
#' prior <- pow_net_prior(
#'   size           ~ uniform(20, 40),
#'   mean_degree    ~ 3,
#'   node('gender') ~ bernoulli(p = 0.5)
#' )
#' spec <- pow_spec(~ 0.8 * nodematch('gender'))
#' nets <- pow_sim_networks(prior, spec, n_networks = 3)
#' attr(nets, "mean_degree")
#' }
#' @export
pow_sim_networks <- function(prior, spec, n_networks, sizes = NULL,
                             burnin = 20000, max_tries = 5L,
                             calibration = NULL) {

  stopifnot(inherits(prior, "pow_net_prior"), inherits(spec, "pow_spec"))
  uncond <- pow_is_calibrated(prior)
  if (uncond) {
    calibration <- pow_check_calibration(calibration, prior, spec)
  } else if (!is.null(calibration)) {
    stop("`calibration` applies only to the regular ERGM; this prior ",
         "conditions on each network's edge count.", call. = FALSE)
  }

  idx <- pow_draw_index(prior, n_networks)
  if (is.null(sizes)) {
    sizes <- pow_draw_sizes(prior, n_networks, idx)
  } else if (pow_n_networks(prior) > 0L || any(vapply(prior$nodes, pow_per_node,
                                                      logical(1)))) {
    stop("`sizes` cannot be given for a prior with values given per network or ",
         "per node, whose networks have the sizes it states.", call. = FALSE)
  }
  sizes <- as.integer(sizes)
  stopifnot(length(sizes) == n_networks)

  edges <- pow_draw_edges(prior, sizes, idx)
  directed <- prior$directed
  c_deg <- if (directed) 1 else 2

  nets <- vector("list", n_networks)
  degen <- logical(n_networks)
  stat_names <- NULL

  for (i in seq_len(n_networks)) {
    size <- sizes[i]
    # The regular ERGM's edges coefficient, adjusted for size.
    te <- if (uncond) calibration$edges + calibration$edges_logn * log(size)

    ok <- FALSE
    for (attempt in seq_len(max_tries)) {
      # In the conditional ERGM the starting graph fixes the edge count, and
      # `constraints = ~edges` preserves it for the whole simulation.
      base <- pow_random_graph(size, edges[i], directed = directed,
                               attrs = pow_draw_attrs(prior, size, idx[i]))
      theta <- pow_resolve_spec(spec, base)
      if (is.null(stat_names)) stat_names <- names(theta)
      if (!identical(names(theta), stat_names)) pow_stop_levels(stat_names, names(theta))

      net <- suppressMessages(suppressWarnings(
        ergm::simulate_formula(
          pow_net_formula(spec, base, edges = uncond),
          coef = unname(c(te, theta)), nsim = 1L,
          constraints = if (uncond) ~. else ~edges,
          control = ergm::control.simulate.formula(MCMC.burnin = burnin),
          output = "network"
        )
      ))

      bad <- pow_is_degenerate(net)
      if (uncond && !bad) {
        # A draw this dense when the target is sparse means the model has
        # collapsed (the same rule as pow_calibrate()).
        dyads <- size * (size - 1) / c_deg
        dense <- max(0.5, c_deg * calibration$target / (size - 1))
        bad <- network::network.edgecount(net) / dyads >= dense
      }
      if (!bad) { ok <- TRUE; break }
    }
    degen[i] <- !ok
    nets[[i]] <- net
  }

  if (any(degen)) {
    warning(sum(degen), " of ", n_networks, " networks remained degenerate ",
            "after ", max_tries, " attempts.", call. = FALSE)
  }

  m <- vapply(nets, network::network.edgecount, numeric(1))
  attr(nets, "mean_degree") <- c_deg * m / sizes
  attr(nets, "density") <- vapply(nets, network::network.density, numeric(1))
  attr(nets, "sizes") <- sizes
  attr(nets, "degenerate") <- degen
  attr(nets, "conditional") <- !uncond
  attr(nets, "calibration") <- calibration
  nets
}

# Fitting ---------------------------------------------------------------------

#' Settings for the conditional estimator
#'
#' For networks from a conditional prior (`conditional = TRUE` in
#' [pow_net_prior()]), [pow_fit()] estimates the model by simulation, using the
#' iteration described here, and these settings control its cost and its
#' precision. Pass them as `pow_fit(..., control = pow_control())`. The regular
#' ERGM, the default, is fitted by [ergm::ergm()] instead, whose own settings
#' come from [ergm::control.ergm()].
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
#' far away. On large networks a statistic with a very small standard error can
#' then need far more than `max_iter` steps to get from zero to its value, and
#' the fit is reported as not converged. Iteration starts at \eqn{\theta = 0} and stops after two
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

#' Estimate the regular ERGM with ergm
#'
#' The part of [pow_fit()] that fits the regular ERGM. Like pow_cmle_worker(),
#' it uses only `::` calls, so it can run in a fresh R session without ergmpow.
#' The networks are stacked into one block-diagonal network, as `ergm.multi`'s
#' `Networks()` does, and fitted with ties between networks ruled out
#' (`constraints = ~blockdiag(...)`), so the pooled likelihood is the product of
#' the networks' likelihoods.
#'
#' @param nets A list of `network` objects.
#' @param rhs_txt The specification's terms as text.
#' @param edges_logn The fixed size adjustment: an offset on edges times log
#'   network size. `0` drops it.
#' @param dots A list of further arguments to [ergm::ergm()].
#' @param seed,rng_kind As in pow_cmle_worker().
#' @return A list with `coef`, `vcov`, `failure` and `message`.
#' @noRd
pow_ergm_worker <- function(nets, rhs_txt, edges_logn, dots, seed, rng_kind) {
  set.seed(seed, kind = rng_kind[1L], normal.kind = rng_kind[2L],
           sample.kind = rng_kind[3L])

  sizes <- vapply(nets, network::network.size, numeric(1))
  first <- cumsum(c(0, sizes))[seq_along(nets)]
  el <- do.call(rbind, lapply(seq_along(nets), function(i) {
    e <- network::as.edgelist(nets[[i]])
    matrix(as.numeric(e) + first[i], ncol = 2L)
  }))
  big <- network::network.initialize(sum(sizes),
                                     directed = network::is.directed(nets[[1L]]))
  if (nrow(el)) {
    big <- network::add.edges(big, tail = as.list(el[, 1L]),
                              head = as.list(el[, 2L]))
  }
  attrs <- setdiff(network::list.vertex.attributes(nets[[1L]]),
                   c("na", "vertex.names"))
  for (a in attrs) {
    big <- network::set.vertex.attribute(big, a, unlist(lapply(
      nets, network::get.vertex.attribute, a
    )))
  }
  big <- network::set.vertex.attribute(big, ".ergmpow_net",
                                       rep(seq_along(nets), sizes))
  # nodecov adds the attribute of both ends of a tie, so half of log N gives
  # log N per tie.
  big <- network::set.vertex.attribute(big, ".ergmpow_logn",
                                       rep(log(sizes) / 2, sizes))

  offset <- edges_logn != 0
  env <- new.env(parent = baseenv())
  env$net <- big
  f <- stats::as.formula(paste(
    "net ~", paste(c("edges", if (offset) "offset(nodecov('.ergmpow_logn'))",
                     rhs_txt), collapse = " + ")
  ), env = env)

  warns <- character(0)
  fit <- withCallingHandlers(
    suppressMessages(do.call(ergm::ergm, c(
      list(f, constraints = ~blockdiag(".ergmpow_net"),
           offset.coef = if (offset) edges_logn),
      dots
    ))),
    warning = function(w) {
      warns <<- c(warns, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  keep <- !fit$offset
  nonconv <- grep("converge", warns, value = TRUE)
  list(
    coef    = stats::coef(fit)[keep],
    vcov    = stats::vcov(fit)[keep, keep, drop = FALSE],
    failure = isTRUE(fit$failure) || length(nonconv) > 0L,
    message = if (length(nonconv)) nonconv[1L] else NA_character_
  )
}

#' Fit one multilevel ERGM
#'
#' Fits the pooled model implied by `spec` across a list of networks, and tests
#' each coefficient against the value the data were generated from. Networks
#' from a regular-ERGM prior (the default) are fitted by [ergm::ergm()], with
#' its default settings unless others are given in `...`; networks from a
#' conditional prior are fitted conditional on each network's edge count.
#'
#' @section The regular ERGM:
#'
#' The networks \eqn{y_1, \dots, y_n} are treated as independent draws sharing
#' one parameter vector. Network \eqn{i}, with \eqn{N_i} nodes, has
#'
#' \deqn{P(Y_i = y) = \frac{\exp\{(\theta_e + \beta \log N_i)\,\mathrm{edges}(y)
#'   + \theta^\top s(y)\}}{\kappa_i(\theta_e, \theta)},}
#'
#' with \eqn{\beta} = `edges_logn` fixed (an offset) and the edges coefficient
#' \eqn{\theta_e} estimated with the effects \eqn{\theta} of `spec`. The
#' networks are stacked into one network with no ties allowed between them
#' (`constraints = ~blockdiag(...)`, as `ergm.multi` does), so its likelihood is
#' the product of theirs, and the model is fitted by [ergm::ergm()]: maximum
#' pseudolikelihood for a start, then Monte Carlo MLE when a term is dyad
#' dependent. Its standard errors come from `vcov()`. `edges` is a nuisance
#' here, and only the terms of `spec` are tested and returned.
#'
#' Everything in `...` goes to [ergm::ergm()], so its defaults can be
#' overridden, for instance `control = ergm::control.ergm(MCMLE.maxit = 100)`,
#' or `eval.loglik = FALSE` to skip the log-likelihood, which the tests do not
#' use. `constraints` and `offset.coef` are set by `pow_fit()` and cannot be
#' given.
#'
#' @section The conditional ERGM:
#'
#' For networks from a prior with `conditional = TRUE`, network \eqn{i} has
#' \eqn{e_i} edges and the model is conditional on that count:
#'
#' \deqn{P(Y_i = y \mid |y| = m_i) = \frac{\exp\{\theta^\top s(y)\}}{\kappa_i(\theta)},
#'   \qquad \kappa_i(\theta) = \sum_{y' : |y'| = m_i} \exp\{\theta^\top s(y')\},}
#'
#' matching how [pow_sim_networks()] generates the data. There is no `edges`
#' coefficient: the edges statistic is constant under the constraint. `ergm`
#' cannot fit this pooled model (its `~edges` constraint on stacked networks
#' fixes only their total edge count, see [pow_control()]), so it is estimated
#' by Fisher scoring on simulated moments, each network simulated with its own
#' edge count fixed. `...` then takes only `control`, a [pow_control()] object.
#' The variance of the estimate is the inverse of the simulated information,
#' \eqn{\hat V \approx \big[\sum_i \mathrm{Var}_{\hat\theta}\{s(Y_i) \mid e_i\}\big]^{-1}}.
#' Maximum pseudolikelihood is deliberately *not* used as the estimate: its
#' standard errors for dyad-dependent terms are far too small.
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
#' A fit counts as converged when the estimator reports no failure (for
#' `ergm`, neither a failed fit nor a warning that the MCMLE did not converge),
#' every standard error is finite and positive, and every estimate is
#' plausible, meaning finite and below 30 in absolute value (a collapsed sample
#' can return coefficients of order \eqn{10^4}). Otherwise the result is still
#' returned, flagged as not converged, with the reason in `"message"`.
#'
#' A fit that cannot be completed at all (a term `ergm` rejects for these
#' networks, networks whose statistics differ, an error inside `ergm`, or more
#' than `timeout` seconds) returns a zero-row result flagged as not converged,
#' never an error, so that callers such as [pow_empirical()] can skip it and
#' move on.
#'
#' @param nets A list of `network` objects, for instance from
#'   [pow_sim_networks()].
#' @param spec A model specification, from [pow_spec()]. Its effect sizes are
#'   the true values the estimates are tested against.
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
#' @param ... For the regular ERGM, further arguments to [ergm::ergm()], such
#'   as `control` or `eval.loglik`. For the conditional ERGM, only `control`, a
#'   [pow_control()] object.
#' @param conditional Logical: fit the conditional ERGM? By default, what
#'   [pow_sim_networks()] recorded for `nets`, or `FALSE` for other networks.
#' @param edges_logn The fixed size adjustment of the regular ERGM, an offset
#'   on edges times log network size. By default the one `nets` were simulated
#'   with, or -1. `0` leaves it out.
#'
#' @return A data frame with one row per estimated coefficient of `spec`:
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
#'   on success), and for the regular ERGM `"edges"`, the estimate and standard
#'   error of the edges coefficient. On failure, a zero-row data frame with
#'   `converged = FALSE` and the reason in `"message"`.
#'
#' @examples
#' \donttest{
#' prior <- pow_net_prior(size ~ uniform(20, 30), mean_degree ~ 3,
#'                        node('gender') ~ bernoulli(p = 0.5))
#' spec  <- pow_spec(~ 0.8 * nodematch('gender'))
#' nets  <- pow_sim_networks(prior, spec, n_networks = 5)
#' pow_fit(nets, spec)
#' # ergm's settings can be overridden:
#' pow_fit(nets, spec, eval.loglik = FALSE)
#' }
#' @export
pow_fit <- function(nets, spec, alpha = 0.05, timeout = 120, ...,
                    conditional = isTRUE(attr(nets, "conditional")),
                    edges_logn = NULL) {

  stopifnot(inherits(spec, "pow_spec"), is.list(nets), length(nets) >= 1L)
  dots <- list(...)

  empty <- function(msg) {
    out <- data.frame(term = character(0), estimate = numeric(0), se = numeric(0),
                      truth = numeric(0), reject = logical(0), covered = logical(0),
                      stringsAsFactors = FALSE)
    attr(out, "converged") <- FALSE
    attr(out, "message") <- msg
    out
  }

  if (conditional) {
    extra <- setdiff(names(dots), "control")
    if (length(extra) || (length(dots) && is.null(names(dots)))) {
      stop("The conditional ERGM takes only `control` (a pow_control() object) ",
           "in `...`; got ", paste0("`", extra, "`", collapse = ", "), ".",
           call. = FALSE)
    }
    control <- dots$control %||% pow_control()
    if (!inherits(control, "pow_control")) {
      stop("`control` for the conditional ERGM must come from pow_control().",
           call. = FALSE)
    }
  } else {
    fixed <- intersect(names(dots), c("formula", "constraints", "offset.coef"))
    if (length(fixed)) {
      stop("`", fixed[1L], "` is set by pow_fit() and cannot be passed to ",
           "ergm().", call. = FALSE)
    }
    if (is.null(edges_logn)) {
      edges_logn <- attr(nets, "calibration")$edges_logn %||% -1
    }
    stopifnot(is.numeric(edges_logn), length(edges_logn) == 1L,
              is.finite(edges_logn))
  }

  theta <- tryCatch(pow_resolve_nets(spec, nets),
                    error = function(e) structure(conditionMessage(e), class = "pow_fit_failed"))
  if (inherits(theta, "pow_fit_failed")) return(empty(unclass(theta)))
  rhs_txt <- paste(spec$terms, collapse = " + ")
  # Drawn here, from the caller's stream, so that a fit is reproducible from the
  # seed of the task that asked for it whichever session ends up running it.
  seed <- sample.int(.Machine$integer.max, 1L)
  rng_kind <- RNGkind()

  # The worker and its arguments. Both workers use only `::` calls, since the
  # child session has no ergmpow to load.
  if (conditional) {
    worker <- pow_cmle_worker
    wargs <- list(nets, rhs_txt, control, seed, rng_kind)
  } else {
    worker <- pow_ergm_worker
    wargs <- list(nets, rhs_txt, edges_logn, dots, seed, rng_kind)
  }

  # Estimation on a badly-conditioned specification can grind for minutes and still
  # not converge. Such a fit is discarded anyway, so there is no reason to pay
  # for it. The only reliable way to stop one is from outside: the model is
  # estimated in a separate R session while this one waits, and the session is
  # killed when the time is up. An in-process limit is delivered as an R
  # interrupt, which ergm can catch itself and carry on past.
  fit <- tryCatch({
    if (is.finite(timeout) && timeout > 0) {
      environment(worker) <- globalenv()   # the child has no ergmpow to load
      callr::r(worker, wargs, timeout = timeout, stdout = NULL, stderr = NULL)
    } else {
      do.call(worker, wargs)
    }
  }, callr_timeout_error = function(e) {
    structure(list(message = sprintf("fit exceeded the %g second time limit", timeout)),
              class = "pow_fit_failed")
  }, error = function(e) {
    msg <- conditionMessage(e)
    # callr wraps the child's error; keep the child's own message.
    if (!is.null(e$parent)) msg <- conditionMessage(e$parent)
    structure(list(message = msg), class = "pow_fit_failed")
  })

  if (inherits(fit, "pow_fit_failed")) return(empty(fit$message))

  est <- fit$coef
  vc <- fit$vcov
  if (is.null(vc) || any(!is.finite(diag(vc)))) {
    return(empty("non-finite standard errors"))
  }
  se <- sqrt(pmax(diag(vc), 0))

  keep <- names(theta)
  out <- data.frame(
    term = keep,
    estimate = unname(est[keep]),
    se = unname(se[keep]),
    stringsAsFactors = FALSE
  )
  out <- pow_wald(out, theta, alpha = alpha)

  conv <- !isTRUE(fit$failure)
  finite_se <- all(is.finite(out$se)) && all(out$se > 0)

  # Degeneracy that slipped past the simulator shows up here as coefficients
  # far outside any plausible range (values of order 1e4 were seen). Treating
  # such a fit as converged would feed nonsense into the power estimates.
  plausible <- all(is.finite(est)) && max(abs(est)) < 30

  attr(out, "converged") <- isTRUE(conv) && finite_se && plausible
  attr(out, "message") <- if (!plausible) {
    "implausible coefficients"
  } else if (!is.null(fit$message) && !is.na(fit$message)) {
    fit$message
  } else if (!conv) {
    "the estimator did not converge"
  } else {
    NA_character_
  }
  if (!conditional && "edges" %in% names(est)) {
    attr(out, "edges") <- c(estimate = unname(est[["edges"]]),
                            se = unname(se[["edges"]]))
  }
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
