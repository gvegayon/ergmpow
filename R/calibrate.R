# Calibrating the edges coefficient ------------------------------------------
#
# In the calibrated mode (a prior with `edges_logn`), networks are simulated
# unconditionally, so their edge count is set by an edges coefficient rather
# than fixed. The user gives a target mean degree instead of that coefficient,
# and it is found here by the method of moments.

#' Simulate the statistics of one sampled network
#'
#' Conditional on the starting graph's edge count when `edges` is `NULL`;
#' otherwise unconditional, with `edges` as the edges coefficient and the edges
#' statistic returned in the first column.
#'
#' @param spec A `pow_spec`.
#' @param base Starting `network`, carrying the nodal attributes.
#' @param theta Named effect sizes, as from pow_resolve_spec().
#' @param n_draws Number of networks to simulate.
#' @param control An `ergm` simulation control.
#' @param edges Edges coefficient for this network, or `NULL`.
#' @return A numeric matrix, one row per draw.
#' @noRd
pow_sim_stats <- function(spec, base, theta, n_draws, control, edges = NULL) {
  uncond <- !is.null(edges)
  st <- suppressMessages(suppressWarnings(ergm::simulate_formula(
    pow_net_formula(spec, base, edges = uncond),
    coef        = unname(c(edges, theta)),
    nsim        = n_draws,
    constraints = if (uncond) ~. else ~edges,
    control     = control,
    output      = "stats"
  )))
  as.matrix(st)[, c(if (uncond) "edges", names(theta)), drop = FALSE]
}

#' Calibrate the edges coefficient to a target mean degree
#'
#' In the regular ERGM, the default mode of [pow_net_prior()], networks are simulated without fixing
#' their edge count. Their density is then set by an edges coefficient
#' \eqn{\theta_e}, which the user does not give: `pow_calibrate()` finds the
#' value at which the mean degree, averaged over the prior, equals the prior's
#' target. [pow_information()] calls it for you; call it yourself to inspect
#' the calibration or to reuse it.
#'
#' @section The model:
#'
#' Network \eqn{i}, with \eqn{N_i} nodes, is drawn from
#'
#' \deqn{P(Y_i = y) \propto \exp\{(\theta_e + \beta \log N_i)\,
#'   \mathrm{edges}(y) + \theta^\top s(y)\},}
#'
#' where \eqn{\beta} is the prior's `edges_logn` and \eqn{\theta} the effect
#' sizes of `spec`. With \eqn{\beta = -1} (Krivitsky, Handcock and Morris,
#' 2011) the expected mean degree stays roughly the same as networks grow, which
#' is why the target is a mean degree and not a density.
#'
#' @section The procedure:
#'
#' The target is \eqn{k^* = \mathbb{E}_{\text{prior}}[c\,\mathrm{edges}(Y)/N]}
#' with \eqn{c = 2} for undirected networks and \eqn{c = 1} for directed ones
#' (mean out-degree).
#'
#' 1. Draw `n_setups` sampled networks from the prior. A sampled network is one
#'    network a study might observe: a size \eqn{N_j}, nodal attributes and a
#'    starting graph at the target mean degree. They are kept fixed, and
#'    every iteration simulates from the same random-number state (common
#'    random numbers), so the iterations follow \eqn{\theta_e} rather than
#'    Monte Carlo noise.
#' 2. Start from the value that would hit the target if every other effect were
#'    zero, the root of
#'    \eqn{\frac1J \sum_j (N_j - 1)\,\mathrm{expit}(\theta_e + \beta\log N_j) = k^*}.
#' 3. Simulate `n_draws` networks per sampled network at the current \eqn{\theta_e} and
#'    the effect sizes of `spec`, and compute their average mean degree
#'    \eqn{\bar k}. The other effects matter: positive `gwesp`, for instance,
#'    raises the mean degree at a given \eqn{\theta_e}.
#' 4. Stop if \eqn{|\bar k - k^*| / k^* <} `tol`. Otherwise take a Newton step,
#'    \deqn{\theta_e \leftarrow \theta_e + \frac{k^* - \bar k}
#'      {\frac1J \sum_j c\,\widehat{\mathrm{Var}}_j(\mathrm{edges}) / N_j},}
#'    whose denominator, the derivative of \eqn{\bar k}, comes from the same
#'    draws. Steps are capped at 1 in absolute value. The values tried so far
#'    bracket \eqn{\theta_e} (the mean degree rises with it): a step that
#'    would leave the bracket goes to its midpoint instead, and a value whose
#'    draws collapse (below) counts as too dense, so the next step goes back
#'    down rather than stopping.
#'
#' The function stops with an error if `max_iter` iterations do not reach the
#' target; the message says so when the last values tried still had more than
#' a tenth of their draws collapse to half-complete graphs or denser. Either
#' way it is a sign that the specification is near-degenerate without the edge
#' constraint: weaken the clustering or star effects, or use the conditional
#' mode (`conditional = TRUE` in [pow_net_prior()]).
#'
#' @param prior A `pow_net_prior` for the regular ERGM (not
#'   `conditional = TRUE`), with its scalar `mean_degree` target and
#'   `edges_logn` coefficient.
#' @param spec A model specification, from [pow_spec()].
#' @param n_setups Number of sampled networks drawn from the prior, each a size
#'   and set of attributes.
#' @param n_draws Networks simulated from the ERGM per sampled network and
#'   iteration.
#' @param burnin MCMC steps before the first draw for each sampled network.
#' @param interval MCMC steps between draws.
#' @param tol Relative tolerance on the mean degree.
#' @param max_iter Maximum number of Newton steps.
#'
#' @return An object of class `pow_calibration`: a list with
#'   * `edges`: the calibrated edges coefficient \eqn{\theta_e};
#'   * `edges_logn`: \eqn{\beta}, from the prior;
#'   * `target`: the target mean degree \eqn{k^*};
#'   * `mean_degree`: the mean degree \eqn{\bar k} reached at `edges`;
#'   * `trace`: a data frame with one row per iteration (`iter`, `edges`,
#'     `mean_degree`);
#'   * `prior`, `spec`: the inputs.
#'
#' @examples
#' \donttest{
#' prior <- pow_net_prior(
#'   size           ~ uniform(20, 60),
#'   mean_degree    ~ 3,
#'   edges_logn     ~ -1,
#'   node('gender') ~ bernoulli(p = 0.5)
#' )
#' spec <- pow_spec(~ 0.5 * nodematch('gender'))
#' cal <- pow_calibrate(prior, spec, n_setups = 10)
#' cal
#' pow_calc(pow_information(prior, spec, calibration = cal, n_setups = 10))
#' }
#' @export
pow_calibrate <- function(
    prior,
    spec,
    n_setups = 20L,
    n_draws  = 10L,
    burnin   = 10000L,
    interval = 1024L,
    tol      = 0.02,
    max_iter = 20L
) {
  stopifnot(
    inherits(prior, "pow_net_prior"),
    inherits(spec, "pow_spec"),
    n_setups >= 2L,
    n_draws >= 2L,
    tol > 0,
    max_iter >= 1L
  )
  if (!pow_is_calibrated(prior)) {
    stop("`prior` is conditional (`conditional = TRUE`), so each network is ",
         "conditioned on its own edge count and there is no edges coefficient ",
         "to calibrate. Drop `conditional = TRUE` and give a single ",
         "`mean_degree` target to use the regular ERGM.", call. = FALSE)
  }

  target <- prior$mean_degree$args$value
  beta <- prior$edges_logn
  c_deg <- if (prior$directed) 1 else 2
  ctl <- ergm::control.simulate.formula(
    MCMC.burnin   = burnin,
    MCMC.interval = interval
  )

  idx <- pow_draw_index(prior, n_setups)
  sizes <- pow_draw_sizes(prior, n_setups, idx)
  if (target >= mean(sizes - 1)) {
    stop("A mean degree of ", target, " is not reachable: the networks have ",
         mean(sizes), " nodes on average, so their mean degree is below ",
         mean(sizes - 1), ".", call. = FALSE)
  }
  theta <- NULL
  bases <- lapply(seq_along(sizes), function(j) {
    size <- sizes[j]
    base <- pow_random_graph(
      size,
      pow_draw_edges(prior, size, idx[j]),
      directed = prior$directed,
      attrs    = pow_draw_attrs(prior, size, idx[j])
    )
    th <- pow_resolve_spec(spec, base)
    if (is.null(theta)) theta <<- th
    if (!identical(names(th), names(theta))) {
      pow_stop_levels(names(theta), names(th))
    }
    base
  })

  bern <- function(te) {
    mean((sizes - 1) * stats::plogis(te + beta * log(sizes))) - target
  }
  te <- stats::uniroot(bern, c(-50, 50), tol = 1e-8)$root

  # The state every iteration starts from: common random numbers.
  rng <- get(".Random.seed", envir = globalenv())
  # A draw this dense when the target is sparse means the model has collapsed.
  dense <- pmax(0.5, 2 * target / (sizes - 1))

  trace <- data.frame(iter = integer(0), edges = numeric(0),
                      mean_degree = numeric(0))
  converged <- FALSE
  # The mean degree rises with the edges coefficient, so the iterates bracket
  # the answer: below `hi` every value tried was too dense (or collapsed), above
  # `lo` too sparse. A Newton step that leaves the bracket is replaced by its
  # midpoint, so an overshoot into a degenerate region is walked back rather
  # than ending the calibration.
  lo <- -Inf
  hi <- Inf
  collapsed_last <- 0
  for (it in seq_len(max_iter)) {
    assign(".Random.seed", rng, envir = globalenv())
    e <- lapply(seq_along(bases), function(j) {
      st <- tryCatch(
        pow_sim_stats(spec, bases[[j]], theta, n_draws, ctl,
                      edges = te + beta * log(sizes[j])),
        error = function(err) {
          stop("Simulation failed during calibration: ",
               conditionMessage(err), call. = FALSE)
        })
      st[, "edges"]
    })
    k_j <- vapply(seq_along(e), function(j) mean(c_deg * e[[j]] / sizes[j]),
                  numeric(1))
    kbar <- mean(k_j)
    trace[it, ] <- list(it, te, kbar)

    dyads <- sizes * (sizes - 1) / c_deg
    collapsed_last <- mean(unlist(lapply(seq_along(e), function(j) {
      e[[j]] / dyads[j] >= dense[j]
    })))
    collapsed <- collapsed_last > 0.1

    if (!collapsed && abs(kbar - target) / target < tol) {
      converged <- TRUE
      break
    }
    if (collapsed || kbar > target) hi <- min(hi, te) else lo <- max(lo, te)

    deriv <- mean(vapply(seq_along(e), function(j) {
      c_deg * stats::var(e[[j]]) / sizes[j]
    }, numeric(1)))
    step <- if (!collapsed && is.finite(deriv) && deriv > 0) {
      (target - kbar) / deriv
    } else {
      sign(target - kbar)
    }
    if (collapsed) step <- -1
    nxt <- te + max(-1, min(1, step))
    if (nxt <= lo || nxt >= hi) {
      nxt <- if (is.finite(lo) && is.finite(hi)) (lo + hi) / 2 else
        if (is.finite(hi)) hi - 1 else lo + 1
    }
    te <- nxt
  }

  if (!converged && collapsed_last > 0.1) {
    stop("The simulated networks collapse to nearly complete graphs at ",
         "edges = ", format(trace$edges[nrow(trace)], digits = 4), " (",
         round(100 * collapsed_last), "% of draws), and no smaller edges ",
         "coefficient tried reached the target. The specification is ",
         "degenerate without the edge constraint: weaken the clustering or ",
         "star effects, or use `conditional = TRUE` in the prior to condition ",
         "on the edge count.", call. = FALSE)
  }

  if (!converged) {
    # The mean degrees on either side of the target, nearest first: a gap
    # between them that no edges coefficient fills is the mark of a
    # near-degenerate model.
    below <- trace[trace$mean_degree < target, ]
    above <- trace[trace$mean_degree > target, ]
    side <- function(d) {
      if (!nrow(d)) return("none")
      i <- which.min(abs(d$mean_degree - target))
      paste0(format(d$mean_degree[i], digits = 3), " at edges = ",
             format(d$edges[i], digits = 3))
    }
    stop("The edges coefficient did not reach a mean degree of ", target,
         " within ", max_iter, " iterations (last: ",
         format(kbar, digits = 4), " at edges = ",
         format(trace$edges[nrow(trace)], digits = 4), "; closest below: ",
         side(below), ", above: ", side(above), "). The specification may be ",
         "near-degenerate without the edge constraint, so that no edges ",
         "coefficient gives this mean degree; raise `max_iter` or `n_draws`, ",
         "weaken the effects, or use `conditional = TRUE` in the prior.",
         call. = FALSE)
  }

  structure(list(
    edges       = te,
    edges_logn  = beta,
    target      = target,
    mean_degree = kbar,
    trace       = trace,
    prior       = prior,
    spec        = spec
  ), class = "pow_calibration")
}

#' @export
print.pow_calibration <- function(x, ...) {
  cat("ergmpow calibration: edges = ", format(x$edges, digits = 4),
      ", edges_logn = ", format(x$edges_logn), "\n", sep = "")
  cat("  mean degree ", format(x$mean_degree, digits = 4), " (target ",
      format(x$target), ") after ", nrow(x$trace), " iteration",
      if (nrow(x$trace) != 1L) "s", "\n", sep = "")
  invisible(x)
}

#' Calibration to use for a regular-ERGM prior
#'
#' Runs pow_calibrate() with its defaults when `calibration` is `NULL`, and
#' otherwise checks that it was made for the same prior and specification.
#'
#' @param calibration A `pow_calibration`, or `NULL`.
#' @param prior,spec The prior (in the regular, calibrated mode) and the
#'   specification.
#' @param ... Settings passed to pow_calibrate() when it runs.
#' @return A `pow_calibration`.
#' @noRd
pow_check_calibration <- function(calibration, prior, spec, ...) {
  if (is.null(calibration)) {
    calibration <- pow_calibrate(prior, spec, ...)
  }
  if (!inherits(calibration, "pow_calibration") ||
      !identical(pow_sig(calibration$prior), pow_sig(prior)) ||
      !identical(pow_sig(calibration$spec), pow_sig(spec))) {
    stop("`calibration` must come from pow_calibrate() with the same prior ",
         "and specification.", call. = FALSE)
  }
  calibration
}
