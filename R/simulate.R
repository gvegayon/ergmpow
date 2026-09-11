# Generated using AI (Claude). Not yet reviewed by a human.

# Network generation ----------------------------------------------------------

#' Per-network edges coefficients implied by a specification
#'
#' Each network gets its own baseline propensity for a tie:
#'
#' \deqn{\theta^{edges}_i = \theta_{edges} + \theta_{logn}(\log n_i - \overline{\log n})}
#'
#' This *is* the Krivitsky, Handcock and Morris (2011) generative model: the
#' log-odds of a tie shifts with network size, so density falls as networks grow
#' (for a negative size coefficient). Centring the log size means
#' \eqn{\theta_{edges}} is the value at the average-size network.
#'
#' @param sizes Integer vector of network sizes.
#' @param theta_edges Baseline edges coefficient.
#' @param theta_logn Coefficient on centred log size. Zero means no size effect.
#' @return A numeric vector of edges coefficients, one per network.
#' @noRd
pow_edges_coef <- function(sizes, theta_edges, theta_logn = 0) {
  theta_edges + theta_logn * (log(sizes) - mean(log(sizes)))
}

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
#' ERGMs sampled over a wide parameter range can collapse onto a near-empty or
#' near-complete graph, or onto a dense core surrounded by isolates. Such a draw
#' carries almost no information about the parameter that produced it and would
#' contribute a meaningless fit, so it is rejected and redrawn.
#'
#' This check matters more than it would under edge-count-conditional
#' simulation, where the density is pinned by construction. Simulation here is
#' unconstrained (see `pow_sim_networks()`), so density is free to run away.
#'
#' @param net A `network` object.
#' @return `TRUE` when the network should be rejected.
#' @noRd
pow_is_degenerate <- function(net) {
  n <- network::network.size(net)
  if (n < 5L) return(TRUE)

  d <- network::network.density(net)
  if (!is.finite(d) || d < 0.002 || d > 0.6) return(TRUE)

  el <- network::as.edgelist(net)
  if (nrow(el) == 0L) return(TRUE)

  # Most of the graph isolated, or all edges packed into a handful of nodes.
  active <- length(unique(as.vector(el)))
  active / n < 0.1
}

#' Simulate a sample of networks from a prior and a specification
#'
#' Draws `n_networks` network sizes and nodal attributes from `prior`, then
#' simulates an ERGM from the specification's effect sizes. Each network gets
#' its own edges coefficient, shifted by centred log size so that density
#' changes with size exactly as the Krivitsky size adjustment describes.
#'
#' @section Why simulation is unconstrained:
#'
#' An earlier version simulated conditional on the edge count, with each
#' network's density read off `plogis(theta_edges)`. That is inconsistent with
#' fitting unconditionally, and it biases everything: the density implied by
#' `theta_edges` alone ignores what the other terms contribute to the linear
#' predictor. Measured on `theta_edges = -2.2` with
#' `nodematch = 0.9` at a 50/50 binary attribute, the edges coefficient alone
#' implies a density of 0.100 while the full model implies 0.157; fitting the
#' resulting networks returned `edges = -2.60` and `nodematch = 0.70` against
#' truths of -2.2 and 0.9, with confidence intervals missing both.
#'
#' Under an edge-count constraint `theta_edges` is not part of the
#' data-generating process at all, so it has no true value to recover and
#' `edges_logn` would have a true effect of exactly zero. Simulating
#' unconstrained makes every coefficient in the dictionary a genuine parameter
#' that the fit recovers without bias.
#'
#' The density prior is therefore a prior on `theta_edges`, via
#' `theta_edges = qlogis(d)`. The density actually realised also reflects the
#' other terms and is returned as the `"density"` attribute for diagnosis.
#'
#' @param prior A `pow_net_prior` object, from [pow_net_prior()].
#' @param spec A model specification. Must include an `edges` effect size.
#' @param n_networks Number of networks to simulate.
#' @param sizes Optional integer vector of network sizes. When supplied it
#'   overrides the prior's size distribution, which is how a design point holds
#'   sizes fixed across replicates.
#' @param burnin MCMC burn-in for each network.
#' @param max_tries Redraws allowed per network before a degenerate draw is
#'   accepted with a warning.
#'
#' @return A list of `network` objects, with attributes `"density"` (realised
#'   densities), `"sizes"`, and `"degenerate"` (logical, whether each network
#'   was still degenerate when accepted).
#'
#' @references
#' Krivitsky PN, Handcock MS, Morris M (2011). "Adjusting for Network Size and
#' Composition Effects in Exponential-Family Random Graph Models." *Statistical
#' Methodology*, 8(4), 319-339. \doi{10.1016/j.stamet.2011.01.005}
#'
#' @examples
#' \donttest{
#' prior <- pow_net_prior(
#'   size           ~ uniform(20, 40),
#'   density        ~ uniform(0.08, 0.15),
#'   node('gender') ~ bernoulli(p = 0.5)
#' )
#' spec <- ergmpow:::pow_parse_spec(
#'   quote(-2.2 * edges + 0.8 * nodematch('gender')), directed = FALSE
#' )
#' nets <- pow_sim_networks(prior, spec, n_networks = 3)
#' vapply(nets, network::network.size, numeric(1))
#' }
#' @export
pow_sim_networks <- function(prior, spec, n_networks, sizes = NULL,
                             burnin = 20000, max_tries = 5L) {

  stopifnot(inherits(prior, "pow_net_prior"), inherits(spec, "pow_spec"))
  if (!"edges" %in% names(spec$theta)) {
    stop("The specification must include an `edges` effect size; it sets the ",
         "baseline propensity for a tie.", call. = FALSE)
  }

  if (is.null(sizes)) sizes <- pow_draw_sizes(prior, n_networks)
  sizes <- as.integer(sizes)
  stopifnot(length(sizes) == n_networks)

  edges_coef <- pow_edges_coef(
    sizes,
    theta_edges = spec$theta[["edges"]],
    theta_logn  = if ("edges_logn" %in% names(spec$theta)) spec$theta[["edges_logn"]] else 0
  )

  sim <- pow_sim_formula(spec)          # everything except edges / edges_logn
  directed <- prior$directed

  nets <- vector("list", n_networks)
  degen <- logical(n_networks)

  for (i in seq_len(n_networks)) {
    size <- sizes[i]
    # Start the chain near the density the edges coefficient alone implies. The
    # other terms move it from there; the burn-in carries that.
    start_d <- stats::plogis(edges_coef[i])
    ndyads <- if (directed) size * (size - 1) else size * (size - 1) / 2

    ok <- FALSE
    for (attempt in seq_len(max_tries)) {
      base <- pow_random_graph(size, round(start_d * ndyads), directed = directed,
                               attrs = pow_draw_attrs(prior, size))

      terms_txt <- c("edges", if (!is.null(sim$formula)) {
        attr(terms(sim$formula), "term.labels")
      })
      frm_txt <- paste("base ~", paste(terms_txt, collapse = " + "))
      env <- new.env(parent = baseenv())
      env$base <- base
      frm <- as.formula(frm_txt, env = env)

      net <- suppressMessages(suppressWarnings(
        ergm::simulate_formula(
          frm, coef = c(edges_coef[i], sim$coef), nsim = 1L,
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

# Fitting ---------------------------------------------------------------------

#' Map ergm.multi coefficient names back onto dictionary keys
#'
#' `ergm.multi` labels coefficients as `N(<lm>)~<term>`, e.g. `N(1)~edges`,
#' `N(1)~gwesp.fixed.0.5`, `N(I(log(n) - mean(log(n))))~edges`. The size
#' adjustment is recognised first, because its `lm` part contains parentheses of
#' its own and would otherwise confuse the prefix strip.
#'
#' @param nms Character vector of coefficient names.
#' @return Character vector of dictionary keys; `NA` for anything unrecognised.
#' @noRd
pow_map_coef_names <- function(nms) {
  vapply(nms, function(x) {
    if (grepl("log(n)", x, fixed = TRUE)) return("edges_logn")
    body <- sub("^N\\(1\\)~", "", x)
    if (identical(body, "edges")) return("edges")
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
#' `parallel = 0` because the replicate loop already saturates the cores, and
#' nested parallelism would only thrash.
#'
#' `MCMLE.maxit` is cut to 10 from the default 60. On a badly-conditioned
#' specification MCMLE does not reliably improve with more iterations: on one
#' five-network sample, 5 iterations converged in 3.9 seconds with sensible
#' estimates, while 20 iterations spent 114 seconds and failed. Capping it
#' bounds the cost of the fits that were never going to succeed.
#'
#' @param maxit Maximum MCMLE iterations.
#' @param ... Further arguments to [ergm::control.ergm()].
#' @return An `ergm` control object.
#' @export
#' @examples
#' str(pow_control(), max.level = 0)
pow_control <- function(maxit = 10L, ...) {
  ergm::control.ergm(parallel = 0, MCMLE.maxit = maxit, ...)
}

#' Fit one multilevel ERGM
#'
#' Fits the pooled model implied by `spec` across a list of networks, using
#' [ergm.multi::Networks()] to combine them and `N()` to evaluate terms on each.
#'
#' The `ergm` control object is a parameter so the fitting procedure can be
#' swapped without touching the rest of the pipeline; it also forms part of the
#' cache key, so changing it invalidates cached fits rather than silently
#' reusing them. It defaults to `parallel = 0` because the surrounding
#' replicate loop already saturates the available cores, and nested parallelism
#' would only thrash.
#'
#' MPLE is deliberately *not* used here despite being roughly a hundred times
#' faster. Its point estimates are close to MCMLE's, but its standard errors for
#' dyad-dependent terms are far too small -- measured at roughly half the MCMLE
#' value for `gwesp` -- which would inflate every power estimate that depends on
#' them.
#'
#' @param nets A list of `network` objects.
#' @param spec A model specification.
#' @param control An `ergm` control object.
#' @param alpha Significance level for the Wald tests.
#' @param timeout Wall-clock seconds after which a fit is abandoned. MCMLE on a
#'   badly-conditioned specification can grind for minutes and still not
#'   converge; such a fit is discarded anyway, so there is no reason to pay for
#'   it. `Inf` disables the guard.
#'
#' @return A data frame with one row per estimated coefficient: `key`,
#'   `estimate`, `se`, `truth`, `reject`, `covered`. Carries attributes
#'   `"converged"` (logical) and `"message"` (character, `NA` on success).
#'   On failure, a zero-row data frame with `converged = FALSE`.
#'
#' @examples
#' \donttest{
#' prior <- pow_net_prior(size ~ uniform(20, 30), density ~ uniform(0.1, 0.15),
#'                        node('gender') ~ bernoulli(p = 0.5))
#' spec  <- ergmpow:::pow_parse_spec(
#'   quote(-2.2 * edges + 0.8 * nodematch('gender')), directed = FALSE)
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

  # A hard wall-clock guard. MCMLE on a badly-conditioned specification can
  # grind for minutes and still not converge -- measured at 114s for a failed
  # fit on five networks. Such a fit is discarded anyway, so there is no reason
  # to pay for it. ergm returns to R between MCMLE iterations, which is where
  # the limit fires.
  if (is.finite(timeout) && timeout > 0) {
    setTimeLimit(elapsed = timeout, transient = TRUE)
    on.exit(setTimeLimit(elapsed = Inf), add = TRUE)
  }

  fit <- tryCatch({
    NN <- ergm.multi::Networks(nets)
    env <- new.env(parent = baseenv())
    env$NN <- NN
    frm <- as.formula(
      paste0("NN ", paste(deparse(pow_spec_formula(spec)), collapse = "")),
      env = env
    )
    suppressMessages(suppressWarnings(ergm::ergm(frm, control = control)))
  }, error = function(e) e)

  if (inherits(fit, "error")) return(empty(conditionMessage(fit)))

  est <- coef(fit)
  vc <- tryCatch(vcov(fit), error = function(e) NULL)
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

  conv <- tryCatch(!isTRUE(fit$failure), error = function(e) TRUE)
  finite_se <- all(is.finite(out$se)) && all(out$se > 0)

  # Degeneracy that slipped past the simulator shows up here as coefficients
  # far outside any plausible range; values of order 1e4 have been observed
  # from collapsed samples. Treating such a fit as converged would feed
  # nonsense into the training data.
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

# Calibration -----------------------------------------------------------------

#' Calibrate the edges coefficient to hit a target density
#'
#' The other terms in a model contribute to the linear predictor, so the density
#' actually realised is higher (or lower) than `plogis(theta_edges)`. Left
#' uncalibrated, a `gwesp` of 0.49 against a density prior of 0.10-0.15 produced
#' networks at density 0.26 -- ignoring the prior the user supplied, and making
#' every MCMLE fit far more expensive, since MCMC cost scales with the number of
#' edges.
#'
#' This runs a short fixed-point iteration on the logit scale: simulate, measure
#' the density obtained, and shift `theta_edges` by the logit gap. It converges
#' in two or three steps, and costs a handful of single-network simulations per
#' configuration rather than per replicate.
#'
#' The calibrated value is then the *true* `theta_edges` for that configuration:
#' it is a known constant that the fit recovers, so power for `edges` remains
#' well defined.
#'
#' @param prior A `pow_net_prior` object.
#' @param spec A model specification.
#' @param target Target density. Defaults to the midpoint of the prior.
#' @param size Network size to calibrate at. Defaults to the prior's mean size.
#' @param iter Fixed-point iterations.
#' @param reps Networks simulated per iteration.
#'
#' @return `spec` with its `edges` effect size replaced by the calibrated value.
#' @noRd
pow_calibrate_edges <- function(prior, spec, target = NULL, size = NULL,
                                iter = 3L, reps = 2L) {

  if (is.null(target)) {
    target <- mean(c(prior$density$args$min %||% 0.1,
                     prior$density$args$max %||% 0.1))
  }
  if (is.null(size)) {
    size <- round(mean(c(prior$size$args$min %||% 30, prior$size$args$max %||% 30)))
  }
  target <- min(max(target, 1e-3), 0.9)
  sizes <- rep(as.integer(size), reps)

  for (i in seq_len(iter)) {
    nets <- tryCatch(
      suppressWarnings(pow_sim_networks(prior, spec, reps, sizes = sizes,
                                        burnin = 5000, max_tries = 1L)),
      error = function(e) NULL
    )
    if (is.null(nets)) break

    realised <- mean(vapply(nets, network::network.density, numeric(1)))
    realised <- min(max(realised, 1e-4), 1 - 1e-4)
    gap <- stats::qlogis(target) - stats::qlogis(realised)
    if (!is.finite(gap) || abs(gap) < 0.02) break

    # Damped, so a noisy single measurement cannot send the coefficient flying.
    spec$theta[["edges"]] <- spec$theta[["edges"]] + 0.9 * gap
  }

  spec
}
