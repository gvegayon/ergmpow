# Generated using AI (Claude). Not yet reviewed by a human.

#' Model terms in a specification
#'
#' A specification can use any `ergm` term whose coefficients are fixed:
#' `nodematch`, `nodefactor`, `nodemix`, `absdiff`, `mutual`, `kstar`,
#' `degree`, `gwesp`, `gwdsp`, `gwdegree` and so on. There is no list of
#' supported terms. Each term is passed to `ergm` as written, and `ergm` checks
#' it against networks drawn from the prior. See `ergm::ergmTerm` for what is
#' available.
#'
#' @section The model these terms define:
#'
#' A specification assigns an effect size \eqn{\theta_k} to each statistic
#' \eqn{s_k(y)} of the terms it uses. In the regular ERGM, the default, the
#' probability of a network with \eqn{N} nodes is
#'
#' \deqn{P(Y = y) \propto \exp\Big\{(\theta_e + \beta \log N)\,
#'   \mathrm{edges}(y) + \sum_k \theta_k\, s_k(y)\Big\},}
#'
#' with the edges coefficient \eqn{\theta_e} calibrated to the prior's mean
#' degree and \eqn{\beta} its `edges_logn` (see [pow_net_prior()]). In the
#' conditional ERGM (`conditional = TRUE` in the prior), the probability of a
#' network given that it has \eqn{m} edges is
#'
#' \deqn{P(Y = y \mid |y| = m) = \frac{\exp\{\sum_k \theta_k\, s_k(y)\}}
#'   {\sum_{y' : |y'| = m} \exp\{\sum_k \theta_k\, s_k(y')\}}.}
#'
#' Either way, read \eqn{\theta_k} as the log of the factor by which a
#' network's relative probability is multiplied for each extra unit of
#' \eqn{s_k}, with the number of edges and every other statistic held fixed. A positive value makes
#' networks that are rich in that statistic more likely than chance would, a
#' negative value less likely, and zero means the statistic carries no
#' information.
#'
#' @section Rules:
#'
#' The constraints come from the model, not from a list of terms.
#'
#' * **No `edges`.** In the regular ERGM, the default, the edges coefficient is
#'   calibrated to the prior's target mean degree by [pow_calibrate()], so it
#'   is not given here, and the size adjustment `edges_logn` of Krivitsky,
#'   Handcock and Morris (2011) goes in the prior. In the conditional ERGM
#'   (`conditional = TRUE`), every network is conditioned on its own edge
#'   count; the edges statistic is then constant, so an `edges` coefficient
#'   cannot be estimated either. The same holds there for any statistic that is
#'   a fixed multiple of the edge count, such as `kstar(1)`. Those are caught
#'   when the information matrix turns out singular.
#' * **Fixed decay.** A curved term, whose decay `ergm` would estimate, has more
#'   statistics than coefficients and cannot be simulated at a fixed effect
#'   size. Fix the decay: write `gwesp(0.5, fixed = TRUE)`, not `gwesp`.
#' * **One coefficient per statistic.** A term with several statistics, such as
#'   `nodefactor` with three levels or `degree(1:3)`, takes either one number,
#'   which is used for every statistic, or a vector with one value per
#'   statistic, in the order `ergm` reports them: `c(0.2, -0.3) *
#'   nodefactor('race', levels = I(2:3))`.
#' * **Fixed levels.** When a term's levels come from a nodal attribute, `ergm`
#'   chooses them from the values present in each network, and a small network
#'   may not contain every value. The statistics would then differ from one
#'   network to the next, and a pooled coefficient would mean different things
#'   in different networks. Name the levels explicitly whenever an attribute
#'   can take a value that a network might not contain, wrapping the values in
#'   `I()`: `levels = I(2:3)`. Without `I()`, `ergm` reads numbers as positions
#'   in the sorted list of values present, which again depends on the network.
#'   ergmpow stops with an error when it sees two networks give different
#'   statistics.
#' * **Attributes come from the prior.** A term can use any attribute the prior
#'   declares with `node('name')`, and as many of them as it likes.
#' * **Literal arguments.** Term arguments are passed to `ergm` as text, so they
#'   must be literal values (`levels = I(2:3)`), not names of variables.
#'
#' Results are labelled by the statistic names `ergm` gives, for example
#' `nodematch.gender`, `gwesp.fixed.0.5` or `nodefactor.race.2`.
#'
#' @references
#' Krivitsky PN, Handcock MS, Morris M (2011). "Adjusting for Network Size and
#' Composition Effects in Exponential-Family Random Graph Models." *Statistical
#' Methodology*, 8(4), 319-339. \doi{10.1016/j.stamet.2011.01.005}
#'
#' @name pow_terms
#' @examples
#' pow_spec(~ 0.8 * nodematch('gender') + 0.3 * gwesp(0.5, fixed = TRUE))
#' pow_spec(~ -0.5 * gwdegree(0.5, fixed = TRUE) + c(0.2, -0.3) *
#'            nodefactor('race', levels = I(2:3)))
NULL

# Specification objects -------------------------------------------------------

#' @export
print.pow_spec <- function(x, ...) {
  cat("ergmpow model specification\n")
  for (i in seq_along(x$terms)) {
    cat("  ", paste(sprintf("%+.3f", x$coef[[i]]), collapse = ", "), " * ",
        x$terms[[i]], "\n", sep = "")
  }
  invisible(x)
}

#' Construct a model specification
#'
#' Builds a `pow_spec` object from a one-sided formula of effect sizes, e.g.
#' `~ 2 * mutual + 1 * nodematch('gender')`. This is the public entry point for
#' code that calls [pow_information()], [pow_sim_networks()], [pow_fit()] or
#' [pow_empirical()] directly. [pow_calc()] and [pow_curve()] also accept the
#' effect sizes inside a design formula, `prior ~ effects`, and parse it the
#' same way.
#'
#' @section What a specification means:
#'
#' Each `coefficient * term` pair says: the networks to be generated have
#' effect size \eqn{\theta_k} = `coefficient` on the statistic \eqn{s_k} of that
#' term, so that, given the number of edges,
#'
#' \deqn{P(Y = y) \propto \exp\Big\{\sum_k \theta_k\, s_k(y)\Big\}.}
#'
#' These are the *true* values: [pow_sim_networks()] generates data from them
#' and [pow_empirical()] asks how often a sample of a given size detects each
#' one. See [pow_terms] for which terms can be used.
#'
#' @section Rules for the formula:
#'
#' * Each addend is `coefficient * term` or `term * coefficient`. A bare term
#'   has coefficient 1. Coefficients can be negative or fractional, and a term
#'   with several statistics can take a vector, `c(0.2, -0.3) * term`.
#' * Terms are joined with `+`. Subtraction is rejected, because it is
#'   ambiguous next to negative coefficients; write `+ -1 * term`.
#' * A term may appear only once.
#' * Any `ergm` term with fixed coefficients can be used; the term is checked by
#'   `ergm` when it meets a network drawn from the prior. See [pow_terms] for
#'   the rules, in particular for curved terms and attribute levels.
#' * `edges` and `edges_logn` are rejected with an explanation: the number of
#'   edges is set by the mean-degree prior, and `edges_logn` belongs in the
#'   prior, not in the specification.
#'
#' Coefficients are evaluated in the formula's environment, so they can be
#' variables.
#'
#' @param formula A one-sided formula giving effect sizes as
#'   `coefficient * term`, separated by `+`. A bare term (no coefficient) is
#'   given an effect size of 1.
#'
#' @return An object of class `pow_spec`: a list with `terms` (the `ergm` terms
#'   as text) and `coef` (a list with the effect sizes of each term).
#'
#' @examples
#' pow_spec(~ 0.8 * nodematch('gender') + 0.3 * gwesp(0.5, fixed = TRUE))
#' pow_spec(~ 2 * mutual + 1 * nodematch('gender'))
#' @export
pow_spec <- function(formula) {
  if (!inherits(formula, "formula") || length(formula) != 2L) {
    stop("`formula` must be one-sided, e.g. ",
         "`~ 2 * mutual + 1 * nodematch('gender')`.", call. = FALSE)
  }
  pow_parse_spec(formula[[2L]], env = environment(formula))
}

# Parsing ---------------------------------------------------------------------

#' Flatten a `+` expression into its addends
#' @noRd
pow_split_plus <- function(e) {
  if (is.call(e) && identical(as.character(e[[1L]]), "+")) {
    if (length(e) == 3L) return(c(pow_split_plus(e[[2L]]), pow_split_plus(e[[3L]])))
    return(pow_split_plus(e[[2L]]))               # unary plus
  }
  if (is.call(e) && identical(as.character(e[[1L]]), "-") && length(e) == 3L) {
    stop("Use explicit negative coefficients (e.g. `-1 * mutual`) rather than ",
         "subtraction in a model specification.", call. = FALSE)
  }
  list(e)
}

#' Parse an effect-size specification
#'
#' Turns an expression such as `2 * mutual + 1 * nodematch('gender')` into a
#' `pow_spec` object. Each addend is either `coefficient * term` or a bare term,
#' in which case the coefficient is 1. Terms are kept as text; `ergm` checks
#' them later, against a network (see pow_resolve_spec()).
#'
#' @param e An unevaluated expression (the right-hand side of the design formula).
#' @param env Environment the coefficients are evaluated in.
#' @return A `pow_spec`.
#' @noRd
pow_parse_spec <- function(e, env = baseenv()) {

  read_coef <- function(x) {
    v <- suppressWarnings(tryCatch(eval(x, env), error = function(err) NULL))
    if (is.numeric(v) && length(v) && all(is.finite(v))) as.numeric(v) else NULL
  }

  terms <- character(0)
  coefs <- list()
  for (p in pow_split_plus(e)) {
    if (is.call(p) && identical(as.character(p[[1L]]), "*") && length(p) == 3L) {
      # Accept both `2 * mutual` and `mutual * 2`.
      cf <- read_coef(p[[2L]])
      term <- p[[3L]]
      if (is.null(cf)) {
        cf <- read_coef(p[[3L]])
        term <- p[[2L]]
      }
      if (is.null(cf)) {
        stop("Could not read an effect size from `", deparse(p), "`.", call. = FALSE)
      }
    } else {
      cf <- 1
      term <- p
    }

    if (!is.symbol(term) && !is.call(term)) {
      stop("Cannot interpret `", deparse(term), "` as a model term.", call. = FALSE)
    }
    nm <- as.character(if (is.call(term)) term[[1L]] else term)
    if (identical(nm, "edges")) {
      stop("`edges` cannot be given an effect size: the number of edges is set ",
           "by the mean-degree prior (`mean_degree ~ ...` in pow_net_prior()), ",
           "through an edges coefficient calibrated to the mean degree or, ",
           "with `conditional = TRUE`, by fixing each network's edge count. ",
           "Remove it from the specification.", call. = FALSE)
    }
    if (identical(nm, "edges_logn")) {
      stop("`edges_logn` is not an effect to test: it is a fixed coefficient ",
           "that belongs in the prior, as `edges_logn ~ -1` in ",
           "pow_net_prior() (-1 by default). Remove it from the ",
           "specification.", call. = FALSE)
    }

    txt <- paste(deparse(term, width.cutoff = 500L), collapse = "")
    if (txt %in% terms) {
      stop("Term `", txt, "` appears more than once.", call. = FALSE)
    }
    terms <- c(terms, txt)
    coefs[[length(coefs) + 1L]] <- cf
  }

  structure(list(terms = terms, coef = coefs), class = "pow_spec")
}

# Matching a specification to a network ----------------------------------------

#' Effect sizes of a specification, by statistic, on a given network
#'
#' What a term's statistics are called, and how many there are, depends on the
#' network: on its directedness and on the values its nodal attributes take.
#' This asks `ergm` for each term's statistics on `net` and attaches the
#' specification's coefficients to them, so that every error a term can raise
#' (unknown term, wrong directedness, missing attribute, curved term, wrong
#' number of coefficients) surfaces here, naming the term.
#'
#' @param spec A `pow_spec`.
#' @param net A `network` object, drawn from the prior.
#' @return A named numeric vector: one effect size per statistic, named as
#'   `ergm` names the statistic, in the order of the specification.
#' @noRd
pow_resolve_spec <- function(spec, net) {
  if (!length(spec$terms)) stop("The model specification is empty.", call. = FALSE)

  theta <- unlist(lapply(seq_along(spec$terms), function(i) {
    txt <- spec$terms[[i]]
    env <- new.env(parent = baseenv())
    env$net <- net
    m <- tryCatch(
      suppressMessages(ergm::ergm_model(as.formula(paste("net ~", txt), env = env), net)),
      error = function(e) {
        stop("Term `", txt, "` cannot be used with these networks: ",
             conditionMessage(e), call. = FALSE)
      })
    if (ergm::is.curved(m)) {
      stop("Term `", txt, "` is curved: `ergm` would estimate its decay as a ",
           "separate parameter. ergmpow needs a fixed decay, e.g. `",
           sub("\\(.*$", "", txt), "(0.5, fixed = TRUE)`. See ?pow_terms.",
           call. = FALSE)
    }
    nms <- ergm::param_names(m, canonical = TRUE)
    cf <- spec$coef[[i]]
    if (length(cf) == 1L) cf <- rep(cf, length(nms))
    if (length(cf) != length(nms)) {
      stop("Term `", txt, "` has ", length(nms), " statistic(s) (",
           paste(nms, collapse = ", "), ") but ", length(spec$coef[[i]]),
           " effect size(s) were given. Give one value, or one per statistic.",
           call. = FALSE)
    }
    setNames(cf, nms)
  }))

  dup <- unique(names(theta)[duplicated(names(theta))])
  if (length(dup)) {
    stop("Statistic(s) ", paste0("`", dup, "`", collapse = ", "), " appear in ",
         "more than one term.", call. = FALSE)
  }
  theta
}

#' Resolve a specification on several networks and check they agree
#'
#' A pooled coefficient only means one thing if every network has the same
#' statistics. When a term takes its levels from the data, a network missing an
#' attribute value has fewer statistics than the others.
#'
#' @param spec A `pow_spec`.
#' @param nets A list of `network` objects.
#' @return The named effect sizes, as from pow_resolve_spec().
#' @noRd
pow_resolve_nets <- function(spec, nets) {
  theta <- NULL
  for (net in nets) {
    th <- pow_resolve_spec(spec, net)
    if (is.null(theta)) {
      theta <- th
    } else if (!identical(names(th), names(theta))) {
      pow_stop_levels(names(theta), names(th))
    }
  }
  theta
}

#' Error for networks whose statistics differ
#' @noRd
pow_stop_levels <- function(a, b) {
  stop("The model's statistics differ between networks: one has ",
       paste(a, collapse = ", "), "; another has ", paste(b, collapse = ", "),
       ". This happens when a term takes its levels from the data and a network ",
       "lacks one of an attribute's values. Name the levels explicitly, e.g. ",
       "`nodefactor('race', levels = I(2:3))`. See ?pow_terms.", call. = FALSE)
}

#' Draw one network from a prior and resolve the specification on it
#'
#' Used to check a specification against a prior up front, before any
#' simulation, so that a bad term fails at once with `ergm`'s explanation.
#' @noRd
pow_resolve_prior <- function(prior, spec) {
  size <- pow_draw_sizes(prior, 1L)
  net <- pow_random_graph(size, pow_draw_edges(prior, size),
                          directed = prior$directed,
                          attrs = pow_draw_attrs(prior, size))
  pow_resolve_spec(spec, net)
}

# Formula construction --------------------------------------------------------

#' Single-network formula for a specification
#'
#' The right-hand side is the specification's terms, in order, which is the
#' order of the statistics returned by pow_resolve_spec().
#'
#' @param spec A `pow_spec`.
#' @param net A `network` object. The formula's left-hand side refers to it.
#' @param edges Logical. Put `edges` first, for the unconditional model of the
#'   calibrated mode.
#' @return A two-sided formula.
#' @noRd
pow_net_formula <- function(spec, net, edges = FALSE) {
  env <- new.env(parent = baseenv())
  env$net <- net
  terms <- c(if (edges) "edges", spec$terms)
  as.formula(paste("net ~", paste(terms, collapse = " + ")), env = env)
}
