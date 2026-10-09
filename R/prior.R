# Generated using AI (Claude). Not yet reviewed by a human.

# Distribution DSL ------------------------------------------------------------
#
# The right-hand side of every formula passed to pow_net_prior() is evaluated in
# a dedicated environment holding the constructors below. They deliberately
# SHADOW base R: `binomial` is otherwise a GLM family, and evaluating
# `binomial(n = 2, p = 0.5)` against the base definition would silently produce
# something unusable. Evaluating in a restricted environment also means a typo
# raises "unknown distribution" rather than calling an arbitrary function.

#' Build a distribution object
#'
#' @param name Character. Name of the distribution, used when printing.
#' @param sampler Function of one argument `k` returning `k` draws.
#' @param args Named list of the arguments the user supplied.
#' @return An object of class `pow_dist`.
#' @noRd
new_pow_dist <- function(name, sampler, args) {
  structure(
    list(name = name, sampler = sampler, args = args),
    class = "pow_dist"
  )
}

#' @export
format.pow_dist <- function(x, ...) {
  a <- paste(names(x$args), unlist(lapply(x$args, function(z) {
    paste(format(z, digits = 3), collapse = ", ")
  })), sep = " = ", collapse = ", ")
  paste0(x$name, "(", a, ")")
}

#' @export
print.pow_dist <- function(x, ...) {
  cat(format(x), "\n", sep = "")
  invisible(x)
}

#' Distributions available inside `pow_net_prior()`
#'
#' These constructors are not exported as ordinary functions: they exist only
#' inside the environment in which `pow_net_prior()` evaluates the right-hand
#' side of its formulas. They shadow base R on purpose (`binomial` is otherwise
#' a GLM family), and a name that is not in this list is an error rather than a
#' call to whatever function happens to share it.
#'
#' Each is a probability distribution to draw from. With \eqn{X} a draw:
#'
#' \describe{
#'   \item{`uniform(min, max)`}{Continuous uniform on \eqn{[a, b]}, with
#'     \eqn{a} = `min` and \eqn{b} = `max`; density \eqn{1/(b - a)}. Requires
#'     \eqn{b \ge a}.}
#'   \item{`normal(mean, sd)`}{Gaussian, \eqn{X \sim N(\mu, \sigma^2)} with
#'     \eqn{\mu} = `mean` and \eqn{\sigma} = `sd`, with \eqn{\sigma \ge 0}.}
#'   \item{`binomial(n, p)`}{Number of successes in `n` trials,
#'     \eqn{P(X = x) = \binom{n}{x} p^x (1 - p)^{n - x}}, so
#'     `binomial(n = 2, p = 0.5)` yields values in \{0, 1, 2\}. For a plain
#'     binary attribute use `bernoulli()`.}
#'   \item{`bernoulli(p)`}{Binary, \eqn{P(X = 1) = p} and \eqn{P(X = 0) = 1 - p}.}
#'   \item{`poisson(lambda)`}{Counts, \eqn{P(X = x) = e^{-\lambda}
#'     \lambda^x / x!}, with \eqn{\lambda \ge 0}.}
#'   \item{`beta(shape1, shape2)`}{On \eqn{(0, 1)}, with density proportional to
#'     \eqn{x^{a - 1} (1 - x)^{b - 1}} where \eqn{a} = `shape1` and \eqn{b} =
#'     `shape2`, both positive. Convenient for density priors; its mean is
#'     \eqn{a / (a + b)}.}
#'   \item{`categorical(probs)`}{On \eqn{\{1, \dots, K\}} with
#'     \eqn{K} = `length(probs)`, \eqn{P(X = k) = p_k / \sum_j p_j}, so `probs`
#'     need not sum to one.}
#'   \item{`constant(value)`}{Degenerate: \eqn{X = } `value` always.}
#' }
#'
#' @name pow_distributions
#' @return An object of class `pow_dist`.
#' @examples
#' # A prior can use any of these on the right-hand side of a formula:
#' pow_net_prior(
#'   size           ~ poisson(40),
#'   density        ~ beta(2, 20),
#'   node('gender') ~ bernoulli(0.5),
#'   node('group')  ~ categorical(c(0.5, 0.3, 0.2))
#' )
NULL

pow_dist_env <- function() {
  # Arithmetic and `c()` are needed to write `normal(-1, 2)`, `uniform(1/10, 1/5)`
  # or `categorical(c(0.5, 0.3, 0.2))`. They live in a parent environment so the
  # distributions stay the only things listed as "available" in error messages,
  # while anything else (a typo, an arbitrary function) is still not found.
  ops <- new.env(parent = emptyenv())
  for (nm in c("+", "-", "*", "/", "^", "(", ":", "c")) {
    assign(nm, get(nm, envir = baseenv()), envir = ops)
  }
  e <- new.env(parent = ops)

  e$uniform <- function(min, max) {
    stopifnot(is.numeric(min), is.numeric(max), max >= min)
    new_pow_dist("uniform", function(k) runif(k, min, max),
                 list(min = min, max = max))
  }
  e$normal <- function(mean, sd) {
    stopifnot(is.numeric(mean), is.numeric(sd), sd >= 0)
    new_pow_dist("normal", function(k) rnorm(k, mean, sd),
                 list(mean = mean, sd = sd))
  }
  e$binomial <- function(n, p) {
    stopifnot(is.numeric(n), n >= 1, is.numeric(p), p >= 0, p <= 1)
    new_pow_dist("binomial", function(k) rbinom(k, size = n, prob = p),
                 list(n = n, p = p))
  }
  e$bernoulli <- function(p) {
    stopifnot(is.numeric(p), p >= 0, p <= 1)
    new_pow_dist("bernoulli", function(k) rbinom(k, size = 1, prob = p),
                 list(p = p))
  }
  e$poisson <- function(lambda) {
    stopifnot(is.numeric(lambda), lambda >= 0)
    new_pow_dist("poisson", function(k) stats::rpois(k, lambda),
                 list(lambda = lambda))
  }
  e$beta <- function(shape1, shape2) {
    stopifnot(is.numeric(shape1), shape1 > 0, is.numeric(shape2), shape2 > 0)
    new_pow_dist("beta", function(k) stats::rbeta(k, shape1, shape2),
                 list(shape1 = shape1, shape2 = shape2))
  }
  e$categorical <- function(probs) {
    stopifnot(is.numeric(probs), all(probs >= 0), sum(probs) > 0)
    probs <- probs / sum(probs)
    new_pow_dist("categorical",
                 function(k) sample.int(length(probs), k, TRUE, prob = probs),
                 list(probs = probs))
  }
  e$constant <- function(value) {
    new_pow_dist("constant", function(k) rep(value, length.out = k),
                 list(value = value))
  }
  e
}

# The prior object ------------------------------------------------------------

#' Describe the population of networks being sampled from
#'
#' A power calculation for an ERGM needs prior information about the networks
#' the researcher expects to collect. `pow_net_prior()` collects that
#' information as a set of formulas: one for the number of nodes, one for the
#' density, and optionally one per nodal attribute. Each right-hand side is a
#' probability distribution from [pow_distributions], so the prior states not a
#' single guess but a range the researcher considers plausible, and the power
#' that comes out is averaged over it.
#'
#' @section What is drawn, and how it is used:
#'
#' Every network in a sample is generated independently from the prior. For
#' network \eqn{i}:
#'
#' * **Size.** \eqn{N_i = \max\{5, \mathrm{round}(S_i)\}} with
#'   \eqn{S_i \sim} `size`. The floor of five nodes is there because an ERGM on
#'   a handful of nodes is not estimable.
#' * **Density.** \eqn{d_i \sim} `density`, clipped to
#'   \eqn{[10^{-4},\, 1 - 10^{-4}]}. With \eqn{D_i} the number of dyads
#'   (\eqn{N_i(N_i - 1)/2} undirected, \eqn{N_i(N_i - 1)} directed) the network
#'   has exactly
#'   \deqn{m_i = \mathrm{round}(d_i D_i)}
#'   edges, kept between 1 and \eqn{D_i - 1} so the network is neither empty nor
#'   complete. Density is a *tie probability among dyads*, not a count.
#' * **Attributes.** For each `node('name')`, every node \eqn{v} draws
#'   \eqn{x_{v} \sim} the stated distribution independently of all other nodes
#'   and networks. Nothing correlates attributes with ties except the model
#'   terms in the specification (for example `nodematch`).
#'
#' The density prior is not a nuisance. Each network gets a density drawn from
#' it, which fixes the network's number of edges, and networks are simulated and
#' fitted *conditional* on that edge count. This respects the density prior
#' exactly, avoids the edge-count degeneracy that makes unconstrained ERGM
#' sampling fragile, and means effect sizes are interpreted given the density.
#' The flip side is that `edges` is not a parameter of the model and cannot be
#' given an effect size in [pow_spec()].
#'
#' A specification can use any of the attributes a prior declares, and as many
#' as it likes. Those it does not name are drawn and attached to the networks
#' but play no part in the model. `categorical()` and `binomial()` attributes
#' take a handful of values, and a small network may not contain all of them;
#' terms whose levels come from such an attribute should name the levels (see
#' [pow_terms]).
#'
#' @param ... Two-sided formulas. The left-hand side must be `size`, `density`,
#'   or `node('name')`; the right-hand side a distribution from
#'   [pow_distributions]. `size` and `density` are required.
#' @param directed Logical. Are the networks directed? Determines which model
#'   terms are valid (`mutual`, for instance, needs directed networks).
#'
#' @return An object of class `pow_net_prior`, a list with elements `size`,
#'   `density`, `nodes` (a named list, possibly empty) and `directed`.
#'
#' @seealso [pow_distributions] for what can go on the right-hand side,
#'   [pow_sim_networks()] to draw networks from the prior,
#'   [pow_calc()] to run the power calculation.
#'
#' @examples
#' pow_net_prior(
#'   size           ~ uniform(20, 100),
#'   density        ~ uniform(0.05, 0.2),
#'   node('gender') ~ bernoulli(p = 0.5)
#' )
#' @export
pow_net_prior <- function(..., directed = FALSE) {

  specs <- list(...)
  if (!length(specs)) {
    stop("`pow_net_prior()` needs at least `size` and `density` formulas.",
         call. = FALSE)
  }
  is_formula <- vapply(specs, inherits, logical(1), what = "formula")
  if (!all(is_formula)) {
    stop("All arguments to `pow_net_prior()` must be two-sided formulas; ",
         "argument ", which(!is_formula)[1L], " is not.", call. = FALSE)
  }
  two_sided <- vapply(specs, length, integer(1)) == 3L
  if (!all(two_sided)) {
    stop("All formulas must be two-sided, e.g. `size ~ uniform(20, 100)`; ",
         "argument ", which(!two_sided)[1L], " is one-sided.", call. = FALSE)
  }

  env <- pow_dist_env()
  size <- NULL
  density <- NULL
  nodes <- list()

  for (f in specs) {
    lhs <- f[[2L]]
    rhs <- f[[3L]]

    dist <- tryCatch(
      eval(rhs, envir = env),
      error = function(e) {
        stop("Could not evaluate `", deparse(rhs), "`: ", conditionMessage(e),
             ".\nAvailable distributions: ",
             paste(sort(ls(env)), collapse = ", "), ".", call. = FALSE)
      }
    )
    if (!inherits(dist, "pow_dist")) {
      stop("The right-hand side of `", deparse(f), "` is not a distribution.",
           call. = FALSE)
    }

    if (is.symbol(lhs) && identical(as.character(lhs), "size")) {
      size <- dist
    } else if (is.symbol(lhs) && identical(as.character(lhs), "density")) {
      density <- dist
    } else if (is.call(lhs) && identical(as.character(lhs[[1L]]), "node")) {
      nm <- tryCatch(eval(lhs[[2L]], envir = baseenv()),
                     error = function(e) NULL)
      if (!is.character(nm) || length(nm) != 1L) {
        stop("`node()` needs a single attribute name, as in `node('gender')`; ",
             "got `", deparse(lhs), "`.", call. = FALSE)
      }
      nodes[[nm]] <- dist
    } else {
      stop("Unsupported left-hand side `", deparse(lhs), "`. ",
           "Use `size`, `density`, or `node('name')`.", call. = FALSE)
    }
  }

  if (is.null(size)) stop("A `size ~ ...` formula is required.", call. = FALSE)
  if (is.null(density)) stop("A `density ~ ...` formula is required.", call. = FALSE)

  new_pow_net_prior(size, density, nodes, directed)
}

#' Build a prior from distribution objects directly
#'
#' The formula DSL is the user-facing entry point; internal code that builds
#' priors programmatically does it here instead, rather than assembling
#' formulas only to parse them again.
#'
#' @param size,density `pow_dist` objects.
#' @param nodes Named list of `pow_dist` objects.
#' @param directed Logical.
#' @return A `pow_net_prior`.
#' @noRd
new_pow_net_prior <- function(size, density, nodes = list(), directed = FALSE) {
  structure(
    list(size = size, density = density, nodes = nodes,
         directed = isTRUE(directed)),
    class = "pow_net_prior"
  )
}

#' Distribution constructors, for internal programmatic use
#' @noRd
pow_dist_make <- function(name, ...) {
  e <- pow_dist_env()
  do.call(get(name, envir = e), list(...))
}

#' @export
print.pow_net_prior <- function(x, ...) {
  cat("A network prior for ", if (x$directed) "directed" else "undirected",
      " networks\n", sep = "")
  cat("  size    ~ ", format(x$size), "\n", sep = "")
  cat("  density ~ ", format(x$density), "\n", sep = "")
  if (length(x$nodes)) {
    for (nm in names(x$nodes)) {
      cat("  node('", nm, "') ~ ", format(x$nodes[[nm]]), "\n", sep = "")
    }
  } else {
    cat("  (no nodal attributes)\n")
  }
  invisible(x)
}

# Drawing from the prior ------------------------------------------------------

#' Draw network sizes from a prior
#'
#' Sizes are rounded to whole nodes and floored at 5: an ERGM on fewer than a
#' handful of nodes is not estimable, and letting such a draw through produces
#' an opaque failure much later in the pipeline.
#'
#' @param prior A `pow_net_prior` object.
#' @param n Number of sizes to draw.
#' @return An integer vector of length `n`.
#' @noRd
pow_draw_sizes <- function(prior, n) {
  as.integer(pmax(5L, round(prior$size$sampler(n))))
}

#' Draw a density from a prior
#'
#' @param prior A `pow_net_prior` object.
#' @param n Number of draws.
#' @return A numeric vector, each element strictly inside (0, 1).
#' @noRd
pow_draw_density <- function(prior, n = 1L) {
  pmin(pmax(prior$density$sampler(n), 1e-4), 1 - 1e-4)
}

#' Draw nodal attributes for one network
#'
#' @param prior A `pow_net_prior` object.
#' @param size Number of nodes.
#' @return A named list of attribute vectors, each of length `size`. Empty when
#'   the prior declares no attributes.
#' @noRd
pow_draw_attrs <- function(prior, size) {
  lapply(prior$nodes, function(d) d$sampler(size))
}
