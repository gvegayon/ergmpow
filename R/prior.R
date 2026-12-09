# Generated using AI (Claude). Not yet reviewed by a human.

# Distribution DSL ------------------------------------------------------------
#
# The right-hand side of every formula passed to pow_net_prior() is evaluated in
# a dedicated environment holding the constructors below. They deliberately
# SHADOW base R: `binomial` is otherwise a GLM family, and evaluating
# `binomial(n = 2, p = 0.5)` against the base definition would silently produce
# something unusable. Evaluating in a restricted environment also means a typo
# raises "unknown distribution" rather than calling an arbitrary function.
# Variables, unlike functions, come from the formula's environment: see
# pow_inline_vars().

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
#'     `shape2`, both positive. Its mean is \eqn{a / (a + b)}.}
#'   \item{`gamma(shape, rate)`}{On \eqn{(0, \infty)}, with density proportional
#'     to \eqn{x^{a - 1} e^{-b x}} where \eqn{a} = `shape` and \eqn{b} = `rate`,
#'     both positive. Convenient for mean-degree priors; its mean is
#'     \eqn{a / b}.}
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
#'   mean_degree    ~ gamma(shape = 8, rate = 2),
#'   node('gender') ~ bernoulli(0.5),
#'   node('group')  ~ categorical(c(0.5, 0.3, 0.2)),
#'   conditional    = TRUE   # a mean-degree distribution needs the conditional ERGM
#' )
NULL

#' Replace the variables of a prior expression by their values
#'
#' Only the functions of the DSL may be called in a prior, but the values passed
#' to them can come from the caller: `size ~ uniform(n_min, n_max)` with `n_min`
#' and `n_max` defined where the formula was written. Every symbol that is not
#' in a function position is looked up in `env`, the formula's environment, and
#' replaced by its value; function names are left alone, so they still resolve
#' only against pow_dist_env().
#'
#' @param x An unevaluated expression.
#' @param env The environment variables are looked up in.
#' @return `x` with its variables inlined.
#' @noRd
pow_inline_vars <- function(x, env) {
  if (is.symbol(x)) {
    nm <- as.character(x)
    if (nzchar(nm) && exists(nm, envir = env)) return(get(nm, envir = env))
    return(x)
  }
  if (!is.call(x)) return(x)
  # In `pars$n`, `n` is a name, not a variable.
  idx <- seq_along(x)[-1L]
  if (identical(x[[1L]], as.name("$"))) idx <- 2L
  # `x[i] <- list(v)` rather than `x[[i]] <- v`: assigning a NULL value with
  # `[[<-` would drop the argument from the call instead of passing NULL.
  for (i in idx) {
    if (!is.null(x[[i]])) x[i] <- list(pow_inline_vars(x[[i]], env))
  }
  x
}

pow_dist_env <- function() {
  # Arithmetic and `c()` are needed to write `normal(-1, 2)`, `uniform(1/10, 1/5)`
  # or `categorical(c(0.5, 0.3, 0.2))`. They live in a parent environment so the
  # distributions stay the only things listed as "available" in error messages,
  # while anything else (a typo, an arbitrary function) is still not found.
  ops <- new.env(parent = emptyenv())
  for (nm in c("+", "-", "*", "/", "^", "(", ":", "c", "[", "[[", "$")) {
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
  e$gamma <- function(shape, rate) {
    stopifnot(is.numeric(shape), shape > 0, is.numeric(rate), rate > 0)
    new_pow_dist("gamma", function(k) stats::rgamma(k, shape = shape, rate = rate),
                 list(shape = shape, rate = rate))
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
#' mean degree, and optionally one per nodal attribute. Each right-hand side is a
#' probability distribution from [pow_distributions], so the prior states not a
#' single guess but a range the researcher considers plausible, and the power
#' that comes out is averaged over it.
#'
#' @section Two modes:
#'
#' The prior also decides how the number of edges is handled.
#'
#' * **Regular ERGM** (the default, `conditional = FALSE`). The networks are
#'   unconditional ERGMs with an edges term. `mean_degree` must be a single
#'   number, `~ 3`, the *target* mean degree. Network \eqn{i} is drawn from
#'   \deqn{P(Y_i = y) \propto \exp\{(\theta_e + \beta \log N_i)\,
#'     \mathrm{edges}(y) + \theta^\top s(y)\},}
#'   where \eqn{\beta} is `edges_logn` and \eqn{\theta_e} the edges coefficient,
#'   which [pow_calibrate()] chooses so that the mean degree, averaged over the
#'   prior, equals the target. The edge count of each network is then random.
#'   `edges_logn` defaults to \eqn{\beta = -1} (Krivitsky, Handcock and Morris,
#'   2011), which keeps the expected mean degree roughly constant across network
#'   sizes; any other number can be given with `edges_logn ~ <number>`. This
#'   mode is also called *calibrated* in this documentation.
#' * **Conditional** (`conditional = TRUE`). `mean_degree ~ <distribution>`
#'   gives each network a mean degree drawn from the distribution, and so an
#'   exact number of edges, and every network is simulated and fitted
#'   conditional on that edge count. There is no edges coefficient, so
#'   `edges_logn` cannot be given. This is described in the next section.
#'
#' A bare number on the right-hand side is a fixed value: `mean_degree ~ 3` is
#' `mean_degree ~ constant(3)`.
#'
#' Variables are looked up where the formula is written, so a prior can be
#' built inside a loop or a function: with `n <- 50`, `size ~ uniform(n, 2 * n)`
#' and `node(attr) ~ bernoulli(p)` work as expected. Only the distributions of
#' [pow_distributions], arithmetic, `c()` and indexing (`x[i]`, `x[[i]]`,
#' `x$name`) can be called; any other function is an error.
#'
#' @section What is drawn, and how it is used:
#'
#' Every network in a sample is generated independently from the prior. For
#' network \eqn{i}:
#'
#' * **Size.** \eqn{N_i = \max\{5, \mathrm{round}(S_i)\}} with
#'   \eqn{S_i \sim} `size`. The floor of five nodes is there because an ERGM on
#'   a handful of nodes is not estimable.
#' * **Mean degree.** In the regular ERGM, the target \eqn{k^*}: the starting
#'   graph of each simulation has about \eqn{k^* N_i / 2} edges, and the
#'   edge count then moves freely, set by the calibrated edges coefficient. In
#'   the conditional mode, \eqn{k_i \sim} `mean_degree`, floored at zero, and the
#'   network has exactly
#'   \deqn{e_i = \mathrm{round}(k_i N_i / 2) \text{ (undirected)}, \qquad
#'     e_i = \mathrm{round}(k_i N_i) \text{ (directed)}}
#'   edges, kept between 1 and \eqn{D_i - 1}, with \eqn{D_i} the number of
#'   dyads (\eqn{N_i(N_i - 1)/2} undirected, \eqn{N_i(N_i - 1)} directed), so
#'   the network is neither empty nor complete. In a directed network
#'   \eqn{k_i} is the mean *out*-degree, which equals the mean in-degree.
#'   Its density is \eqn{e_i / D_i \approx k_i / (N_i - 1)}.
#' * **Attributes.** For each `node('name')`, every node \eqn{v} draws
#'   \eqn{x_{v} \sim} the stated distribution independently of all other nodes
#'   and networks. Nothing correlates attributes with ties except the model
#'   terms in the specification (for example `nodematch`).
#'
#' In the conditional mode, the mean-degree prior is not a nuisance. Each
#' network gets a mean degree
#' drawn from it, which fixes the network's number of edges, and networks are
#' simulated and fitted *conditional* on that edge count. This respects the
#' prior subject to rounding and clipping to feasible edge counts, avoids the
#' edge-count degeneracy that makes unconstrained ERGM
#' sampling fragile, and means effect sizes are interpreted given the number of
#' edges. The flip side is that `edges` is not a parameter of the model and
#' cannot be given an effect size in [pow_spec()].
#'
#' @section Why mean degree and not density:
#'
#' Real networks keep roughly the same number of contacts per person as they
#' grow, so their density falls with size. A density prior applied to networks
#' of 10 and of 100 nodes says very different things: a density of 0.1 is a
#' mean degree of 0.9 in the first and 9.9 in the second. A mean-degree prior
#' keeps the requested number of ties per node comparable across sizes.
#' Rounding and clipping can make the realized mean-degree distribution depend
#' on size: for example, a requested mean degree of 6 gives a mean degree of
#' 3.6 on five nodes, because the edge count is capped at nine. This matters
#' especially for small networks and priors with unbounded support, such as
#' `gamma(shape, rate)`.
#' To translate a density \eqn{d} at a typical size \eqn{N}, use
#' \eqn{k = d (N - 1)}.
#'
#' A specification can use any of the attributes a prior declares, and as many
#' as it likes. Those it does not name are drawn and attached to the networks
#' but play no part in the model. `categorical()` and `binomial()` attributes
#' take a handful of values, and a small network may not contain all of them;
#' terms whose levels come from such an attribute should name the levels (see
#' [pow_terms]).
#'
#' @param ... Two-sided formulas. The left-hand side must be `size`,
#'   `mean_degree`, `edges_logn`, or `node('name')`; the right-hand side a
#'   distribution from [pow_distributions], or a number for a fixed value.
#'   `size` and `mean_degree` are required. `edges_logn` takes a number, the
#'   fixed size adjustment of the regular ERGM (default -1); see "Two modes".
#' @param directed Logical. Are the networks directed? Determines which model
#'   terms are valid (`mutual`, for instance, needs directed networks).
#' @param conditional Logical. `FALSE` (the default) for the regular,
#'   unconditional ERGM; `TRUE` to condition every network on its own edge
#'   count. See "Two modes".
#'
#' @return An object of class `pow_net_prior`, a list with elements `size`,
#'   `mean_degree`, `nodes` (a named list, possibly empty), `directed` and
#'   `edges_logn` (`NULL` in the conditional mode, a number otherwise).
#'
#' @seealso [pow_distributions] for what can go on the right-hand side,
#'   [pow_sim_networks()] to draw networks from the prior,
#'   [pow_calc()] to run the power calculation.
#'
#' @examples
#' # A regular ERGM with a target mean degree of 3.
#' pow_net_prior(
#'   size           ~ uniform(20, 100),
#'   mean_degree    ~ 3,
#'   node('gender') ~ bernoulli(p = 0.5)
#' )
#'
#' # Conditional mode: each network's mean degree drawn from a distribution,
#' # and its edge count held fixed.
#' pow_net_prior(
#'   size           ~ uniform(20, 100),
#'   mean_degree    ~ uniform(3, 6),
#'   node('gender') ~ bernoulli(p = 0.5),
#'   conditional    = TRUE
#' )
#' @export
pow_net_prior <- function(..., directed = FALSE, conditional = FALSE) {

  stopifnot(is.logical(conditional), length(conditional) == 1L, !is.na(conditional))

  specs <- list(...)
  if (!length(specs)) {
    stop("`pow_net_prior()` needs at least `size` and `mean_degree` formulas.",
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
  mean_degree <- NULL
  edges_logn <- NULL
  nodes <- list()

  for (f in specs) {
    lhs <- f[[2L]]
    rhs <- f[[3L]]

    dist <- tryCatch(
      eval(pow_inline_vars(rhs, environment(f)), envir = env),
      error = function(e) {
        stop("Could not evaluate `", deparse(rhs), "`: ", conditionMessage(e),
             ".\nAvailable distributions: ",
             paste(sort(ls(env)), collapse = ", "), ".", call. = FALSE)
      }
    )
    # A bare number is a fixed value: `mean_degree ~ 3` is `constant(3)`.
    if (is.numeric(dist) && length(dist) == 1L && is.finite(dist)) {
      dist <- env$constant(dist)
    }
    if (!inherits(dist, "pow_dist")) {
      stop("The right-hand side of `", deparse(f), "` is not a distribution.",
           call. = FALSE)
    }

    if (is.symbol(lhs) && identical(as.character(lhs), "size")) {
      size <- dist
    } else if (is.symbol(lhs) && identical(as.character(lhs), "mean_degree")) {
      mean_degree <- dist
    } else if (is.symbol(lhs) && identical(as.character(lhs), "edges_logn")) {
      if (dist$name != "constant" || !is.numeric(dist$args$value) ||
          length(dist$args$value) != 1L) {
        stop("`edges_logn` is a fixed coefficient, not a distribution: give a ",
             "number, as in `edges_logn ~ -1`.", call. = FALSE)
      }
      edges_logn <- dist$args$value
    } else if (is.symbol(lhs) && identical(as.character(lhs), "density")) {
      stop("`density ~ ...` is no longer supported: give the mean degree ",
           "instead, `mean_degree ~ ...`, which stays comparable across network ",
           "sizes. A density d at a typical size N is a mean degree of ",
           "d * (N - 1). See ?pow_net_prior.", call. = FALSE)
    } else if (is.call(lhs) && identical(as.character(lhs[[1L]]), "node")) {
      nm <- tryCatch(eval(pow_inline_vars(lhs[[2L]], environment(f)),
                          envir = baseenv()),
                     error = function(e) NULL)
      if (!is.character(nm) || length(nm) != 1L) {
        stop("`node()` needs a single attribute name, as in `node('gender')`; ",
             "got `", deparse(lhs), "`.", call. = FALSE)
      }
      nodes[[nm]] <- dist
    } else {
      stop("Unsupported left-hand side `", deparse(lhs), "`. ",
           "Use `size`, `mean_degree`, `edges_logn`, or `node('name')`.",
           call. = FALSE)
    }
  }

  if (is.null(size)) stop("A `size ~ ...` formula is required.", call. = FALSE)
  if (is.null(mean_degree)) {
    stop("A `mean_degree ~ ...` formula is required.", call. = FALSE)
  }
  if (conditional) {
    if (!is.null(edges_logn)) {
      stop("`edges_logn` belongs to the regular (unconditional) ERGM, where the ",
           "edge count is free. With `conditional = TRUE` every network keeps ",
           "the edge count its mean-degree draw implies, so there is no edges ",
           "coefficient to adjust: drop `edges_logn`.", call. = FALSE)
    }
  } else {
    k <- mean_degree$args$value
    if (mean_degree$name != "constant" || !is.numeric(k) || length(k) != 1L ||
        k <= 0) {
      stop("In the regular (unconditional) ERGM the mean degree is the target ",
           "the edges coefficient is calibrated to, so it must be a single ",
           "positive number, as in `mean_degree ~ 3`; got `",
           format(mean_degree), "`. To draw each network's mean degree from a ",
           "distribution, use `conditional = TRUE`, which conditions every ",
           "network on its own edge count.", call. = FALSE)
    }
    # Krivitsky, Handcock and Morris (2011): keeps the mean degree roughly
    # constant as networks grow.
    if (is.null(edges_logn)) edges_logn <- -1
  }

  new_pow_net_prior(size, mean_degree, nodes, directed, edges_logn)
}

#' Build a prior from distribution objects directly
#'
#' The formula DSL is the user-facing entry point; internal code that builds
#' priors programmatically does it here instead, rather than assembling
#' formulas only to parse them again.
#'
#' @param size,mean_degree `pow_dist` objects.
#' @param nodes Named list of `pow_dist` objects.
#' @param directed Logical.
#' @param edges_logn The fixed `edges x log(n)` coefficient, or `NULL` for the
#'   conditional mode.
#' @return A `pow_net_prior`.
#' @noRd
new_pow_net_prior <- function(
    size,
    mean_degree,
    nodes      = list(),
    directed   = FALSE,
    edges_logn = NULL
) {
  structure(
    list(
      size        = size,
      mean_degree = mean_degree,
      nodes       = nodes,
      directed    = isTRUE(directed),
      edges_logn  = edges_logn
    ),
    class = "pow_net_prior"
  )
}

#' Is a prior in the calibrated (unconditional) mode?
#' @noRd
pow_is_calibrated <- function(prior) !is.null(prior$edges_logn)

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
  cat(if (pow_is_calibrated(x)) {
    "  (regular ERGM: edges calibrated to the mean degree)\n"
  } else {
    "  (conditional on each network's edge count)\n"
  })
  cat("  size        ~ ", format(x$size), "\n", sep = "")
  cat("  mean_degree ~ ", format(x$mean_degree), "\n", sep = "")
  if (pow_is_calibrated(x)) {
    cat("  edges_logn  = ", format(x$edges_logn), "\n", sep = "")
  }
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

#' Draw edge counts from a prior
#'
#' One mean degree \eqn{k} per network, floored at zero, turned into a number of
#' edges: \eqn{kN/2} undirected, \eqn{kN} directed (\eqn{k} is then the mean
#' out-degree). pow_random_graph() keeps the result between 1 and the number of
#' dyads minus 1.
#'
#' @param prior A `pow_net_prior` object.
#' @param sizes Integer vector of network sizes, one per draw.
#' @return A numeric vector of edge counts, the same length as `sizes`.
#' @noRd
pow_draw_edges <- function(prior, sizes) {
  k <- pmax(prior$mean_degree$sampler(length(sizes)), 0)
  round(k * sizes / if (prior$directed) 1 else 2)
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
