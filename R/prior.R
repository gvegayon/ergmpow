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
  if (identical(x$name, "observed")) return(pow_format_observed(x$args$value))
  a <- paste(names(x$args), unlist(lapply(x$args, function(z) {
    paste(format(z, digits = 3), collapse = ", ")
  })), sep = " = ", collapse = ", ")
  paste0(x$name, "(", a, ")")
}

#' Format the values of `observed()`
#'
#' One number per network for `size` and `mean_degree`, listed (the first few
#' when there are many); one vector per network for a node attribute, given by
#' the number of networks and their sizes.
#' @noRd
pow_format_observed <- function(v) {
  if (is.list(v)) {
    n <- lengths(v)
    sz <- if (length(n) > 5L) {
      paste0(paste(n[1:4], collapse = ", "), ", ..., ", n[length(n)])
    } else {
      paste(n, collapse = ", ")
    }
    return(paste0(
      "observed(", length(v), if (length(v) == 1L) " network" else " networks",
      " of ", sz, " nodes)"
    ))
  }
  shown <- format(v, digits = 3, trim = TRUE)
  if (length(shown) > 6L) {
    shown <- c(shown[1:4], "...", shown[length(shown)])
  }
  paste0("observed(", paste(shown, collapse = ", "), ")")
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
#' One more is not a distribution but a set of known values, for networks
#' whose characteristics are already known (see "Observed networks" in
#' [pow_net_prior()]):
#'
#' \describe{
#'   \item{`observed(values)`}{The observed values, one per network. For `size`
#'     and `mean_degree`, a numeric vector with one number per network. For a
#'     node attribute, a list with one vector per network, holding one value
#'     per node; a single vector is the attribute of a single network. Network
#'     \eqn{j} takes the \eqn{j}-th entry of every `observed()` in the prior, so
#'     the values stay paired.}
#' }
#'
#' A vector of several values on the right-hand side, or a list, is read as
#' `observed()`: `node('party') ~ c(0, 0, 1, 1, 1)` is
#' `node('party') ~ observed(c(0, 0, 1, 1, 1))`.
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
  # Arithmetic, `c()` and `list()` are needed to write `normal(-1, 2)`,
  # `uniform(1/10, 1/5)`, `categorical(c(0.5, 0.3, 0.2))` or
  # `observed(list(c(0, 1, 1), c(1, 0, 0, 1)))`. They live in a parent environment so the
  # distributions stay the only things listed as "available" in error messages,
  # while anything else (a typo, an arbitrary function) is still not found.
  ops <- new.env(parent = emptyenv())
  for (nm in c("+", "-", "*", "/", "^", "(", ":", "c", "list", "[", "[[", "$")) {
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
    if (length(value) != 1L) {
      stop("`constant()` takes a single value; for one value per network, or ",
           "per node, use `observed()`")
    }
    new_pow_dist("constant", function(k) rep(value, length.out = k),
                 list(value = value))
  }
  # Known values, one per network. pow_net_prior() checks them against the
  # left-hand side, and the draw functions pick them by network (see
  # pow_draw_index()); the sampler, which resamples the networks, is only a
  # fallback.
  e$observed <- function(values) {
    if (!length(values)) stop("`observed()` needs at least one value.")
    new_pow_dist(
      "observed",
      function(k) values[sample.int(length(values), k, replace = TRUE)],
      list(value = values)
    )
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
#'   a handful of nodes is not estimable. A fixed or observed size below five
#'   is an error rather than being raised.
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
#' Components with observed values are not drawn but taken from one of the
#' observed networks; see the next section.
#'
#' @section Observed networks:
#'
#' When the networks of a study are known, or partly known, their
#' characteristics can be given exactly with `observed()` (see
#' [pow_distributions]) instead of a distribution:
#'
#' * `size ~ observed(c(25, 40, 32, 18))`: the number of nodes of each network.
#' * `mean_degree ~ observed(c(4.8, 5.5, 5.3, 3.3))`, or the edge counts
#'   themselves, `edges ~ observed(c(60, 110, 85, 30))`, which need the sizes
#'   to be known and are turned into the mean degrees that reproduce them
#'   exactly. Either needs `conditional = TRUE`, where each network keeps its
#'   edge count; the regular ERGM has a single target mean degree instead.
#' * `node('party') ~ observed(list(party_1, party_2, ...))`: one vector per
#'   network, with one value per node. A single vector, `node('party') ~
#'   observed(party)` or simply `node('party') ~ party`, is the attribute of a
#'   single network. Each network's vector must have as many values as the
#'   network has nodes, so `size` must then be fixed or observed, or left out,
#'   in which case the attributes give it.
#'
#' Each network in a sample, and each sampled network of [pow_information()],
#' is one of the observed networks, with all of their values together: the
#' size, edge count and attributes of network \eqn{j} stay paired, and several
#' attributes of the same nodes keep their joint distribution (party and
#' ideology, say). The networks are used in turn, from a random start, so a
#' number of sampled networks (`n_setups`) that is a multiple of the number of
#' observed networks weighs them all equally. Only the ties are simulated.
#' Components given as distributions are still drawn, so observed sizes can be
#' combined with attributes drawn from a distribution, for instance. Every
#' `observed()` in a prior must describe the same networks, so they must all
#' have the same length.
#'
#' A single observed network is the usual case for a study of one network: the
#' power is then conditional on its size, edge count and attributes.
#' [pow_grid()], which changes the network size, does not accept observed
#' attributes.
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
#'   `mean_degree`, `edges`, `edges_logn`, or `node('name')`; the right-hand
#'   side a distribution from [pow_distributions], a number for a fixed value,
#'   or observed values (several values, a list, or `observed()`; see
#'   "Observed networks"). `size` and either `mean_degree` or `edges` are
#'   required, except that observed node attributes can stand in for `size`.
#'   `edges` takes known edge counts only. `edges_logn` takes a number, the
#'   fixed size adjustment of the regular ERGM (default -1); see "Two modes".
#' @param directed Logical. Are the networks directed? Determines which model
#'   terms are valid (`mutual`, for instance, needs directed networks).
#' @param conditional Logical. `FALSE` (the default) for the regular,
#'   unconditional ERGM; `TRUE` to condition every network on its own edge
#'   count. See "Two modes".
#'
#' @return An object of class `pow_net_prior`, a list with elements `size`,
#'   `mean_degree` (also when `edges` is given), `nodes` (a named list,
#'   possibly empty), `directed` and `edges_logn` (`NULL` in the conditional
#'   mode, a number otherwise).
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
#'
#' # Four observed networks, their sizes and edge counts kept paired.
#' pow_net_prior(
#'   size           ~ observed(c(25, 40, 32, 18)),
#'   edges          ~ observed(c(60, 110, 85, 30)),
#'   node('gender') ~ bernoulli(p = 0.5),
#'   conditional    = TRUE
#' )
#'
#' # One observed network: its attributes, one value per node, keep their
#' # joint distribution; the size is the number of values.
#' party    <- c(0, 0, 0, 1, 1, 1, 1, 0)
#' ideology <- c(-0.4, -0.5, -0.2, 0.5, 0.4, 0.6, 0.3, -0.1)
#' pow_net_prior(
#'   mean_degree      ~ 3,
#'   node('party')    ~ party,
#'   node('ideology') ~ ideology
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
  edges <- NULL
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
    # A bare number is a fixed value: `mean_degree ~ 3` is `constant(3)`. Several
    # values, or a list, are observed ones: `node('x') ~ c(0, 1, 1)` is
    # `observed(c(0, 1, 1))`.
    if (is.numeric(dist) && length(dist) == 1L && is.finite(dist)) {
      dist <- env$constant(dist)
    } else if (!inherits(dist, "pow_dist") && length(dist) > 1L &&
               (is.atomic(dist) || is.factor(dist) || is.list(dist))) {
      dist <- env$observed(dist)
    }
    if (!inherits(dist, "pow_dist")) {
      stop("The right-hand side of `", deparse(f), "` is not a distribution.",
           call. = FALSE)
    }

    if (is.symbol(lhs) && identical(as.character(lhs), "size")) {
      size <- pow_check_size(dist)
    } else if (is.symbol(lhs) && identical(as.character(lhs), "mean_degree")) {
      mean_degree <- pow_check_mean_degree(dist)
    } else if (is.symbol(lhs) && identical(as.character(lhs), "edges")) {
      edges <- dist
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
      nodes[[nm]] <- pow_check_node(dist, nm)
    } else {
      stop("Unsupported left-hand side `", deparse(lhs), "`. ",
           "Use `size`, `mean_degree`, `edges`, `edges_logn`, or ",
           "`node('name')`.",
           call. = FALSE)
    }
  }

  size <- pow_check_observed(size, mean_degree, nodes)
  if (!is.null(edges)) {
    if (!is.null(mean_degree)) {
      stop("Give either `mean_degree` or `edges`, not both.", call. = FALSE)
    }
    mean_degree <- pow_edges_to_mean_degree(edges, size, directed)
    size <- pow_check_observed(size, mean_degree, nodes)
  }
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
           format(mean_degree), "`. To give each network its own mean degree ",
           "(or edge count), drawn from a distribution or observed, use ",
           "`conditional = TRUE`, which conditions every network on its own ",
           "edge count.", call. = FALSE)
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

# Checks of the prior's components -------------------------------------------

#' Check a `size` component
#'
#' Fixed and observed sizes must be whole numbers of at least five nodes: the
#' floor that drawn sizes are raised to is applied silently only to draws from
#' a distribution.
#' @noRd
pow_check_size <- function(dist) {
  if (!dist$name %in% c("constant", "observed")) return(dist)
  v <- dist$args$value
  if (!is.numeric(v) || anyNA(v) || any(!is.finite(v)) ||
      any(v != round(v))) {
    stop("A fixed or observed `size` must be whole numbers of nodes; got `",
         format(dist), "`.", call. = FALSE)
  }
  if (any(v < 5)) {
    stop("Networks need at least 5 nodes, as an ERGM on fewer is not ",
         "estimable; got `size ~ ", format(dist), "`.", call. = FALSE)
  }
  dist
}

#' Check a `mean_degree` component
#' @noRd
pow_check_mean_degree <- function(dist) {
  if (!identical(dist$name, "observed")) return(dist)
  v <- dist$args$value
  if (!is.numeric(v) || anyNA(v) || any(!is.finite(v)) || any(v < 0)) {
    stop("An observed `mean_degree` must be non-negative numbers, one per ",
         "network; got `", format(dist), "`.", call. = FALSE)
  }
  dist
}

#' Check a node attribute, and store observed values as one vector per network
#' @noRd
pow_check_node <- function(dist, nm) {
  if (!identical(dist$name, "observed")) return(dist)
  v <- dist$args$value
  if (!is.list(v)) v <- list(v)
  ok <- vapply(v, function(x) {
    (is.atomic(x) || is.factor(x)) && length(x) >= 1L && !anyNA(x)
  }, logical(1))
  if (!all(ok)) {
    stop("An observed `node('", nm, "')` must be a vector with one value per ",
         "node, or a list of such vectors, one per network, without missing ",
         "values.", call. = FALSE)
  }
  # Factors become their labels: a vertex attribute keeps no levels.
  dist$args$value <- lapply(v, function(x) {
    if (is.factor(x)) as.character(x) else x
  })
  dist
}

#' Turn known edge counts into mean degrees
#'
#' `edges ~ ...` is a convenience for networks whose edge counts are known: it
#' needs the sizes to be known too, fixed or observed, and gives the mean
#' degrees that reproduce those edge counts exactly.
#' @noRd
pow_edges_to_mean_degree <- function(edges, size, directed) {
  if (!edges$name %in% c("constant", "observed")) {
    stop("`edges` takes known edge counts, one per network, as in ",
         "`edges ~ observed(c(60, 110))`; for a distribution, give ",
         "`mean_degree ~ ...` instead.", call. = FALSE)
  }
  e <- edges$args$value
  if (!is.numeric(e) || anyNA(e) || any(!is.finite(e)) || any(e < 0) ||
      any(e != round(e))) {
    stop("`edges` must be whole, non-negative numbers of edges; got `",
         format(edges), "`.", call. = FALSE)
  }
  n <- switch(
    size$name,
    constant = rep(size$args$value, length(e)),
    observed = size$args$value,
    stop("Known edge counts need known sizes: give `size ~ <n>` or ",
         "`size ~ observed(...)` together with `edges`.", call. = FALSE)
  )
  if (length(n) != length(e)) {
    stop("`size` and `edges` must describe the same networks, but give ",
         length(n), " and ", length(e), " of them.", call. = FALSE)
  }
  k <- (if (isTRUE(directed)) 1 else 2) * e / n
  if (edges$name == "constant" && size$name == "constant") {
    pow_dist_make("constant", k)
  } else {
    pow_dist_make("observed", k)
  }
}

#' Number of observed networks in a prior
#'
#' The common length of its `observed()` components, or 0 when it has none.
#' @noRd
pow_n_observed <- function(prior) {
  comps <- c(list(prior$size, prior$mean_degree), prior$nodes)
  for (d in comps) {
    if (identical(d$name, "observed")) return(length(d$args$value))
  }
  0L
}

#' Check that the observed components of a prior describe the same networks
#'
#' Every `observed()` must give the same number of networks, and network
#' \eqn{j}'s attributes must have one value per node of its size. Without a
#' `size`, the observed attributes give it.
#' @return The `size` component.
#' @noRd
pow_check_observed <- function(size, mean_degree, nodes) {
  obs_nodes <- Filter(function(d) identical(d$name, "observed"), nodes)
  if (is.null(size)) {
    if (!length(obs_nodes)) {
      stop("A `size ~ ...` formula is required.", call. = FALSE)
    }
    size <- pow_check_size(pow_dist_make(
      "observed", as.numeric(lengths(obs_nodes[[1L]]$args$value))
    ))
  }

  comps <- c(list(size = size, mean_degree = mean_degree), nodes)
  comps <- Filter(function(d) identical(d$name, "observed"), comps)
  k <- vapply(comps, function(d) length(d$args$value), integer(1))
  if (length(unique(k)) > 1L) {
    stop("Every `observed()` in a prior must describe the same networks, ",
         "but they give different numbers of them: ",
         paste0(names(k), " (", k, ")", collapse = ", "), ".", call. = FALSE)
  }

  for (nm in names(obs_nodes)) {
    n <- lengths(obs_nodes[[nm]]$args$value)
    want <- switch(
      size$name,
      constant = rep(size$args$value, length(n)),
      observed = size$args$value,
      stop("Observed values of `node('", nm, "')` fix the size of every ",
           "network, so `size` cannot be a distribution: give `size ~ <n>`, ",
           "`size ~ observed(...)`, or leave `size` out.", call. = FALSE)
    )
    if (any(n != want)) {
      j <- which(n != want)[1L]
      stop("`node('", nm, "')` has ", n[j], " values for network ", j,
           ", which has ", want[j], " nodes: give one value per node.",
           call. = FALSE)
    }
  }
  size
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

#' Pick the observed network behind each draw
#'
#' Draws go through the observed networks in turn, from a random start, so
#' that every one of them is used equally often when the number of draws is a
#' multiple of their number. Takes no random numbers from a prior without
#' `observed()` values.
#'
#' @param prior A `pow_net_prior` object.
#' @param n Number of draws.
#' @return An integer vector of length `n`, or `NULL` for a prior without
#'   observed values.
#' @noRd
pow_draw_index <- function(prior, n) {
  k <- pow_n_observed(prior)
  if (k == 0L) return(NULL)
  (sample.int(k, 1L) + seq_len(n) - 2L) %% k + 1L
}

#' Draw network sizes from a prior
#'
#' Sizes are rounded to whole nodes and floored at 5: an ERGM on fewer than a
#' handful of nodes is not estimable, and letting such a draw through produces
#' an opaque failure much later in the pipeline. Fixed and observed sizes are
#' checked to be at least 5 when the prior is built.
#'
#' @param prior A `pow_net_prior` object.
#' @param n Number of sizes to draw.
#' @param idx The observed networks of the draws, from pow_draw_index().
#' @return An integer vector of length `n`.
#' @noRd
pow_draw_sizes <- function(prior, n, idx = NULL) {
  if (identical(prior$size$name, "observed")) {
    return(as.integer(prior$size$args$value[idx]))
  }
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
#' @param idx The observed networks of the draws, from pow_draw_index().
#' @return A numeric vector of edge counts, the same length as `sizes`.
#' @noRd
pow_draw_edges <- function(prior, sizes, idx = NULL) {
  k <- if (identical(prior$mean_degree$name, "observed")) {
    prior$mean_degree$args$value[idx]
  } else {
    pmax(prior$mean_degree$sampler(length(sizes)), 0)
  }
  round(k * sizes / if (prior$directed) 1 else 2)
}

#' Draw nodal attributes for one network
#'
#' @param prior A `pow_net_prior` object.
#' @param size Number of nodes.
#' @param j The observed network of the draw, from pow_draw_index().
#' @return A named list of attribute vectors, each of length `size`. Empty when
#'   the prior declares no attributes.
#' @noRd
pow_draw_attrs <- function(prior, size, j = NULL) {
  lapply(prior$nodes, function(d) {
    if (identical(d$name, "observed")) d$args$value[[j]] else d$sampler(size)
  })
}
