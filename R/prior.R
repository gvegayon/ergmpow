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
  if (pow_is_fixed(x)) return(pow_format_fixed(x$args$value))
  a <- paste(names(x$args), unlist(lapply(x$args, function(z) {
    paste(format(z, digits = 3), collapse = ", ")
  })), sep = " = ", collapse = ", ")
  paste0(x$name, "(", a, ")")
}

#' Fixed values: given in the prior rather than drawn
#'
#' `value` holds the values as given: for `size`, `mean_degree` and `edges` a
#' vector, one value per network or a single value for every network; for a
#' node attribute, a list with one vector per network (see pow_check_node()).
#' The sampler is only a fallback: the draw functions pick the values by
#' network.
#' @noRd
new_pow_fixed <- function(value) {
  new_pow_dist("fixed", function(k) rep_len(value, k), list(value = value))
}

#' Is a component fixed values? (`constant` is their name in priors built by
#' ergmpow 0.1.0.)
#' @noRd
pow_is_fixed <- function(d) !is.null(d) && d$name %in% c("fixed", "constant")

#' Format fixed values
#'
#' As they would be written, `c(25, 40)` (the first few when there are many).
#' Node values are summarized by the number of networks and their sizes.
#' @noRd
pow_format_fixed <- function(v) {
  if (is.list(v)) {
    n <- lengths(v)
    if (all(n == 1L)) return(pow_format_fixed(unlist(v)))
    sz <- if (length(n) > 5L) {
      paste0(paste(n[1:4], collapse = ", "), ", ..., ", n[length(n)])
    } else {
      paste(n, collapse = ", ")
    }
    return(paste0(
      "<one value per node: ", length(v),
      if (length(v) == 1L) " network" else " networks", " of ", sz, " nodes>"
    ))
  }
  shown <- if (is.numeric(v)) {
    format(v, digits = 3, trim = TRUE)
  } else {
    encodeString(as.character(v), quote = "'")
  }
  if (length(shown) == 1L) return(shown)
  if (length(shown) > 6L) {
    shown <- c(shown[1:4], "...", shown[length(shown)])
  }
  paste0("c(", paste(shown, collapse = ", "), ")")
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
#' }
#'
#' Instead of a distribution, the right-hand side can be plain values, used as
#' given rather than drawn: a number (`size ~ 30`), one number per network
#' (`size ~ c(25, 40)`), or, for a node attribute, one value per node
#' (`node('party') ~ party`). See "Fixed values" in [pow_net_prior()].
#' `constant(x)`, from earlier versions, still works but is deprecated: write
#' `x`.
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
  # `uniform(1/10, 1/5)`, `categorical(c(0.5, 0.3, 0.2))` or fixed values such as
  # `list(c(0, 1, 1), c(1, 0, 0, 1))`. They live in a parent environment so the
  # distributions stay the only things listed as "available" in error messages,
  # while anything else (a typo, an arbitrary function) is still not found.
  ops <- new.env(parent = emptyenv())
  for (nm in c("+", "-", "*", "/", "^", "(", ":", "c", "list", "[", "[[", "$")) {
    assign(nm, get(nm, envir = baseenv()), envir = ops)
  }
  # Deprecated: a fixed value is now written as itself.
  ops$constant <- function(value) {
    warning("`constant()` is deprecated: write the value itself, as in ",
            "`size ~ 30`.", call. = FALSE)
    value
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
#' Plain values on the right-hand side are fixed rather than drawn:
#' `mean_degree ~ 3` gives every network a mean degree of 3. See "Fixed
#' values".
#'
#' Variables are looked up where the formula is written, so a prior can be
#' built inside a loop or a function: with `n <- 50`, `size ~ uniform(n, 2 * n)`
#' and `node(attr) ~ bernoulli(p)` work as expected. Only the distributions of
#' [pow_distributions], arithmetic, `c()`, `list()` and indexing (`x[i]`,
#' `x[[i]]`, `x$name`) can be called; any other function is an error.
#'
#' @section What is drawn, and how it is used:
#'
#' Every network in a sample is generated independently from the prior. For
#' network \eqn{i}:
#'
#' * **Size.** \eqn{N_i = \max\{5, \mathrm{round}(S_i)\}} with
#'   \eqn{S_i \sim} `size`. The floor of five nodes is there because an ERGM on
#'   a handful of nodes is not estimable. A fixed size below five is an error
#'   rather than being raised.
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
#' Fixed values are not drawn; see the next section.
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
#' @section Fixed values:
#'
#' Instead of a distribution, any part of the prior can be given as plain
#' values, used as given. That is how a design value is set (networks of 30
#' nodes) and how known networks are described, when the networks of a study
#' are known or partly known:
#'
#' * `size ~ 30` gives every network 30 nodes; `size ~ c(25, 40, 32, 18)` gives
#'   the number of nodes of each of four networks.
#' * `mean_degree ~ c(4.8, 5.5, 5.3, 3.3)` gives the mean degree of each
#'   network; `edges ~ c(60, 110, 85, 30)` gives their edge counts instead,
#'   which need the sizes to be fixed too and are turned into the mean degrees
#'   that reproduce them exactly. One value per network needs
#'   `conditional = TRUE`, where each network keeps its edge count; the regular
#'   ERGM has a single target mean degree.
#' * `node('party') ~ party`, a vector with one value per node, gives the
#'   attribute of a network; `node('party') ~ list(party_1, party_2)` gives
#'   one such vector per network. A single value, `node('x') ~ 1`, is the same
#'   for every node. A network's vector must have as many values as the network
#'   has nodes, so `size` must then be fixed too, or left out, in which case
#'   the attributes give it.
#'
#' Values that describe one network (a single number, or one vector of node
#' values) apply to every network. Values with one entry per network must all
#' describe the same networks, so they must have the same length. Each network
#' in a sample, and each sampled network of [pow_information()], is then one
#' of those networks, with all of its values together: the size, edge count
#' and attributes of network \eqn{j} stay paired, and several attributes of the
#' same nodes keep their joint distribution (party and ideology, say). The
#' networks are used in turn, from a random start, so a number of sampled
#' networks (`n_setups`) that is a multiple of their number weighs them all
#' equally. Only the ties are simulated, and the parts of the prior given as
#' distributions are still drawn.
#'
#' A single known network is the usual case for a study of one network: the
#' power is then conditional on its size, edge count and attributes.
#' [pow_grid()], which changes the network size, does not accept attributes
#' given node by node.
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
#'   side a distribution from [pow_distributions], or fixed values (see
#'   "Fixed values"). `size` and either `mean_degree` or `edges` are required,
#'   except that node attributes given node by node can stand in for `size`.
#'   `edges` takes fixed edge counts only. `edges_logn` takes a number, the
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
#' # Four known networks, their sizes and edge counts kept paired.
#' pow_net_prior(
#'   size           ~ c(25, 40, 32, 18),
#'   edges          ~ c(60, 110, 85, 30),
#'   node('gender') ~ bernoulli(p = 0.5),
#'   conditional    = TRUE
#' )
#'
#' # One known network: its attributes, one value per node, keep their joint
#' # distribution; the size is the number of values.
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
    # Plain values are fixed: `mean_degree ~ 3`, `size ~ c(25, 40)`,
    # `node('x') ~ c(0, 1, 1, 0, 1)`. The checks below read them by side.
    if (!inherits(dist, "pow_dist") && length(dist) >= 1L &&
        (is.atomic(dist) || is.factor(dist) || is.list(dist))) {
      dist <- new_pow_fixed(dist)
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
      v <- dist$args$value
      if (!pow_is_fixed(dist) || !is.numeric(v) || length(v) != 1L ||
          !is.finite(v)) {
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

  size <- pow_check_fixed(size, mean_degree, nodes)
  if (!is.null(edges)) {
    if (!is.null(mean_degree)) {
      stop("Give either `mean_degree` or `edges`, not both.", call. = FALSE)
    }
    mean_degree <- pow_edges_to_mean_degree(edges, size, directed)
    size <- pow_check_fixed(size, mean_degree, nodes)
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
    if (!pow_is_fixed(mean_degree) || !is.numeric(k) || length(k) != 1L ||
        k <= 0) {
      stop("In the regular (unconditional) ERGM the mean degree is the target ",
           "the edges coefficient is calibrated to, so it must be a single ",
           "positive number, as in `mean_degree ~ 3`; got `",
           format(mean_degree), "`. To give each network its own mean degree ",
           "(or edge count), drawn from a distribution or one value per ",
           "network, use ",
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
#' Fixed sizes must be whole numbers of at least five nodes: the floor that
#' drawn sizes are raised to is applied silently only to draws from a
#' distribution.
#' @noRd
pow_check_size <- function(dist) {
  if (!pow_is_fixed(dist)) return(dist)
  v <- dist$args$value
  if (!is.numeric(v) || anyNA(v) || any(!is.finite(v)) ||
      any(v != round(v))) {
    stop("A fixed `size` must be whole numbers of nodes; got `",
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
  if (!pow_is_fixed(dist)) return(dist)
  v <- dist$args$value
  if (!is.numeric(v) || anyNA(v) || any(!is.finite(v)) || any(v < 0)) {
    stop("A fixed `mean_degree` must be non-negative numbers, one for every ",
         "network or one per network; got `", format(dist), "`.",
         call. = FALSE)
  }
  dist
}

#' Check a node attribute, and store fixed values as one vector per network
#'
#' A vector is one network's values, one per node; a list holds one such vector
#' per network. A single value is the same for every node.
#' @noRd
pow_check_node <- function(dist, nm) {
  if (!pow_is_fixed(dist)) return(dist)
  v <- dist$args$value
  if (!is.list(v)) v <- list(v)
  ok <- vapply(v, function(x) {
    (is.atomic(x) || is.factor(x)) && length(x) >= 1L && !anyNA(x)
  }, logical(1))
  if (!all(ok)) {
    stop("Fixed values of `node('", nm, "')` must be a vector with one value ",
         "per node, or a list of such vectors, one per network, without ",
         "missing values.", call. = FALSE)
  }
  # Factors become their labels: a vertex attribute keeps no levels.
  dist$args$value <- lapply(v, function(x) {
    if (is.factor(x)) as.character(x) else x
  })
  dist
}

#' Number of networks a fixed component describes
#'
#' One value per network for `size` and `mean_degree`; one vector per network
#' for a node attribute (stored as a list by pow_check_node()). One means it
#' applies to every network.
#' @noRd
pow_fixed_k <- function(d) length(d$args$value)

#' The value of a fixed component for network `j`
#' @noRd
pow_fixed_at <- function(d, j) {
  v <- d$args$value
  if (length(v) == 1L) v[[1L]] else v[[j]]
}

#' Does a node attribute give one value per node (rather than one for all)?
#' @noRd
pow_per_node <- function(d) pow_is_fixed(d) && any(lengths(d$args$value) > 1L)

#' Turn fixed edge counts into mean degrees
#'
#' `edges ~ ...` is a convenience for networks whose edge counts are known: it
#' needs the sizes to be fixed too, and gives the mean degrees that reproduce
#' those edge counts exactly.
#' @noRd
pow_edges_to_mean_degree <- function(edges, size, directed) {
  if (!pow_is_fixed(edges)) {
    stop("`edges` takes known edge counts, as in `edges ~ c(60, 110)`; for a ",
         "distribution, give `mean_degree ~ ...` instead.", call. = FALSE)
  }
  e <- edges$args$value
  if (!is.numeric(e) || anyNA(e) || any(!is.finite(e)) || any(e < 0) ||
      any(e != round(e))) {
    stop("`edges` must be whole, non-negative numbers of edges; got `",
         format(edges), "`.", call. = FALSE)
  }
  if (!pow_is_fixed(size)) {
    stop("Known edge counts need known sizes: give `size ~ <n>` or one size ",
         "per network, `size ~ c(...)`, together with `edges`.", call. = FALSE)
  }
  n <- size$args$value
  if (length(n) > 1L && length(e) > 1L && length(n) != length(e)) {
    stop("`size` and `edges` must describe the same networks, but give ",
         length(n), " and ", length(e), " of them.", call. = FALSE)
  }
  new_pow_fixed((if (isTRUE(directed)) 1 else 2) * e / n)
}

#' Number of networks the fixed values of a prior describe
#'
#' The common length of its fixed components with one value per network, or 0
#' when there are none, in which case every draw uses the same fixed values.
#' @noRd
pow_n_networks <- function(prior) {
  comps <- c(list(prior$size, prior$mean_degree), prior$nodes)
  k <- vapply(comps, function(d) if (pow_is_fixed(d)) pow_fixed_k(d) else 0L,
              integer(1))
  if (max(k) > 1L) max(k) else 0L
}

#' Check that the fixed components of a prior describe the same networks
#'
#' Components with one value per network must give the same number of
#' networks, and network \eqn{j}'s node values must have one value per node of
#' its size. Without a `size`, node values give it.
#' @return The `size` component.
#' @noRd
pow_check_fixed <- function(size, mean_degree, nodes) {
  per_node <- Filter(pow_per_node, nodes)
  if (is.null(size)) {
    if (!length(per_node)) {
      stop("A `size ~ ...` formula is required.", call. = FALSE)
    }
    size <- pow_check_size(new_pow_fixed(
      as.numeric(lengths(per_node[[1L]]$args$value))
    ))
  }

  comps <- c(list(size = size, mean_degree = mean_degree), nodes)
  comps <- Filter(pow_is_fixed, comps)
  k <- vapply(comps, pow_fixed_k, integer(1))
  if (length(unique(k[k > 1L])) > 1L) {
    k <- k[k > 1L]
    stop("Fixed values with one entry per network must describe the same ",
         "networks, but they give different numbers of them: ",
         paste0(names(k), " (", k, ")", collapse = ", "), ".", call. = FALSE)
  }

  n_nets <- max(1L, k)
  for (nm in names(per_node)) {
    if (!pow_is_fixed(size)) {
      stop("The values of `node('", nm, "')`, one per node, fix the size of ",
           "every network, so `size` cannot be a distribution: give ",
           "`size ~ <n>`, one size per network, or leave `size` out.",
           call. = FALSE)
    }
    for (j in seq_len(n_nets)) {
      got  <- length(pow_fixed_at(per_node[[nm]], j))
      want <- pow_fixed_at(size, j)
      if (got > 1L && got != want) {
        stop("`node('", nm, "')` has ", got, " values for network ", j,
             ", which has ", want, " nodes: give one value per node.",
             call. = FALSE)
      }
    }
  }
  size
}

#' Is a prior in the calibrated (unconditional) mode?
#' @noRd
pow_is_calibrated <- function(prior) !is.null(prior$edges_logn)

#' Distribution constructors, for internal programmatic use
#'
#' `"fixed"` gives fixed values; any other name a distribution of the DSL.
#' @noRd
pow_dist_make <- function(name, ...) {
  if (identical(name, "fixed")) return(new_pow_fixed(..1))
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

#' Pick the network of the fixed values behind each draw
#'
#' Draws go through the networks the fixed values describe in turn, from a
#' random start, so that every one of them is used equally often when the
#' number of draws is a multiple of their number. Takes no random numbers from a
#' prior without values given per network.
#'
#' @param prior A `pow_net_prior` object.
#' @param n Number of draws.
#' @return An integer vector of length `n`, or `NULL` when the prior has no
#'   values given per network.
#' @noRd
pow_draw_index <- function(prior, n) {
  k <- pow_n_networks(prior)
  if (k == 0L) return(NULL)
  (sample.int(k, 1L) + seq_len(n) - 2L) %% k + 1L
}

#' Draw network sizes from a prior
#'
#' Sizes are rounded to whole nodes and floored at 5: an ERGM on fewer than a
#' handful of nodes is not estimable, and letting such a draw through produces
#' an opaque failure much later in the pipeline. Fixed sizes are checked to be
#' at least 5 when the prior is built.
#'
#' @param prior A `pow_net_prior` object.
#' @param n Number of sizes to draw.
#' @param idx The networks of the draws, from pow_draw_index().
#' @return An integer vector of length `n`.
#' @noRd
pow_draw_sizes <- function(prior, n, idx = NULL) {
  if (pow_is_fixed(prior$size)) {
    v <- prior$size$args$value
    return(as.integer(if (length(v) == 1L) rep(v, n) else v[idx]))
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
#' @param idx The networks of the draws, from pow_draw_index().
#' @return A numeric vector of edge counts, the same length as `sizes`.
#' @noRd
pow_draw_edges <- function(prior, sizes, idx = NULL) {
  d <- prior$mean_degree
  k <- if (pow_is_fixed(d)) {
    v <- d$args$value
    if (length(v) == 1L) rep(v, length(sizes)) else v[idx]
  } else {
    d$sampler(length(sizes))
  }
  round(pmax(k, 0) * sizes / if (prior$directed) 1 else 2)
}

#' Draw nodal attributes for one network
#'
#' @param prior A `pow_net_prior` object.
#' @param size Number of nodes.
#' @param j The network of the draw, from pow_draw_index().
#' @return A named list of attribute vectors, each of length `size`. Empty when
#'   the prior declares no attributes.
#' @noRd
pow_draw_attrs <- function(prior, size, j = NULL) {
  lapply(prior$nodes, function(d) {
    if (!pow_is_fixed(d)) return(d$sampler(size))
    # Priors from ergmpow 0.1.0 store a single value, not a list.
    x <- if (is.list(d$args$value)) pow_fixed_at(d, j) else d$args$value
    if (length(x) == 1L) rep(x, size) else x
  })
}
