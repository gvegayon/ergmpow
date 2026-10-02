# Generated using AI (Claude). Not yet reviewed by a human.

# Term dictionary -------------------------------------------------------------
#
# The ML model is trained once over a FIXED set of term slots. Any model the
# user asks about is encoded as a (present, theta) pair per slot, with absent
# slots zeroed out -- this is the "padding" step of the architecture. Adding a
# term here invalidates previously trained weights, which is why the dictionary
# carries a version stamp that trained models are checked against.

#
# `edges` and the size-adjusted `edges_logn` are deliberately absent. ergmpow
# conditions on density: every network's edge count is fixed by a draw from the
# density prior, and networks are simulated and fitted under `constraints =
# ~edges`. Under that constraint the edges statistic is constant, so neither
# term is identifiable, and neither is a parameter of the model.

POW_DICT_VERSION <- "2"

# `directed`: NA  -> valid for both directed and undirected networks
#             TRUE -> directed only
#             FALSE-> undirected only
POW_TERMS_DF <- data.frame(
  key = c("gwesp", "gwdsp", "nodematch", "mutual", "kstar2", "kstar3"),
  ergm_term = c("gwesp(0.5, fixed = TRUE)", "gwdsp(0.5, fixed = TRUE)",
                "nodematch(\"%s\")", "mutual", "kstar(2)", "kstar(3)"),
  directed = c(NA, NA, NA, TRUE, FALSE, FALSE),
  needs_attr = c(FALSE, FALSE, TRUE, FALSE, FALSE, FALSE),
  # Ranges over which effect sizes are sampled for training data. They are not
  # symmetric, because ERGM difficulty is not symmetric.
  #
  # Positive star coefficients make hubs, and fitting such a model is slow and
  # often fails to finish even with the edge count held fixed: in a smoke run,
  # kstar2 = +0.11 on its own hit the fit time limit in 30% of replicates, and a
  # model with gwesp = 0.77 and kstar2 = +0.10 in 87%. The star ranges are
  # therefore almost entirely negative, and gwesp/gwdsp are capped well below
  # where the same trouble starts.
  theta_lo = c(-0.4, -0.3, -1.0, -1.0, -0.100, -0.015),
  theta_hi = c(0.6, 0.2, 1.5, 2.0, 0.010, 0.002),
  stringsAsFactors = FALSE
)

#' Model terms supported by ergmpow
#'
#' The trained model covers a fixed dictionary of ERGM terms. Any specification
#' handed to `pow_calc()` is encoded against these slots, with absent terms
#' padded with zeros.
#'
#' @section The model these terms define:
#'
#' A specification assigns an effect size \eqn{\theta_k} to each term it uses.
#' With \eqn{s_k(y)} the statistic of term \eqn{k} on a network \eqn{y}, the
#' probability of a network, given that it has \eqn{m} edges, is
#'
#' \deqn{P(Y = y \mid |y| = m) = \frac{\exp\{\sum_k \theta_k\, s_k(y)\}}
#'   {\sum_{y' : |y'| = m} \exp\{\sum_k \theta_k\, s_k(y')\}}.}
#'
#' Read \eqn{\theta_k} as the log of the factor by which a network's relative
#' probability is multiplied for each extra unit of \eqn{s_k}, with the number
#' of edges and every other statistic held fixed. A positive value makes
#' networks that are rich in that statistic more likely than chance would, a
#' negative value less likely, and zero means the statistic carries no
#' information.
#'
#' @section The terms:
#'
#' With \eqn{y_{ij} = 1} when there is a tie from \eqn{i} to \eqn{j}:
#'
#' \describe{
#'   \item{`nodematch`}{Ties between nodes that share a value of a nodal
#'     attribute \eqn{x}: \eqn{\sum_{i<j} y_{ij}\, \mathbf{1}\{x_i = x_j\}}
#'     (summed over all ordered pairs when directed). Positive values mean
#'     homophily.}
#'   \item{`mutual`}{Reciprocated ties, \eqn{\sum_{i<j} y_{ij}\, y_{ji}}.
#'     Directed networks only.}
#'   \item{`gwesp`}{Geometrically weighted edgewise shared partners, a smooth
#'     measure of triadic closure:
#'     \deqn{\mathrm{gwesp}(y) = e^{\alpha} \sum_{i=1}^{n-2}
#'       \big\{1 - (1 - e^{-\alpha})^i\big\}\, \mathrm{ESP}_i(y),}
#'     where \eqn{\mathrm{ESP}_i(y)} counts the *tied* pairs with exactly
#'     \eqn{i} shared partners and the decay is fixed at \eqn{\alpha = 0.5}.
#'     Directed networks use outgoing two-paths, the `ergm` default.}
#'   \item{`gwdsp`}{Geometrically weighted dyadwise shared partners: the same
#'     expression with \eqn{\mathrm{DSP}_i(y)}, which counts *all* pairs (tied
#'     or not) with exactly \eqn{i} shared partners. It captures how many pairs
#'     of nodes have common neighbours, whether or not they are themselves
#'     tied.}
#'   \item{`kstar2`, `kstar3`}{\eqn{k}-stars, \eqn{\sum_i \binom{d_i}{k}} with
#'     \eqn{d_i} the degree of node \eqn{i} and \eqn{k} = 2 or 3. They measure
#'     degree concentration. Undirected networks only.}
#' }
#'
#' @section What is not here:
#'
#' There is no `edges` term, and no size adjustment. Density is not a parameter
#' of the model: each network's density is drawn from the density prior in
#' [pow_net_prior()], which fixes its number of edges, and networks are
#' simulated and fitted *conditional* on that edge count. The edges statistic
#' is then constant, so an `edges` coefficient (or the size-adjusted
#' `edges_logn` of Krivitsky, Handcock and Morris, 2011) is not identifiable and
#' cannot be given an effect size. What remains are the effects that act on how
#' ties are arranged *given* the density, which are usually the ones a power
#' calculation is about.
#'
#' @section Fixed slots:
#'
#' The model is trained once over this fixed set of slots, and a specification
#' is encoded as, for each slot, whether the term is present, its effect size,
#' and whether the slot is valid for the network's directedness; absent slots
#' are zeroed. Adding, removing or changing a term therefore invalidates trained
#' weights, which is why the dictionary carries a version stamp (currently
#' `"2"`).
#'
#' `gwesp` and `gwdsp` are fixed at `decay = 0.5` in this version rather than
#' being treated as free curved parameters. This keeps each slot down to a
#' single `(present, theta)` pair.
#'
#' @param directed Optional logical. When supplied, only terms valid for that
#'   directedness are returned.
#'
#' @return A data frame with one row per term slot, with columns `key`,
#'   `ergm_term`, `directed`, `needs_attr`, `theta_lo` and `theta_hi`. The `theta_*` columns give the range over which effect sizes
#'   are sampled when building training data.
#'
#' @references
#' Krivitsky PN, Handcock MS, Morris M (2011). "Adjusting for Network Size and
#' Composition Effects in Exponential-Family Random Graph Models." *Statistical
#' Methodology*, 8(4), 319-339. \doi{10.1016/j.stamet.2011.01.005}
#'
#' @examples
#' pow_terms()
#' pow_terms(directed = TRUE)
#' @export
pow_terms <- function(directed = NULL) {
  out <- POW_TERMS_DF
  if (!is.null(directed)) {
    keep <- is.na(out$directed) | out$directed == isTRUE(directed)
    out <- out[keep, , drop = FALSE]
    rownames(out) <- NULL
  }
  out
}

#' Term keys valid for a given directedness
#' @noRd
pow_valid_keys <- function(directed) pow_terms(directed)$key

# Specification objects -------------------------------------------------------

#' Construct a model specification
#'
#' @param theta Named numeric vector of effect sizes, names being term keys.
#' @param directed Logical.
#' @param attr Name of the nodal attribute used by attribute-dependent terms.
#' @return An object of class `pow_spec`.
#' @noRd
new_pow_spec <- function(theta, directed = FALSE, attr = NULL) {
  keys <- pow_valid_keys(directed)
  bad <- setdiff(names(theta), keys)
  if (length(bad)) {
    stop("Term(s) ", paste0("`", bad, "`", collapse = ", "), " are not available for ",
         if (directed) "directed" else "undirected", " networks. Valid terms: ",
         paste(keys, collapse = ", "), ".", call. = FALSE)
  }
  needs <- POW_TERMS_DF$key[POW_TERMS_DF$needs_attr]
  if (any(names(theta) %in% needs) && is.null(attr)) {
    stop("Term(s) ", paste0("`", intersect(names(theta), needs), "`", collapse = ", "),
         " require a nodal attribute; none was given.", call. = FALSE)
  }
  structure(
    list(theta = theta, directed = isTRUE(directed), attr = attr),
    class = "pow_spec"
  )
}

#' @export
print.pow_spec <- function(x, ...) {
  cat("ergmpow model specification (",
      if (x$directed) "directed" else "undirected", ")\n", sep = "")
  for (k in names(x$theta)) {
    cat(sprintf("  %-12s %+.3f\n", k, x$theta[[k]]))
  }
  if (!is.null(x$attr)) cat("  attribute: ", x$attr, "\n", sep = "")
  invisible(x)
}

#' Construct a model specification
#'
#' Builds a `pow_spec` object from a one-sided formula of effect sizes, e.g.
#' `~ 2 * mutual + 1 * nodematch('gender')`. This is the public entry point for
#' code that calls [pow_sim_networks()], [pow_fit()] or [pow_empirical()]
#' directly, rather than through `pow_calc()`.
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
#' one. See [pow_terms()] for each statistic and how to read its coefficient.
#'
#' @section Rules for the formula:
#'
#' * Each addend is `coefficient * term` or `term * coefficient`. A bare term
#'   has coefficient 1. Coefficients can be negative or fractional.
#' * Terms are joined with `+`. Subtraction is rejected, because it is
#'   ambiguous next to negative coefficients; write `+ -1 * term`.
#' * A term may appear only once.
#' * `nodematch('name')` names the nodal attribute, and one attribute is
#'   supported per specification. `kstar(2)` and `kstar(3)` are the two stars
#'   available. `gwesp` and `gwdsp` take no decay (it is fixed at 0.5), and a
#'   different value is an error rather than being ignored.
#' * Terms must be valid for the chosen directedness: `mutual` needs
#'   `directed = TRUE`, `kstar` needs `directed = FALSE`.
#' * `edges` is rejected with an explanation: density is set by the prior, not
#'   by the specification.
#'
#' @param formula A one-sided formula giving effect sizes as
#'   `coefficient * term`, separated by `+`. A bare term (no coefficient) is
#'   given an effect size of 1. See [pow_terms()] for the supported terms.
#'   `edges` is not one of them: density is set by the prior, not by the
#'   specification.
#' @param directed Logical. Must match the directedness of the networks the
#'   specification will be used with; [pow_sim_networks()] and [pow_empirical()]
#'   stop if the prior and the specification disagree.
#'
#' @return An object of class `pow_spec`: a list with `theta` (a named numeric
#'   vector of effect sizes, named by term key), `directed` and `attr` (the
#'   name of the nodal attribute, or `NULL`).
#'
#' @examples
#' pow_spec(~ 0.8 * nodematch('gender') + 0.3 * gwesp, directed = FALSE)
#' pow_spec(~ 2 * mutual + 1 * nodematch('gender'), directed = TRUE)
#' @export
pow_spec <- function(formula, directed = FALSE) {
  if (!inherits(formula, "formula") || length(formula) != 2L) {
    stop("`formula` must be one-sided, e.g. ",
         "`~ 2 * mutual + 1 * nodematch('gender')`.", call. = FALSE)
  }
  pow_parse_spec(formula[[2L]], directed = directed)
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

#' Map a term expression onto a dictionary key
#'
#' Returns a list with `key` and, when the term carries one, `attr`.
#' @noRd
pow_match_term <- function(e) {
  if (is.symbol(e)) {
    nm <- as.character(e)
    if (nm %in% c("edges", "edges_logn")) {
      stop("`", nm, "` cannot be given an effect size: ergmpow conditions on ",
           "density, so each network's number of edges is fixed by the density ",
           "prior (`density ~ ...` in pow_net_prior()) and is not a model ",
           "parameter. Remove it from the specification.", call. = FALSE)
    }
    # Bare `gwesp` / `gwdsp` / `mutual` etc. without parentheses.
    if (nm %in% POW_TERMS_DF$key) return(list(key = nm, attr = NULL))
    stop("Unknown model term `", nm, "`. Supported terms: ",
         paste(POW_TERMS_DF$key, collapse = ", "), ".", call. = FALSE)
  }
  if (!is.call(e)) {
    stop("Cannot interpret `", deparse(e), "` as a model term.", call. = FALSE)
  }

  fn <- as.character(e[[1L]])
  args <- as.list(e)[-1L]

  if (fn %in% c("gwesp", "gwdsp")) {
    # decay is fixed at 0.5 in this version; a supplied value is not silently ignored
    if (length(args)) {
      dec <- suppressWarnings(tryCatch(eval(args[[1L]], baseenv()),
                                       error = function(err) NULL))
      if (is.numeric(dec) && !isTRUE(all.equal(dec, 0.5))) {
        stop("`", fn, "()` decay is fixed at 0.5 in this version of ergmpow; ",
             "got ", dec, ". See `?pow_terms`.", call. = FALSE)
      }
    }
    return(list(key = fn, attr = NULL))
  }

  if (fn == "nodematch") {
    if (!length(args)) {
      stop("`nodematch()` needs an attribute name, e.g. `nodematch('gender')`.",
           call. = FALSE)
    }
    a <- tryCatch(eval(args[[1L]], baseenv()), error = function(err) NULL)
    if (!is.character(a) || length(a) != 1L) {
      stop("`nodematch()` needs a single attribute name; got `",
           deparse(args[[1L]]), "`.", call. = FALSE)
    }
    return(list(key = "nodematch", attr = a))
  }

  if (fn == "kstar") {
    k <- tryCatch(eval(args[[1L]], baseenv()), error = function(err) NULL)
    if (!identical(as.integer(k), 2L) && !identical(as.integer(k), 3L)) {
      stop("Only `kstar(2)` and `kstar(3)` are supported.", call. = FALSE)
    }
    return(list(key = paste0("kstar", as.integer(k)), attr = NULL))
  }

  stop("Unknown model term `", deparse(e), "`. Supported terms: ",
       paste(POW_TERMS_DF$key, collapse = ", "), ".", call. = FALSE)
}

#' Parse an effect-size specification
#'
#' Turns an expression such as `2 * mutual + 1 * nodematch('gender')` into a
#' `pow_spec` object. Each addend is either `coefficient * term` or a bare term,
#' in which case the coefficient is 1.
#'
#' @param e An unevaluated expression (the right-hand side of the design formula).
#' @param directed Logical.
#' @return A `pow_spec`.
#' @noRd
pow_parse_spec <- function(e, directed = FALSE) {

  parts <- pow_split_plus(e)
  theta <- numeric(0)
  attr_name <- NULL

  for (p in parts) {
    if (is.call(p) && identical(as.character(p[[1L]]), "*") && length(p) == 3L) {
      lhs <- p[[2L]]
      rhs <- p[[3L]]
      # Accept both `2 * mutual` and `mutual * 2`.
      cf <- suppressWarnings(tryCatch(eval(lhs, baseenv()), error = function(err) NULL))
      if (is.numeric(cf)) {
        term <- rhs
      } else {
        cf <- suppressWarnings(tryCatch(eval(rhs, baseenv()), error = function(err) NULL))
        if (!is.numeric(cf)) {
          stop("Could not read an effect size from `", deparse(p), "`.", call. = FALSE)
        }
        term <- lhs
      }
    } else {
      cf <- 1
      term <- p
    }

    m <- pow_match_term(term)
    if (!is.null(m$attr)) {
      if (!is.null(attr_name) && !identical(attr_name, m$attr)) {
        stop("This version of ergmpow supports a single nodal attribute per ",
             "model; got both '", attr_name, "' and '", m$attr, "'.", call. = FALSE)
      }
      attr_name <- m$attr
    }
    if (m$key %in% names(theta)) {
      stop("Term `", m$key, "` appears more than once.", call. = FALSE)
    }
    theta[[m$key]] <- as.numeric(cf)
  }

  new_pow_spec(theta, directed = directed, attr = attr_name)
}

# Encoding (padding) ----------------------------------------------------------

#' Encode a specification against the fixed term dictionary
#'
#' Produces the padded representation consumed by the neural network: one row
#' per dictionary slot, in dictionary order, regardless of which terms the model
#' actually uses. Absent slots carry `present = 0` and `theta = 0`.
#'
#' Keeping the layout fixed is what lets one trained model serve arbitrary model
#' specifications without retraining per specification.
#'
#' @param spec A `pow_spec`.
#' @return A numeric matrix with `nrow(POW_TERMS_DF)` rows and columns
#'   `present`, `theta`, `valid`. `valid` flags slots that are usable given the
#'   specification's directedness, so the attention mask can exclude slots that
#'   could never have been present.
#' @noRd
pow_encode_spec <- function(spec) {
  keys <- POW_TERMS_DF$key
  present <- as.numeric(keys %in% names(spec$theta))
  theta <- vapply(keys, function(k) {
    if (k %in% names(spec$theta)) as.numeric(spec$theta[[k]]) else 0
  }, numeric(1))
  valid <- as.numeric(is.na(POW_TERMS_DF$directed) |
                        POW_TERMS_DF$directed == spec$directed)
  out <- cbind(present = present, theta = unname(theta), valid = valid)
  rownames(out) <- keys
  out
}

#' Invert `pow_encode_spec()`
#' @noRd
pow_decode_spec <- function(enc, directed = FALSE, attr = NULL) {
  keys <- rownames(enc)
  on <- enc[, "present"] > 0
  theta <- setNames(as.numeric(enc[on, "theta"]), keys[on])
  new_pow_spec(theta, directed = directed, attr = attr)
}

# Formula construction --------------------------------------------------------

#' Build the ergm.multi right-hand side for a specification
#'
#' Every term is summed across networks by a single `N()` term. There is no
#' `edges` term: models are fitted with `constraints = ~edges`, under which the
#' edge count of each network is held at its observed value (see [pow_fit()]).
#'
#' @param spec A `pow_spec`.
#' @return A one-sided formula.
#' @noRd
pow_spec_formula <- function(spec) {
  as.formula(paste0("~N(~", paste(pow_term_labels(spec), collapse = " + "), ")"),
             env = baseenv())
}

#' ergm term labels for the terms of a specification, in specification order
#' @noRd
pow_term_labels <- function(spec) {
  keys <- names(spec$theta)
  if (!length(keys)) stop("The model specification is empty.", call. = FALSE)

  vapply(keys, function(k) {
    row <- POW_TERMS_DF[POW_TERMS_DF$key == k, ]
    if (row$needs_attr) {
      if (is.null(spec$attr)) {
        stop("Term `", k, "` needs a nodal attribute.", call. = FALSE)
      }
      sprintf(row$ergm_term, spec$attr)
    } else {
      row$ergm_term
    }
  }, character(1), USE.NAMES = FALSE)
}

#' Single-network formula used for simulation
#'
#' Simulation happens one network at a time, so the `N()` wrapper is dropped.
#' The term order matches `coef`, which is what `simulate()` relies on to attach
#' each effect size to the right term.
#'
#' @param spec A `pow_spec`.
#' @return A list with `formula` (one-sided) and `coef` (the matching numeric
#'   vector).
#' @noRd
pow_sim_formula <- function(spec) {
  list(
    formula = as.formula(paste("~", paste(pow_term_labels(spec), collapse = " + ")),
                         env = baseenv()),
    coef = unname(vapply(names(spec$theta), function(k) spec$theta[[k]], numeric(1)))
  )
}
