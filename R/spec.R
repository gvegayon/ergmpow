# Generated using AI (Claude). Not yet reviewed by a human.

# Term dictionary -------------------------------------------------------------
#
# The ML model is trained once over a FIXED set of term slots. Any model the
# user asks about is encoded as a (present, theta) pair per slot, with absent
# slots zeroed out -- this is the "padding" step of the architecture. Adding a
# term here invalidates previously trained weights, which is why the dictionary
# carries a version stamp that trained models are checked against.

POW_DICT_VERSION <- "1"

# `directed`: NA  -> valid for both directed and undirected networks
#             TRUE -> directed only
#             FALSE-> undirected only
# `network_level`: enters the `lm=` side of ergm.multi::N() rather than the
#             ergm formula itself.
POW_TERMS_DF <- data.frame(
  key = c("edges", "edges_logn", "gwesp", "gwdsp",
          "nodematch", "mutual", "kstar2", "kstar3"),
  ergm_term = c("edges", NA, "gwesp(0.5, fixed = TRUE)", "gwdsp(0.5, fixed = TRUE)",
                "nodematch(\"%s\")", "mutual", "kstar(2)", "kstar(3)"),
  directed = c(NA, NA, NA, NA, NA, TRUE, FALSE, FALSE),
  network_level = c(FALSE, TRUE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE),
  needs_attr = c(FALSE, FALSE, FALSE, FALSE, TRUE, FALSE, FALSE, FALSE),
  # Ranges over which effect sizes are sampled for training data. They are not
  # symmetric, because ERGM degeneracy is not symmetric.
  #
  # Positive star coefficients are the classic Strauss degeneracy: more edges
  # produce more stars, which make further edges more attractive, and the chain
  # runs away to the complete graph. Sampling gwesp = 0.76 alongside
  # kstar2 = 0.09 and kstar3 = 0.08 drove every simulated network to density
  # 1.000 and produced fitted coefficients of order 1e4. The star ranges are
  # therefore almost entirely negative, and gwesp/gwdsp are capped well below
  # where that feedback takes over.
  #
  # `edges` is listed for reference only: it is derived from the density prior
  # as qlogis(d) rather than sampled from this range.
  theta_lo = c(-4.5, -0.6, -0.4, -0.3, -1.0, -1.0, -0.100, -0.015),
  theta_hi = c(-1.0,  0.6,  0.6,  0.2,  1.5,  2.0,  0.010,  0.002),
  stringsAsFactors = FALSE
)

#' Model terms supported by ergmpow
#'
#' The trained model covers a fixed dictionary of ERGM terms. Any specification
#' handed to `pow_calc()` is encoded against these slots, with absent terms
#' padded with zeros.
#'
#' Two entries deserve comment.
#'
#' `edges_logn` is the network-size adjustment of Krivitsky, Handcock and Morris
#' (2011). It is fitted through the `lm=` side of `ergm.multi::N()` as
#' `I(log(n) - mean(log(n)))`. The **mean-centred** form is used deliberately:
#' uncentred, the `edges` main effect and the size slope correlate at about
#' -0.99 and neither is separately identified, so the power estimate for `edges`
#' would be meaningless. Centring also gives `edges` the interpretation
#' "log-odds of a tie at the average-size network", which is what makes the
#' coefficient comparable across priors with different size distributions.
#'
#' `gwesp` and `gwdsp` are fixed at `decay = 0.5` in this version rather than
#' being treated as free curved parameters. This keeps each slot down to a
#' single `(present, theta)` pair.
#'
#' @param directed Optional logical. When supplied, only terms valid for that
#'   directedness are returned.
#'
#' @return A data frame with one row per term slot, with columns `key`,
#'   `ergm_term`, `directed`, `network_level`, `needs_attr`, `theta_lo` and
#'   `theta_hi`. The `theta_*` columns give the range over which effect sizes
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
#' @param formula A one-sided formula giving effect sizes as
#'   `coefficient * term`, separated by `+`. A bare term (no coefficient) is
#'   given an effect size of 1. See [pow_terms()] for the supported terms.
#' @param directed Logical. Must match the directedness of the networks the
#'   specification will be used with.
#'
#' @return An object of class `pow_spec`.
#'
#' @examples
#' pow_spec(~ -2.2 * edges + 0.8 * nodematch('gender'), directed = FALSE)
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
    if (nm %in% POW_TERMS_DF$key) return(list(key = nm, attr = NULL))
    # Bare `gwesp` / `gwdsp` / `mutual` / `edges` without parentheses.
    if (nm %in% c("gwesp", "gwdsp", "mutual", "edges")) {
      return(list(key = nm, attr = NULL))
    }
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
#' Network-level slots (currently only `edges_logn`) go into the `lm=` side of
#' `ergm.multi::N()`; everything else is summed across networks by a second
#' `N()` term.
#'
#' `edges` is **always** included, whether or not the user named it. Fitting is
#' unconstrained, so without an edges term the density of the observed networks
#' has nowhere to go and leaks into the remaining coefficients. When the user
#' did not ask about `edges`, it is still estimated, simply as a nuisance
#' parameter for which no power is reported.
#'
#' The size adjustment is written as `I(log(n) - mean(log(n)))` rather than
#' `log(n)`. See [pow_terms()] for why the centring is not cosmetic.
#'
#' @param spec A `pow_spec`.
#' @return A one-sided formula.
#' @noRd
pow_spec_formula <- function(spec) {

  keys <- names(spec$theta)
  if (!length(keys)) stop("The model specification is empty.", call. = FALSE)

  idx <- match(keys, POW_TERMS_DF$key)
  net_level <- POW_TERMS_DF$network_level[idx]

  # --- baseline / network-level part -------------------------------------------
  # `edges_logn` is not a term of its own: it is the `edges` term evaluated
  # against a centred log-size predictor.
  pieces <- if ("edges_logn" %in% keys) {
    "N(~edges, ~I(log(n) - mean(log(n))))"
  } else {
    "N(~edges)"
  }

  # --- pooled part ------------------------------------------------------------
  rest <- setdiff(keys[!net_level], "edges")
  if (length(rest)) {
    txt <- vapply(rest, function(k) {
      tmpl <- POW_TERMS_DF$ergm_term[POW_TERMS_DF$key == k]
      if (POW_TERMS_DF$needs_attr[POW_TERMS_DF$key == k]) {
        if (is.null(spec$attr)) {
          stop("Term `", k, "` needs a nodal attribute.", call. = FALSE)
        }
        sprintf(tmpl, spec$attr)
      } else {
        tmpl
      }
    }, character(1))
    pieces <- c(pieces, paste0("N(~", paste(txt, collapse = " + "), ")"))
  }

  as.formula(paste("~", paste(pieces, collapse = " + ")), env = baseenv())
}

#' Single-network formula used for simulation
#'
#' Simulation happens one network at a time, so the `N()` wrappers are dropped.
#' `edges` is excluded: networks are simulated conditional on the edge count, so
#' the edges statistic is held fixed by the constraint and its coefficient is
#' not identifiable within a single network. `edges_logn` is likewise a
#' between-network effect and has no single-network counterpart.
#'
#' @param spec A `pow_spec`.
#' @return A list with `formula` (one-sided, may be `NULL` when no terms remain)
#'   and `coef` (the matching numeric vector).
#' @noRd
pow_sim_formula <- function(spec) {
  keys <- setdiff(names(spec$theta), c("edges", "edges_logn"))
  if (!length(keys)) return(list(formula = NULL, coef = numeric(0)))

  txt <- vapply(keys, function(k) {
    tmpl <- POW_TERMS_DF$ergm_term[POW_TERMS_DF$key == k]
    if (POW_TERMS_DF$needs_attr[POW_TERMS_DF$key == k]) sprintf(tmpl, spec$attr) else tmpl
  }, character(1))

  list(
    formula = as.formula(paste("~", paste(txt, collapse = " + ")), env = baseenv()),
    coef = unname(vapply(keys, function(k) spec$theta[[k]], numeric(1)))
  )
}
