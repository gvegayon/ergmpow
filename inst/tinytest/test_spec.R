# Generated using AI (Claude). Not yet reviewed by a human.

# ---- dictionary -------------------------------------------------------------

d <- pow_terms()
expect_inherits(d, "data.frame")
expect_equal(nrow(d), 8L)
expect_true(all(c("key", "ergm_term", "directed", "network_level",
                  "needs_attr", "theta_lo", "theta_hi") %in% names(d)))
expect_true(all(d$theta_lo < d$theta_hi))

# mutual is directed-only, kstar undirected-only, the rest are available to both.
expect_false("mutual" %in% pow_terms(directed = FALSE)$key)
expect_true("mutual" %in% pow_terms(directed = TRUE)$key)
expect_true(all(c("kstar2", "kstar3") %in% pow_terms(directed = FALSE)$key))
expect_false("kstar2" %in% pow_terms(directed = TRUE)$key)
expect_true("gwesp" %in% pow_terms(directed = TRUE)$key)
expect_true("gwesp" %in% pow_terms(directed = FALSE)$key)

# ---- parsing ----------------------------------------------------------------

parse <- ergmpow:::pow_parse_spec

# The README's own example.
s <- parse(quote(2 * mutual + 1 * nodematch('gender')), directed = TRUE)
expect_equal(s$theta[["mutual"]], 2)
expect_equal(s$theta[["nodematch"]], 1)
expect_equal(s$attr, "gender")

# A bare term means a coefficient of 1.
expect_equal(parse(quote(mutual), directed = TRUE)$theta[["mutual"]], 1)

# Either order of `coefficient * term`.
expect_equal(parse(quote(mutual * 2), directed = TRUE)$theta[["mutual"]], 2)

# Negative and fractional effect sizes.
s2 <- parse(quote(-3 * edges + 0.25 * gwesp + -0.5 * gwdsp), directed = FALSE)
expect_equal(s2$theta[["edges"]], -3)
expect_equal(s2$theta[["gwdsp"]], -0.5)

# kstar arity maps onto separate slots.
s3 <- parse(quote(0.1 * kstar(2) + 0.02 * kstar(3)), directed = FALSE)
expect_equal(sort(names(s3$theta)), c("kstar2", "kstar3"))

# ---- parsing errors ---------------------------------------------------------

# A directed-only term in an undirected model, and vice versa.
expect_error(parse(quote(2 * mutual), directed = FALSE), "not available")
expect_error(parse(quote(2 * kstar(2)), directed = TRUE), "not available")

expect_error(parse(quote(2 * triangle), directed = FALSE), "Unknown model term")
expect_error(parse(quote(2 * kstar(4)), directed = FALSE), "kstar")
expect_error(parse(quote(nodematch()), directed = FALSE), "attribute name")
# A bare `nodematch` (no attribute) is recognised as a term but rejected for
# lacking the attribute it needs -- a more useful message than "unknown term".
expect_error(parse(quote(2 * nodematch + 1 * edges), directed = FALSE),
             "require a nodal attribute")

# Duplicated terms are a user error, not silently coalesced.
expect_error(parse(quote(1 * gwesp + 2 * gwesp), directed = FALSE), "more than once")

# Subtraction is ambiguous next to negative coefficients, so it is rejected.
expect_error(parse(quote(2 * edges - 1 * gwesp), directed = FALSE), "subtraction")

# decay is fixed at 0.5 in this version: a different value must not be ignored.
expect_error(parse(quote(0.5 * gwesp(0.25)), directed = FALSE), "fixed at 0.5")
expect_silent(parse(quote(0.5 * gwesp(0.5)), directed = FALSE))

# Only one nodal attribute is supported per model in this version.
expect_error(
  parse(quote(nodematch('gender') + nodematch('age')), directed = FALSE),
  "single nodal attribute|more than once"
)

# ---- encoding (padding) -----------------------------------------------------

enc <- ergmpow:::pow_encode_spec(s2)
expect_equal(dim(enc), c(8L, 3L))
expect_equal(rownames(enc), pow_terms()$key)
expect_equal(colnames(enc), c("present", "theta", "valid"))

# Present slots carry their effect size; absent slots are zeroed.
expect_equal(unname(enc["edges", "present"]), 1)
expect_equal(unname(enc["edges", "theta"]), -3)
expect_equal(unname(enc["mutual", "present"]), 0)
expect_equal(unname(enc["mutual", "theta"]), 0)

# `valid` masks slots that could not have been present given directedness.
expect_equal(unname(enc["mutual", "valid"]), 0)      # undirected model
expect_equal(unname(enc["kstar2", "valid"]), 1)

enc_d <- ergmpow:::pow_encode_spec(s)
expect_equal(unname(enc_d["mutual", "valid"]), 1)    # directed model
expect_equal(unname(enc_d["kstar2", "valid"]), 0)

# The encoding is fixed-width regardless of how many terms the model uses.
expect_equal(nrow(ergmpow:::pow_encode_spec(parse(quote(mutual), directed = TRUE))), 8L)

# ---- round trip -------------------------------------------------------------

back <- ergmpow:::pow_decode_spec(enc, directed = FALSE)
expect_equal(sort(names(back$theta)), sort(names(s2$theta)))
for (k in names(s2$theta)) expect_equal(back$theta[[k]], s2$theta[[k]])

# ---- formula construction ---------------------------------------------------

f <- ergmpow:::pow_spec_formula(s)
expect_inherits(f, "formula")
ftxt <- paste(deparse(f), collapse = "")

# edges is present even though the README example never names it: fitting is
# unconstrained, so without it the density leaks into the other coefficients.
expect_true(grepl("N(~edges)", ftxt, fixed = TRUE))
expect_true(grepl("mutual", ftxt, fixed = TRUE))
expect_true(grepl("nodematch(\"gender\")", ftxt, fixed = TRUE))

# The size adjustment must use the MEAN-CENTRED log size. Uncentred, the edges
# main effect and the size slope correlate at about -0.99 and neither is
# separately identified, making the power estimate for edges meaningless.
s4 <- parse(quote(-3 * edges + 0.2 * edges_logn + 0.6 * nodematch('gender')),
            directed = FALSE)
f4 <- paste(deparse(ergmpow:::pow_spec_formula(s4)), collapse = "")
expect_true(grepl("I(log(n) - mean(log(n)))", f4, fixed = TRUE))
expect_false(grepl("~log(n))", f4, fixed = TRUE))

# ---- simulation formula -----------------------------------------------------

# edges and edges_logn are dropped: networks are simulated conditional on the
# edge count, so those statistics are held fixed by the constraint.
sf <- ergmpow:::pow_sim_formula(s4)
sftxt <- paste(deparse(sf$formula), collapse = "")
expect_false(grepl("edges", sftxt, fixed = TRUE))
expect_true(grepl("nodematch", sftxt, fixed = TRUE))
expect_equal(sf$coef, 0.6)

# A model consisting only of edges has no single-network counterpart at all.
sf_empty <- ergmpow:::pow_sim_formula(parse(quote(-3 * edges), directed = FALSE))
expect_null(sf_empty$formula)
expect_equal(length(sf_empty$coef), 0L)

# Coefficient order must match the formula term order exactly, or simulate()
# would silently attach effect sizes to the wrong terms.
s5 <- parse(quote(0.5 * gwesp + 0.9 * nodematch('gender') + 0.2 * gwdsp),
            directed = FALSE)
sf5 <- ergmpow:::pow_sim_formula(s5)
expect_equal(length(sf5$coef), 3L)

# Read the term order back out of the generated formula and check each
# coefficient against the effect size the user asked for.
term_labels <- attr(terms(sf5$formula), "term.labels")
key_of <- function(lbl) {
  if (grepl("^gwesp", lbl)) "gwesp"
  else if (grepl("^gwdsp", lbl)) "gwdsp"
  else if (grepl("^nodematch", lbl)) "nodematch"
  else NA_character_
}
expect_equal(
  sf5$coef,
  unname(vapply(vapply(term_labels, key_of, character(1)),
                function(k) s5$theta[[k]], numeric(1)))
)
