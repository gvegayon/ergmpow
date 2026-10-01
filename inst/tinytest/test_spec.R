# Generated using AI (Claude). Not yet reviewed by a human.

# ---- dictionary -------------------------------------------------------------

d <- pow_terms()
expect_inherits(d, "data.frame")
expect_equal(nrow(d), 6L)
expect_true(all(c("key", "ergm_term", "directed", "needs_attr",
                  "theta_lo", "theta_hi") %in% names(d)))
expect_true(all(d$theta_lo < d$theta_hi))

# Density is set by the prior, so edges is not a model term at all.
expect_false(any(c("edges", "edges_logn") %in% d$key))

# mutual is directed-only, kstar undirected-only, the rest are available to both.
expect_false("mutual" %in% pow_terms(directed = FALSE)$key)
expect_true("mutual" %in% pow_terms(directed = TRUE)$key)
expect_true(all(c("kstar2", "kstar3") %in% pow_terms(directed = FALSE)$key))
expect_false("kstar2" %in% pow_terms(directed = TRUE)$key)
expect_true("gwesp" %in% pow_terms(directed = TRUE)$key)
expect_true("gwesp" %in% pow_terms(directed = FALSE)$key)

# Parsing (pow_parse_spec()), encoding (pow_encode_spec()/pow_decode_spec()),
# and formula construction (pow_spec_formula()/pow_sim_formula()) are internal
# machinery with no exported caller yet -- per AGENTS.md, they are not tested
# directly here. They will be covered once pow_calc() lands and calls them.

# ---- edges is not a parameter ---------------------------------------------------

# A user who tries to give edges an effect size is told why it is not allowed
# and where density is set instead.
expect_error(pow_spec(~ -2 * edges + 1 * nodematch('gender')), "conditions on density")
expect_error(pow_spec(~ 0.3 * edges_logn + 1 * nodematch('gender')), "density ~")
expect_error(pow_spec(~ edges), "cannot be given an effect size")
