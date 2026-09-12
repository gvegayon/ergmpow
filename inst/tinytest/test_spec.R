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

# Parsing (pow_parse_spec()), encoding (pow_encode_spec()/pow_decode_spec()),
# and formula construction (pow_spec_formula()/pow_sim_formula()) are internal
# machinery with no exported caller yet -- per AGENTS.md, they are not tested
# directly here. They will be covered once pow_calc() lands and calls them.
